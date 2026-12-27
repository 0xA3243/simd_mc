#include <simd_mc/cuda/engine.cuh>
#include <simd_mc/cuda/moments.cuh>
#include <simd_mc/cuda/sobol.cuh>
#include <sobol/direction_numbers.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace gpu = simd_mc::cuda;

namespace {

#define REQUIRE(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); std::exit(1); \
} } while (false)

void check(cudaError_t status) {
    if (status != cudaSuccess) {
        std::fprintf(stderr, "%s\n", cudaGetErrorString(status));
        std::exit(1);
    }
}

template<class T>
struct Buffer {
    T* data;
    explicit Buffer(unsigned n) { check(cudaMallocManaged(&data, n * sizeof(T))); }
    ~Buffer() { check(cudaFree(data)); }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    T& operator[](unsigned i) { return data[i]; }
};

struct Process {
    unsigned mode;
    struct State { unsigned id, hash, stop; };

    __host__ __device__ State start(unsigned id) const {
        unsigned stop = 1 + ((id * 37) % 101);
        if (mode == 0) stop = 1;
        if (mode == 1) stop = 1000;
        if (mode == 3) stop = id < 16 ? 1 : 1000;
        return {id, id + 17, stop};
    }
    __host__ __device__ bool step(State& s, unsigned age) const {
        s.hash = s.hash * 1664525u + age;
        return age + 1 == s.stop;
    }
};

struct Record {
    unsigned visits, id, hash, steps, stopped;
};

struct Store {
    Record* result;
    __device__ void operator()(unsigned id, Process::State s, unsigned steps, bool stopped) const {
        auto& r = result[id];
        if (atomicAdd(&r.visits, 1) == 0) {
            r.id = s.id;
            r.hash = s.hash;
            r.steps = steps;
            r.stopped = stopped;
        }
    }
};

template<class Schedule>
void test_paths(int paths, int horizon, unsigned mode, bool measure) {
    const unsigned warps = gpu::warp_count<Schedule>(paths);
    Buffer<Record> records(paths + 32);
    Buffer<std::uint64_t> slots(warps + 3);
    check(cudaMemset(records.data, 0, (paths + 32) * sizeof(Record)));
    check(cudaMemset(slots.data, 0, (warps + 3) * sizeof(std::uint64_t)));
    Process process{mode};
    check(gpu::launch<Schedule>(paths, horizon, process, Store{records.data},
                                nullptr, measure ? slots.data : nullptr));
    check(cudaDeviceSynchronize());

    for (int j = 0; j < 32; ++j) REQUIRE(records[paths + j].visits == 0);
    for (int j = 0; j < 3; ++j) REQUIRE(slots[warps + j] == 0);
    for (unsigned w = 0; w < warps; ++w) {
        unsigned first = w * Schedule::paths_per_warp;
        unsigned end = std::min(unsigned(paths), first + Schedule::paths_per_warp);
        unsigned live = 0, longest = 0;
        for (unsigned i = first; i < end; ++i) {
            auto s = process.start(i);
            const unsigned steps = std::min(s.stop, unsigned(horizon));
            for (unsigned j = 0; j < steps; ++j) process.step(s, j);
            auto r = records[i];
            REQUIRE(r.visits == 1 && r.id == i && r.hash == s.hash);
            REQUIRE(r.steps == steps && r.stopped == (steps == s.stop));
            live += steps;
            longest = std::max(longest, steps);
        }
        if (!measure) continue;
        REQUIRE(slots[w] >= live && slots[w] % 32 == 0);
        // With mode 3, 16 paths stop immediately and the others run 9 steps.
        // Admit 16 at step 8 and the final 16 at step 16, then drain for 9.
        if (mode == 3) REQUIRE(slots[w] == 32 * (8 + 8 + 9));
        if (Schedule::paths_per_warp == 32 || mode < 2)
            REQUIRE(slots[w] == 32 * longest * ((end - first + 31) / 32));
    }
}

struct Noise {
    std::uint64_t seed;
    struct State {
        gpu::NormalStream rng;
        float value;
        unsigned last;
    };

    __device__ State start(unsigned id) const {
        return {gpu::NormalStream::start(seed, id), 0, id % 19};
    }

    __device__ bool step(State& s, unsigned age) const {
        s.value += s.rng.next();
        return age == s.last;
    }
};

struct Save {
    float* samples;
    __device__ void operator()(unsigned id, const Noise::State& s, unsigned, bool) const {
        samples[id] = s.value;
    }
};

void test_streams() {
    constexpr int n = 8195;
    Buffer<float> reference(n), actual(n);
    for (std::uint64_t key : {0ULL, 42ULL, 0xffffffffffffffffULL}) {
        check(gpu::launch<gpu::Fixed>(n, 17, Noise{key}, Save{reference.data}));
        check(gpu::launch<gpu::Refill<3, 3>>(n, 17, Noise{key}, Save{actual.data}));
        check(cudaDeviceSynchronize());
        for (int i = 0; i < n; ++i) REQUIRE(actual[i] == reference[i]);
    }
}

// Reconstruct the words using the installed Joe-Kuo table, independently of
// the GPU's five-bit implementation. Include nonzero high counter/seed bits.
constexpr std::uint64_t seed = 0x917354b601234567ULL;
constexpr unsigned draws = 1 << 20;

__global__ void sample(uint2* words, float2* normals) {
    unsigned i = blockIdx.x * blockDim.x + threadIdx.x;
    auto rng = gpu::Sobol32::start(seed, i);
    const unsigned step = (i / 32) * 1031u;
    words[i] = rng.words(step);
    normals[i] = rng.normal_pair(step);
}

void test_rng() {
    Buffer<uint2> words(draws);
    Buffer<float2> normals(draws);
    sample<<<draws / 128, 128>>>(words.data, normals.data);
    check(cudaDeviceSynchronize());
    double sum = 0, squares = 0;
    for (unsigned i = 0; i < draws; ++i) {
        const std::uint64_t group = i / 32;
        auto z = (((group << 32) + group * 1031 + 1) * 0x9e3779b97f4a7c15ULL) ^ seed;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        z ^= z >> 31;
        unsigned x = unsigned(z), y = unsigned(z >> 32);
        const unsigned lane = i % 32;
        unsigned g = lane ^ (lane >> 1);
        for (unsigned b = 0; g; ++b, g >>= 1) {
            if (g & 1) {
                x ^= sobol::sobol_data::DIRECTIONS[0][b];
                y ^= sobol::sobol_data::DIRECTIONS[1][b];
            }
        }
        REQUIRE(words[i].x == x && words[i].y == y);
        const double u = ((x >> 9) + 0.5) * 0x1p-23;
        const double v = ((y >> 9) + 0.5) * 0x1p-23;
        const double r = std::sqrt(-2 * std::log(u));
        const double theta = 6.283185307179586 * v;
        REQUIRE(std::abs(normals[i].x - r * std::cos(theta)) < 2.e-6);
        REQUIRE(std::abs(normals[i].y - r * std::sin(theta)) < 2.e-6);
        sum += normals[i].x;
        squares += double(normals[i].x) * normals[i].x;
    }
    REQUIRE(std::abs(sum / draws) < 0.02);
    REQUIRE(std::abs(squares / draws - 1) < 0.02);
}

void test_moments(int n) {
    Buffer<double> data(n);
    Buffer<gpu::Moments> result(1);
    // Work around the known offset so the host sums are exact integers.
    double sum = 0, squares = 0;
    for (int i = 0; i < n; ++i) {
        data[i] = 1.e9 + (i % 7);
        sum += i % 7;
        squares += (i % 7) * (i % 7);
    }
    const double mean = 1.e9 + sum / n;
    const double m2 = squares - sum * sum / n;
    std::size_t bytes = 0;
    check(gpu::reduce_moments(data.data, n, result.data, nullptr, bytes));
    void* scratch;
    check(cudaMalloc(&scratch, bytes));
    check(gpu::reduce_moments(data.data, n, result.data, scratch, bytes));
    check(cudaDeviceSynchronize());
    REQUIRE(result[0].count == unsigned(n));
    REQUIRE(std::abs(result[0].mean - mean) < 1.e-6);
    REQUIRE(std::abs(result[0].m2 - m2) < 1.e-6 * n);
    check(cudaFree(scratch));
}

} // namespace

int main() {
    REQUIRE(gpu::launch<gpu::Fixed>(0, 1, Process{}, Store{}) == cudaErrorInvalidValue);
    REQUIRE(gpu::launch<gpu::Refill<>>(32, -1, Process{}, Store{}) == cudaErrorInvalidValue);
    for (int n : {1, 31, 32, 33, 127, 511, 512, 513, 4099}) {
        test_paths<gpu::Fixed>(n, 65, 2, true);
        test_paths<gpu::Refill<1, 1>>(n, 65, 2, true);
        test_paths<gpu::Refill<>>(n, 65, 2, true);
        test_paths<gpu::Refill<32, 3, 97>>(n, 65, 2, false);
    }
    test_paths<gpu::Refill<>>(2051, 1, 0, true);
    test_paths<gpu::Refill<>>(2051, 17, 1, true);
    test_paths<gpu::Refill<>>(2051, 17, 0, true);
    test_paths<gpu::Refill<4, 8, 64>>(64, 9, 3, true);
    test_streams();
    test_rng();
    test_moments(1);
    test_moments(100003);
    std::puts("CUDA engine invariants passed");
}
