# Environment verification

Checked 2026-10-16 in WSL from `/mnt/c/Users/sandh/source/repos/simd_mc`.

## Current status

- The configured Windows compiler invocation is blocked at the WSL/Windows
  interop boundary. The exact attempt was:

  ```powershell
  powershell.exe -NoProfile -NonInteractive -Command "$env:PATH='C:\\msys64\\ucrt64\\bin;'+$env:PATH; if (Test-Path 'C:\\msys64\\ucrt64\\bin\\g++.exe') { & 'C:\\msys64\\ucrt64\\bin\\g++.exe' --version; exit $LASTEXITCODE } else { Write-Error 'Configured compiler missing'; exit 2 }"
  ```

  It returned `WSL (2 - ) ERROR: UtilBindVsockAnyPort:307: socket failed 1`.
  The blocked interop path prevented verification of the Windows compiler.
- A current Linux CPU toolchain is available: `/usr/bin/g++`, GCC 13.3.0.
  The arithmetic smoke source in `cpu_smoke.cpp` compiled with
  `-std=c++20 -O2 -Wall -Wextra -Werror` and ran successfully. The binary was
  placed under `/tmp` because linking to a workspace executable path returned
  `Read-only file system`.
- Shell writes in the mounted repository are currently rejected as
  `Read-only file system`, including creating the executable there. Source and
  documentation changes made through the workspace patch mechanism are present
  in `research/barrier_refinement/environment/`; executable output should use
  `/tmp` unless the workspace mount becomes writable to shell tools.

## Reproduction

From the repository root:

```bash
g++ --version
g++ -std=c++20 -O2 -Wall -Wextra -Werror \
  research/barrier_refinement/environment/cpu_smoke.cpp \
  -o /tmp/simd_mc_cpu_smoke
/tmp/simd_mc_cpu_smoke
```

Successful CPU run output:

```text
arithmetic-smoke=PASS sum=0xacf13568
```

The compiler command can be used now for CPU-side implementation and validation.
No tools, drivers, or system settings were installed or changed.
