#!/usr/bin/env python3
"""Fixed pilot protocol. Standard library only; outputs go to caller's directory.

This is exploratory timing/variance evidence, not a confirmatory significance test.
Run only after test_core passes. Do not pick scenarios or seeds based on outcomes.
"""
import argparse
import csv
import io
import json
import math
import os
import pathlib
import platform
import subprocess
import sys
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--probe", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--paths", type=int, default=20000)
    parser.add_argument("--replicates", type=int, default=3)
    args = parser.parse_args()
    if args.paths < 2 or args.replicates < 1:
        parser.error("paths >= 2 and replicates >= 1 required")
    output = pathlib.Path(args.output)
    output.mkdir(parents=True, exist_ok=False)
    affinity_before = sorted(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {affinity_before[0]})
    metadata = dict(platform=platform.platform(), python=sys.version,
                    probe=str(pathlib.Path(args.probe).resolve()),
                    affinity_before=affinity_before, affinity_used=affinity_before[0],
                    paths=args.paths, replicates=args.replicates,
                    started_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                    design="fixed 3 barriers x 2 volatilities x 3 monitoring counts")
    rows = []
    diagnostics = []
    scenarios = [(h, v, m) for h in (80, 95, 99) for v in (.2, .4) for m in (16, 64, 256)]
    for index, (barrier, vol, steps) in enumerate(scenarios):
        cmd = [args.probe, "--paths", str(args.paths), "--replicates", str(args.replicates),
               "--steps", str(steps), "--barrier", str(barrier), "--volatility", str(vol),
               "--seed", str(202610160000 + index * 1000)]
        result = subprocess.run(cmd, check=True, text=True, capture_output=True, timeout=600)
        scenario_rows = list(csv.DictReader(io.StringIO(result.stdout)))
        if len(scenario_rows) != args.replicates * 5:
            raise RuntimeError("unexpected number of probe rows")
        rows.extend(scenario_rows)
        diagnostics.append({"command": cmd, "stderr": result.stderr})
        print(f"completed {index+1}/{len(scenarios)} H={barrier} sigma={vol} steps={steps}",
              file=sys.stderr, flush=True)
    with (output / "raw.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    metadata["diagnostics"] = diagnostics
    (output / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")

    grouped = {}
    for row in rows:
        key = tuple(row[k] for k in ("barrier", "volatility", "steps", "method"))
        grouped.setdefault(key, []).append(row)
    summaries = []
    for key, rs in grouped.items():
        n = sum(int(r["n"]) for r in rs)
        mean = sum(int(r["n"]) * float(r["mean"]) for r in rs) / n
        m2 = sum((int(r["n"])-1) * float(r["sample_variance"]) +
                 int(r["n"]) * (float(r["mean"])-mean)**2 for r in rs)
        variance = m2 / (n-1)
        seconds = sum(float(r["elapsed_seconds"]) for r in rs)
        price = mean + float(rs[0]["total_price"]) - float(rs[0]["mean"])
        summaries.append(dict(zip(("barrier", "volatility", "steps", "method"), key),
                              n=n, price=price, standard_error=math.sqrt(variance/n),
                              sample_variance=variance, seconds=seconds,
                              microseconds_per_path=seconds/n*1e6,
                              variance_seconds_per_path=variance*seconds/n,
                              normals_per_path=sum(int(r["normals"]) for r in rs)/n,
                              bridge_steps_per_path=sum(int(r["bridge_steps"]) for r in rs)/n))
    baselines = {tuple(s[k] for k in ("barrier", "volatility", "steps")): s
                 for s in summaries if s["method"] == "bridge_cv"}
    for s in summaries:
        base = baselines[tuple(s[k] for k in ("barrier", "volatility", "steps"))]
        s["efficiency_vs_bridge_cv"] = base["variance_seconds_per_path"] / s["variance_seconds_per_path"]
        # Same indexed streams imply cross-method covariance. Sum of SEs is a
        # conservative Cauchy bound, not an independence-based difference SE.
        s["difference_from_cv"] = s["price"] - base["price"]
        s["conservative_difference_se"] = s["standard_error"] + base["standard_error"]
    with (output / "summary.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)
    print(str(output), flush=True)


if __name__ == "__main__":
    main()
