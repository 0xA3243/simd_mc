#!/usr/bin/env python3
"""Run a preregistered comparison matrix against a standalone CSV probe.

Unlike the original frozen pilot runner, this accepts variable method counts and
coarse-grid labels. Raw records and source hashes are retained. Standard library only.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import pathlib
import platform
import subprocess
import sys
import time


def label(row):
    name = row["method"]
    if name == "coarse_last_hit":
        name += ":" + row["coarse_intervals"]
    return name


def summarize(rows):
    contract_keys = ("spot", "strike", "barrier", "rate", "dividend", "volatility", "maturity", "steps")
    grouped = {}
    for row in rows:
        grouped.setdefault(tuple(row[k] for k in contract_keys) + (label(row),), []).append(row)
    result = []
    for key, group in grouped.items():
        n = sum(int(r["n"]) for r in group)
        mean = sum(int(r["n"]) * float(r["mean"]) for r in group) / n
        m2 = sum((int(r["n"])-1) * float(r["sample_variance"]) +
                 int(r["n"]) * (float(r["mean"])-mean)**2 for r in group)
        variance = m2/(n-1)
        seconds = sum(float(r["elapsed_seconds"]) for r in group)
        base = float(group[0]["total_price"]) - float(group[0]["mean"])
        s = dict(zip(contract_keys + ("method",), key))
        s.update(n=n, replicates=len(group), mean=mean, price=base+mean,
                 standard_error=math.sqrt(variance/n), sample_variance=variance,
                 seconds=seconds, microseconds_per_path=seconds/n*1e6,
                 variance_seconds_per_path=variance*seconds/n)
        for counter in ("normals", "uniforms", "bridge_steps", "crossing_evals"):
            s[counter + "_per_path"] = sum(int(r[counter]) for r in group)/n
        result.append(s)
    baselines = {tuple(s[k] for k in contract_keys): s for s in result if s["method"] == "bridge_cv"}
    for s in result:
        base = baselines[tuple(s[k] for k in contract_keys)]
        own_cost = s["variance_seconds_per_path"]
        s["efficiency_vs_bridge_cv"] = base["variance_seconds_per_path"]/own_cost if own_cost else ""
        s["difference_from_cv"] = s["price"]-base["price"]
        s["conservative_difference_se"] = s["standard_error"]+base["standard_error"]
    return result


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--probe", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--paths", type=int, default=20000)
    p.add_argument("--replicates", type=int, default=3)
    p.add_argument("--seed-base", type=int, default=2026101610000)
    p.add_argument("--steps", type=int, nargs="+", default=[16, 64, 256])
    args = p.parse_args()
    if args.paths < 2 or args.replicates < 1 or args.replicates >= 1000 or any(m < 1 for m in args.steps):
        p.error("invalid experiment budget/grid")
    output = pathlib.Path(args.output)
    output.mkdir(parents=True, exist_ok=False)
    old_affinity = sorted(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {old_affinity[0]})
    sources = {str(x): hashlib.sha256(x.read_bytes()).hexdigest()
               for x in pathlib.Path(__file__).parent.iterdir() if x.suffix in (".hpp", ".cpp", ".py")}
    metadata = dict(platform=platform.platform(), affinity_before=old_affinity,
                    affinity_used=old_affinity[0], arguments=vars(args), source_sha256=sources,
                    started_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), diagnostics=[])
    cases = [(h, v, m) for h in (80, 95, 99) for v in (.2, .4) for m in args.steps]
    rows = []
    for i, (h, v, m) in enumerate(cases):
        command = [args.probe, "--paths", str(args.paths), "--replicates", str(args.replicates),
                   "--barrier", str(h), "--volatility", str(v), "--steps", str(m),
                   "--seed", str(args.seed_base+i*1000)]
        proc = subprocess.run(command, check=True, capture_output=True, text=True, timeout=600)
        local = list(csv.DictReader(io.StringIO(proc.stdout)))
        groups = {}
        for row in local:
            if int(row["n"]) != args.paths:
                raise RuntimeError("unexpected path count")
            groups.setdefault(label(row), set()).add(int(row["replicate"]))
        if not groups or "bridge_cv" not in groups or any(rs != set(range(args.replicates)) for rs in groups.values()):
            raise RuntimeError("incomplete method replicates")
        if len(local) != len(groups)*args.replicates:
            raise RuntimeError("duplicated or missing method records")
        rows.extend(local)
        metadata["diagnostics"].append(dict(command=command, stderr=proc.stderr))
        # Flush after each scenario so a later failure does not discard evidence.
        write_csv(output/"raw.csv", rows)
        (output/"metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")
        print(f"completed {i+1}/{len(cases)} H={h} sigma={v} steps={m}", file=sys.stderr, flush=True)
    write_csv(output/"summary.csv", summarize(rows))
    print(output, flush=True)


if __name__ == "__main__":
    main()
