#!/usr/bin/env python3
"""Collect and validate the prepared Apple quick diagnostic on native hardware."""
import argparse
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'python-native/tools'))
from _validation import cpu_environment,digest,run,save_json,utcnow


def finite_number(value):
    return type(value) in (int, float) and math.isfinite(value)


def validate_topology(topology):
    if topology.get("correct") is not True:
        raise ValueError("modal/scan topology failed")
    modal = topology.get("modal_by_threads", {})
    if set(modal) != {"modal_t1", "modal_t2", "modal_t4"}:
        raise ValueError("missing or unexpected modal run")
    for threads in (1, 2, 4):
        record = modal[f"modal_t{threads}"]
        elapsed = record.get("elapsed_seconds")
        if (record.get("kind") != "modal" or record.get("exact") is not True
                or type(record.get("threads")) is not int or record["threads"] != threads
                or record.get("threaded_enabled") is not (threads > 1)
                or type(record.get("points")) is not int or record["points"] != 65
                or not finite_number(elapsed) or elapsed <= 0):
            raise ValueError(f"invalid {threads}-thread modal run")
    scan = topology.get("scan", {})
    if (scan.get("kind") != "scan"
            or any(scan.get(key) is not True for key in ("exact_once", "worker_threads_ok", "cleanup_ok"))
            or not finite_number(scan.get("elapsed_seconds")) or scan["elapsed_seconds"] <= 0):
        raise ValueError("scan dispatch or cleanup failed")
    for key, record in (("modal_seconds", modal["modal_t4"]), ("scan_seconds", scan)):
        if not finite_number(topology.get(key)) or topology[key] != record["elapsed_seconds"]:
            raise ValueError(f"{key} disagrees with the measured duration")


def validate(data):
    host = data.get("host", {})
    if (data.get("dry_run") is not False or host.get("system") != "Darwin"
            or host.get("machine") != "arm64"):
        raise ValueError("actual native Apple Silicon results are required")
    levers = data.get("levers", {})
    for name in ("neon_raman", "configured_blas_qdht"):
        lever = levers.get(name, {})
        if lever.get("correct") is not True:
            raise ValueError(f"{name} correctness failed or missing")
        paired = {}
        thread_errors = []
        for build in ("portable", "native"):
            rows = lever.get(build + "_threads", [])
            threads = [row.get("threads") for row in rows]
            if any(type(t) is not int for t in threads) or sorted(threads) != [1, 2, 4]:
                raise ValueError("incomplete thread series")
            for row in rows:
                if not finite_number(row.get("seconds")) or row["seconds"] <= 0:
                    raise ValueError("invalid timing")
                for key in ("thread_relative_error", "cross_build_relative_error"):
                    if not finite_number(row.get(key)) or not 0 <= row[key] <= 1e-6:
                        raise ValueError("thread/build field check failed")
                thread_errors.append(row["thread_relative_error"])
                cross = row["cross_build_relative_error"]
                if paired.setdefault(row["threads"], cross) != cross:
                    raise ValueError("mismatched cross-build comparison")
        expected = {"relative_error": paired[4], "max_thread_relative_error": max(thread_errors),
                    "max_cross_build_relative_error": max(paired.values())}
        for key, value in expected.items():
            if not finite_number(lever.get(key)) or lever[key] != value:
                raise ValueError(f"{name} invalid {key}")
    validate_topology(levers.get("process_thread_topology", {}))
    return {"status": "passed", "scope": "native Apple diagnostic; no LTO promotion",
            "levers": list(levers), "lto_recommendation": data["lto_recommendation"]}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();output=args.output.resolve()
    output.mkdir(parents=True,exist_ok=False)
    state={'status':'running','started':utcnow(),'host':{'system':platform.system(),'machine':platform.machine()},
           'revision':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()}
    sources=[ROOT/'test/standalone_wheels/apple_diagnostic.py',*sorted((ROOT/'test/performance_audit').glob('*.py')),
             *sorted((ROOT/'test/performance_audit').glob('*.jl')),ROOT/'test/performance_audit/workloads.toml']
    state['sources']={str(path.relative_to(ROOT)):digest(path) for path in sources}
    save_json(output/'validation.json',state)
    try:
        if platform.system()!='Darwin' or platform.machine()!='arm64':raise RuntimeError('run on native Apple Silicon')
        environment=cpu_environment()
        for name in list(environment):
            if name.startswith('AMALTHEA_USE_RUST_'):environment[name]='0'
        environment.update(AMALTHEA_NATIVE_GPU='off',AMALTHEA_USE_RUST_CUDA_NATIVE='0',
                           VECLIB_MAXIMUM_THREADS='1',JULIA_NUM_THREADS='1')
        run([sys.executable,ROOT/'test/performance_audit/run_apple_quick_test.py',
             '--output',output/'apple-quick.json'],cwd=ROOT,environment=environment,log=output/'runner.log')
        result=json.loads((output/'apple-quick.json').read_text())
        state.update(validate(result))
        if state['sources']!={str(path.relative_to(ROOT)):digest(path) for path in sources}:
            raise ValueError('diagnostic source changed during run')
        state['artifacts']={name:digest(output/name) for name in ('apple-quick.json','apple-quick.md','runner.log')}
    except BaseException as error:
        state.update(status='failed',error=repr(error));raise
    finally:
        state['finished']=utcnow();save_json(output/'validation.json',state)


if __name__=='__main__':main()
