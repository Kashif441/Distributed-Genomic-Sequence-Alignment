"""Measured benchmarking of the four engines on identical workloads.

Speedup    = median sequential time / median parallel time
Efficiency = speedup / workers x 100, workers = processes x threads

Every number comes from an actual run; nothing is extrapolated.
"""

from __future__ import annotations

import json
import platform
import re
import shutil
import statistics
import subprocess
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

import pandas as pd

from . import config, datasets, engine, synthetic
from .engine import Scoring, Workers

COMPILER_FLAGS = "-std=c++17 -O2 -fopenmp (g++ / mpic++)"


@dataclass
class Workload:
    task: str                 # search | pairwise
    dataset: str              # synthetic dataset name (search) or pair length (pairwise)
    pair_length: int = 0
    top: int = 10
    both_strands: bool = True

    @property
    def label(self) -> str:
        if self.task == "search":
            return f"search · synthetic {self.dataset}"
        return f"pairwise · {self.pair_length} × {self.pair_length}"


@dataclass
class BenchmarkPlan:
    workload: Workload
    configurations: list[Workers]
    repetitions: int = 3
    warmup: int = 1
    scoring: Scoring = field(default_factory=Scoring)


def standard_configurations(max_workers: int | None = None,
                            modes: tuple[str, ...] = engine.MODES) -> list[Workers]:
    cpus = max_workers or config.available_cpus()
    counts = [n for n in (1, 2, 4, 8) if n <= cpus]
    configs = [Workers("serial")]
    for n in counts:
        if "openmp" in modes:
            configs.append(Workers("openmp", threads=n))
        if "mpi" in modes:
            configs.append(Workers("mpi", processes=n))
    if "hybrid" in modes:
        for processes, threads in ((2, 2), (2, 4), (4, 2)):
            if processes * threads <= cpus:
                configs.append(Workers("hybrid", threads=threads, processes=processes))
    return configs


def pairwise_sequences(length: int, seed: int = 4242) -> tuple[str, str]:
    """Two related sequences from one synthetic ancestor (reproducible)."""
    spec = synthetic.SyntheticSpec(f"pair{length}", length=length, references=2,
                                   query_length=min(length, 1000), seed=seed)
    data = synthetic.generate(spec)
    return data["references"][0].sequence, data["references"][1].sequence


def hardware_info() -> dict:
    info = {"timestamp": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "platform": platform.platform(), "python": platform.python_version(),
            "available_cpus": config.available_cpus(), "compiler_flags": COMPILER_FLAGS}
    try:
        with open("/proc/cpuinfo", encoding="utf-8") as handle:
            match = re.search(r"model name\s*:\s*(.+)", handle.read())
            info["cpu_model"] = match.group(1).strip() if match else ""
        with open("/proc/meminfo", encoding="utf-8") as handle:
            match = re.search(r"MemTotal:\s*(\d+)", handle.read())
            info["memory_gb"] = round(int(match.group(1)) / 1024 / 1024, 2) if match else None
    except OSError:
        pass
    for key, command in (("cxx", ["g++", "--version"]), ("mpicxx", ["mpic++", "--version"])):
        if shutil.which(command[0]):
            output = subprocess.run(command, capture_output=True, text=True).stdout
            info[key] = output.splitlines()[0] if output else ""
    if shutil.which("ompi_info"):
        output = subprocess.run(["ompi_info", "--parsable", "--version", "ompi"],
                                capture_output=True, text=True).stdout
        match = re.search(r"ompi:version:full:([\d.]+)", output)
        info["open_mpi"] = match.group(1) if match else ""
    return info


def _run_once(workload: Workload, workers: Workers, scoring: Scoring, inputs) -> dict:
    timeout = config.BENCHMARK_TIMEOUT_SECONDS
    if workload.task == "search":
        library, query = inputs
        result = engine.search(query, library, scoring, workers, top=workload.top,
                               both_strands=workload.both_strands, timeout=timeout)
        return {"engine_ms": result["computation_time_ms"],
                "scoring_ms": result["scoring_phase_ms"],
                "wall_ms": result["wall_time_ms"],
                "cells": result["cells_computed"],
                "score": result["results"][0]["score"] if result["results"] else 0,
                "top_hit": result["results"][0]["reference_id"] if result["results"] else ""}
    seq1, seq2 = inputs
    result = engine.align(seq1, seq2, scoring, workers, timeout=timeout)
    return {"engine_ms": result["computation_time_ms"],
            "scoring_ms": result["computation_time_ms"],
            "wall_ms": result["wall_time_ms"],
            "cells": len(seq1) * len(seq2),
            "score": result["score"],
            "top_hit": f"{result['end1']},{result['end2']}"}


def prepare_inputs(workload: Workload):
    if workload.task == "search":
        library = datasets.get_library(f"synthetic:{workload.dataset}")
        return library, synthetic.load_query(workload.dataset)
    return pairwise_sequences(workload.pair_length)


def run_benchmark(plan: BenchmarkPlan,
                  progress: Callable[[int, int, str], None] | None = None) -> pd.DataFrame:
    """Runs every configuration; returns one row per measured repetition.

    Runs are interleaved: each round executes every configuration once, and the
    order rotates from round to round. CPU frequency and thermal state drift
    over time on laptops; running one configuration's repetitions back-to-back
    would charge that drift to whichever configuration happened to run first.
    """
    inputs = prepare_inputs(plan.workload)
    configurations = [w.normalized() for w in plan.configurations]
    rows = []
    rounds = plan.warmup + plan.repetitions
    total = len(configurations) * rounds
    done = 0
    for round_index in range(rounds):
        shift = round_index % len(configurations)
        order = configurations[shift:] + configurations[:shift]
        for position, workers in enumerate(order):
            if progress:
                progress(done, total, workers.label())
            measured = _run_once(plan.workload, workers, plan.scoring, inputs)
            done += 1
            if round_index < plan.warmup:
                continue
            rows.append({
                "workload": plan.workload.label, "task": plan.workload.task,
                "mode": workers.mode, "configuration": workers.label(),
                "processes": workers.processes, "threads": workers.threads,
                "workers": workers.total, "repetition": round_index - plan.warmup + 1,
                "order_position": position + 1,
                **measured,
            })
    if progress:
        progress(total, total, "done")
    order_index = {w.label(): i for i, w in enumerate(configurations)}
    frame = pd.DataFrame(rows)
    if not frame.empty:
        frame = frame.sort_values(["configuration", "repetition"],
                                  key=lambda s: s.map(order_index) if s.name == "configuration" else s,
                                  kind="stable").reset_index(drop=True)
    return frame


def speedup(sequential_ms: float, parallel_ms: float) -> float:
    return sequential_ms / parallel_ms if parallel_ms > 0 else float("nan")


def efficiency(speedup_value: float, workers: int) -> float:
    return speedup_value / workers * 100.0 if workers > 0 else float("nan")


def summarize(raw: pd.DataFrame, metric: str = "engine_ms") -> pd.DataFrame:
    """Median/variability per configuration plus speedup and efficiency vs sequential."""
    if raw.empty:
        return pd.DataFrame()
    groups = []
    for (mode, configuration, processes, threads, workers), group in raw.groupby(
            ["mode", "configuration", "processes", "threads", "workers"], sort=False):
        values = group[metric].tolist()
        groups.append({
            "workload": group["workload"].iloc[0], "mode": mode,
            "configuration": configuration, "processes": processes, "threads": threads,
            "workers": workers, "repetitions": len(values),
            "median_ms": statistics.median(values), "min_ms": min(values),
            "max_ms": max(values),
            "stdev_ms": statistics.stdev(values) if len(values) > 1 else 0.0,
            "median_wall_ms": statistics.median(group["wall_ms"].tolist()),
            "score": group["score"].iloc[0],
            "consistent_results": group["score"].nunique() == 1 and group["top_hit"].nunique() == 1,
        })
    summary = pd.DataFrame(groups)
    serial = summary.loc[summary["mode"] == "serial", "median_ms"]
    serial_wall = summary.loc[summary["mode"] == "serial", "median_wall_ms"]
    if not serial.empty:
        base, base_wall = float(serial.iloc[0]), float(serial_wall.iloc[0])
        summary["speedup"] = [speedup(base, v) for v in summary["median_ms"]]
        summary["efficiency_percent"] = [efficiency(s, w) for s, w in
                                         zip(summary["speedup"], summary["workers"])]
        summary["wall_speedup"] = [speedup(base_wall, v) for v in summary["median_wall_ms"]]
        summary["same_result_as_serial"] = summary["score"] == summary.loc[
            summary["mode"] == "serial", "score"].iloc[0]
    return summary


def save_results(raw: pd.DataFrame, summary: pd.DataFrame, hardware: dict,
                 folder: Path = config.BENCHMARK_DIR, tag: str = "") -> dict[str, Path]:
    folder.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    name = f"{stamp}{'-' + tag if tag else ''}"
    paths = {"raw": folder / f"{name}_raw.csv", "summary": folder / f"{name}_summary.csv",
             "hardware": folder / f"{name}_hardware.json"}
    raw.to_csv(paths["raw"], index=False)
    summary.to_csv(paths["summary"], index=False)
    paths["hardware"].write_text(json.dumps(hardware, indent=2) + "\n", encoding="utf-8")
    return paths


def load_saved_runs(folder: Path | None = None) -> list[dict]:
    folder = folder or config.BENCHMARK_DIR
    runs = []
    for summary_path in sorted(folder.glob("*_summary.csv"), reverse=True):
        stem = summary_path.name[:-len("_summary.csv")]
        hardware_path = folder / f"{stem}_hardware.json"
        raw_path = folder / f"{stem}_raw.csv"
        runs.append({
            "name": stem,
            "summary": pd.read_csv(summary_path),
            "raw": pd.read_csv(raw_path) if raw_path.exists() else pd.DataFrame(),
            "hardware": json.loads(hardware_path.read_text()) if hardware_path.exists() else {},
            "summary_path": summary_path,
        })
    return runs
