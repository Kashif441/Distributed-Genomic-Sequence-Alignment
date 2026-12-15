"""Execution of the native C++ engines.

Every call uses an argument list (never shell=True), runs in its own process
group so a timeout terminates mpirun and all of its ranks, and is validated
against the same limits the C++ code enforces, with clearer messages.
"""

from __future__ import annotations

import json
import os
import shutil
import signal
import subprocess
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

from . import config
from .datasets import Library, metadata_index
from .fasta import SequenceError, normalize_dna

MODES = ("serial", "openmp", "mpi", "hybrid")
MODE_LABELS = {
    "serial": "Sequential",
    "openmp": "OpenMP",
    "mpi": "MPI",
    "hybrid": "Hybrid MPI + OpenMP",
}


class EngineError(RuntimeError):
    """A failed engine run, with the engine's own error message."""


@dataclass
class Scoring:
    match: int = 2
    mismatch: int = -1
    gap: int = -2

    def validate(self) -> None:
        if not 1 <= self.match <= config.MAX_ABS_SCORE:
            raise SequenceError(f"Match score must be between 1 and {config.MAX_ABS_SCORE}.")
        for label, value in (("Mismatch", self.mismatch), ("Gap", self.gap)):
            if not -config.MAX_ABS_SCORE <= value <= 0:
                raise SequenceError(
                    f"{label} penalty must be between -{config.MAX_ABS_SCORE} and 0.")

    def args(self) -> list[str]:
        return ["--match", str(self.match), "--mismatch", str(self.mismatch),
                "--gap", str(self.gap)]


@dataclass
class Workers:
    mode: str = "serial"
    threads: int = 1
    processes: int = 1

    @property
    def total(self) -> int:
        return self.threads * self.processes

    def normalized(self) -> "Workers":
        if self.mode == "serial":
            return Workers("serial", 1, 1)
        if self.mode == "openmp":
            return Workers("openmp", self.threads, 1)
        if self.mode == "mpi":
            return Workers("mpi", 1, self.processes)
        return Workers("hybrid", self.threads, self.processes)

    def validate(self) -> None:
        if self.mode not in MODES:
            raise SequenceError(f"Unknown execution mode '{self.mode}'.")
        cpus = config.available_cpus()
        if self.threads < 1 or self.processes < 1:
            raise SequenceError("Thread and process counts must be at least 1.")
        if self.total > cpus:
            raise SequenceError(
                f"{self.processes} process(es) x {self.threads} thread(s) = {self.total} "
                f"workers exceeds the {cpus} available CPUs.")

    def label(self) -> str:
        if self.mode == "serial":
            return "Sequential"
        if self.mode == "openmp":
            return f"OpenMP · {self.threads} threads"
        if self.mode == "mpi":
            return f"MPI · {self.processes} processes"
        return f"Hybrid · {self.processes} × {self.threads}"


# ------------------------------------------------------------- availability

def engine_status() -> dict[str, dict]:
    """Which modes are genuinely runnable on this machine, and why not."""
    status = {}
    serial_ok = config.SERIAL_EXECUTABLE.exists() and os.access(config.SERIAL_EXECUTABLE, os.X_OK)
    mpirun = shutil.which(config.MPIRUN)
    mpi_ok = config.MPI_EXECUTABLE.exists() and mpirun is not None
    for mode in ("serial", "openmp"):
        status[mode] = {"available": serial_ok,
                        "reason": "" if serial_ok else "build/genome_align missing — run make"}
    for mode in ("mpi", "hybrid"):
        reason = ""
        if not config.MPI_EXECUTABLE.exists():
            reason = "build/genome_align_mpi missing — run make (requires mpic++)"
        elif mpirun is None:
            reason = f"'{config.MPIRUN}' not found on PATH"
        status[mode] = {"available": mpi_ok, "reason": reason}
    if config.available_cpus() < 2:
        status["hybrid"] = {"available": False, "reason": "needs at least 2 CPUs"}
    return status


def available_modes() -> list[str]:
    status = engine_status()
    return [mode for mode in MODES if status[mode]["available"]]


# ----------------------------------------------------------------- running

def build_command(task: str, workers: Workers, args: list[str]) -> list[str]:
    workers = workers.normalized()
    if workers.mode in ("serial", "openmp"):
        command = [str(config.SERIAL_EXECUTABLE), task, "--mode", workers.mode]
    else:
        command = [config.MPIRUN, *config.MPIRUN_FLAGS, "-np", str(workers.processes),
                   str(config.MPI_EXECUTABLE), task, "--mode", workers.mode]
    if workers.mode in ("openmp", "hybrid"):
        command += ["--threads", str(workers.threads)]
    return command + args


def _error_message(stderr: str, returncode: int) -> str:
    for line in stderr.splitlines():
        if line.startswith("Error:"):
            return line[len("Error:"):].strip()
    lines = [line for line in stderr.splitlines() if line.strip()]
    return lines[0] if lines else f"engine exited with status {returncode}"


def run_command(command: list[str], timeout: float = config.DEFAULT_TIMEOUT_SECONDS) -> tuple[dict, float]:
    """Runs an engine command; returns (parsed JSON, end-to-end wall time in ms)."""
    executable = command[0]
    if executable != config.MPIRUN and not Path(executable).exists():
        raise EngineError(f"Engine executable not found: {executable}. Run `make` first.")
    started = time.perf_counter()
    try:
        process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                   text=True, start_new_session=True, cwd=config.REPO_ROOT)
    except OSError as error:
        raise EngineError(f"Could not start the engine: {error}") from error
    try:
        stdout, stderr = process.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        _terminate(process)
        for stream in (process.stdout, process.stderr):
            if stream is not None:
                stream.close()
        raise EngineError(f"The computation exceeded the {timeout:.0f}-second time limit "
                          "and was stopped.") from None
    wall_ms = (time.perf_counter() - started) * 1000.0
    if process.returncode != 0:
        raise EngineError(_error_message(stderr, process.returncode))
    try:
        return json.loads(stdout), wall_ms
    except json.JSONDecodeError as error:
        raise EngineError(f"The engine returned unreadable output: {error}") from error


def _terminate(process: subprocess.Popen) -> None:
    """Stops the whole process group (mpirun and every rank)."""
    for sig in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(process.pid, sig)
        except (ProcessLookupError, PermissionError):
            return
        try:
            process.wait(timeout=3)
            return
        except subprocess.TimeoutExpired:
            continue


# ----------------------------------------------------------------- tasks

def align(sequence1: str, sequence2: str, scoring: Scoring, workers: Workers,
          export_matrix: bool = False, timeout: float = config.DEFAULT_TIMEOUT_SECONDS) -> dict:
    scoring.validate()
    workers = workers.normalized()
    workers.validate()
    seq1, conv1 = normalize_dna(sequence1, label="Sequence 1",
                                max_length=config.MAX_SEQUENCE_LENGTH)
    seq2, conv2 = normalize_dna(sequence2, label="Sequence 2",
                                max_length=config.MAX_SEQUENCE_LENGTH)
    cells = (len(seq1) + 1) * (len(seq2) + 1)
    if cells > config.MAX_PAIRWISE_CELLS:
        raise SequenceError(f"This alignment needs {cells:,} matrix cells; the limit is "
                            f"{config.MAX_PAIRWISE_CELLS:,} (about 6,000 × 6,000 bases).")
    if export_matrix:
        if workers.mode in ("mpi", "hybrid"):
            raise SequenceError("Matrix export is only available for Sequential and OpenMP "
                                "execution (distributed matrices are partitioned across ranks).")
        if (len(seq1) + 1 > config.MAX_MATRIX_EXPORT_SIDE or
                len(seq2) + 1 > config.MAX_MATRIX_EXPORT_SIDE or
                cells > config.MAX_MATRIX_EXPORT_CELLS):
            raise SequenceError("Matrix visualisation is limited to sequences of about 199 bases.")
    with tempfile.TemporaryDirectory(prefix="genomealign-") as folder:
        file1, file2 = Path(folder) / "seq1.txt", Path(folder) / "seq2.txt"
        file1.write_text(seq1)
        file2.write_text(seq2)
        args = ["--seq1-file", str(file1), "--seq2-file", str(file2), *scoring.args()]
        if export_matrix:
            args.append("--export-matrix")
        result, wall_ms = run_command(build_command("align", workers, args), timeout)
    result["wall_time_ms"] = wall_ms
    result["converted_ambiguous"] = [conv1, conv2]
    return result


def search(query: str, library: Library, scoring: Scoring, workers: Workers, top: int = 10,
           both_strands: bool = True, timeout: float = config.DEFAULT_TIMEOUT_SECONDS) -> dict:
    scoring.validate()
    workers = workers.normalized()
    workers.validate()
    sequence, converted = normalize_dna(query, label="Query",
                                        max_length=config.MAX_SEARCH_QUERY_LENGTH)
    if not 1 <= top <= config.MAX_TOP_HITS:
        raise SequenceError(f"Number of results must be between 1 and {config.MAX_TOP_HITS}.")
    if library.record_count == 0:
        raise SequenceError(f"The library '{library.label}' contains no records.")
    cells = len(sequence) * library.total_bases * (2 if both_strands else 1)
    if cells > config.MAX_SEARCH_CELLS:
        raise SequenceError(f"This search needs {cells:,} cells; the limit is "
                            f"{config.MAX_SEARCH_CELLS:,}. Use a shorter query or smaller library.")
    args = ["--query", sequence, *scoring.args(), "--top", str(top),
            "--strand", "both" if both_strands else "forward"]
    for path in library.fasta_paths:
        args += ["--library", str(path)]
    result, wall_ms = run_command(build_command("search", workers, args), timeout)
    result["wall_time_ms"] = wall_ms
    result["converted_ambiguous"] = converted
    result["library_key"] = library.key
    result["library_label"] = library.label
    result["library_kind"] = library.kind
    index = metadata_index()
    for hit in result["results"]:
        meta = index.get(hit["reference_id"], {})
        hit["organism"] = meta.get("organism", "")
        hit["gene"] = meta.get("gene", "") or meta.get("product", "")
        hit["category_label"] = meta.get("category_label", library.label)
        hit["source_url"] = meta.get("source_url", "")
        hit["genuine"] = bool(meta.get("genuine", False))
    return result
