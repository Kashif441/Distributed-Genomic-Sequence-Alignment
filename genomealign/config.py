"""Repository paths and safety limits (kept consistent with include/smith_waterman.h)."""

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
BUILD_DIR = REPO_ROOT / "build"
DATA_DIR = REPO_ROOT / "data"
REAL_DIR = DATA_DIR / "real"
CUSTOM_DIR = DATA_DIR / "custom"
SYNTHETIC_DIR = DATA_DIR / "synthetic"
TEST_CASES_DIR = DATA_DIR / "test_cases"
METADATA_PATH = DATA_DIR / "metadata.json"
SOURCES_PATH = DATA_DIR / "sources.json"
RESULTS_DIR = REPO_ROOT / "results"
BENCHMARK_DIR = RESULTS_DIR / "benchmarks"

SERIAL_EXECUTABLE = BUILD_DIR / "genome_align"
MPI_EXECUTABLE = BUILD_DIR / "genome_align_mpi"
MPIRUN = os.environ.get("GENOMEALIGN_MPIRUN", "mpirun")
MPIRUN_FLAGS = ["--use-hwthread-cpus", "--bind-to", "none"]

# Mirrors genome_limits in the C++ engine; checked here first for clear messages.
MAX_SEQUENCE_LENGTH = 100_000
MAX_PAIRWISE_CELLS = 36_000_000
MAX_MATRIX_EXPORT_CELLS = 40_000
MAX_MATRIX_EXPORT_SIDE = 300
MAX_SEARCH_QUERY_LENGTH = 5_000
MAX_REFERENCE_LENGTH = 7_000
MAX_SEARCH_CELLS = 20_000_000_000
MAX_ABS_SCORE = 100
MAX_TOP_HITS = 100

# Upload / import safety.
MAX_UPLOAD_BYTES = 5 * 1024 * 1024
MAX_FASTA_RECORDS = 5_000
MAX_IMPORT_ACCESSIONS = 20

# Execution safety.
DEFAULT_TIMEOUT_SECONDS = 180
BENCHMARK_TIMEOUT_SECONDS = 600


def available_cpus() -> int:
    """CPUs usable by this process (respects affinity masks where available)."""
    try:
        return len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        return os.cpu_count() or 1
