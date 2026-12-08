import json
import math
import subprocess
from pathlib import Path

from backend.validation import (
    MAX_MATRIX_EXPORT_CELLS,
    normalize_sequence,
    validate_matrix_size,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]
ENGINE_PATH = PROJECT_ROOT / "build" / "genome_align"
ENGINE_TIMEOUT_SECONDS = 30


class EngineError(RuntimeError):
    """Raised when the C++ executable cannot return a valid alignment."""


def _validate_engine_result(
    result, sequence1, sequence2, scoring, include_matrix
):
    required_fields = {
        "sequence1",
        "sequence2",
        "scoring",
        "score",
        "aligned_sequence1",
        "aligned_sequence2",
        "start1",
        "end1",
        "start2",
        "end2",
        "identity_percent",
        "computation_time_ms",
    }
    if not isinstance(result, dict) or not required_fields.issubset(result):
        raise EngineError("The C++ engine JSON is missing required result fields.")
    if result["sequence1"] != sequence1 or result["sequence2"] != sequence2:
        raise EngineError("The C++ engine returned different input sequences.")
    engine_scoring = result["scoring"]
    if (
        not isinstance(engine_scoring, dict)
        or set(engine_scoring) != {"match", "mismatch", "gap"}
        or any(type(value) is not int for value in engine_scoring.values())
        or engine_scoring != scoring
    ):
        raise EngineError("The C++ engine returned different scoring parameters.")
    if (
        not isinstance(result["aligned_sequence1"], str)
        or not isinstance(result["aligned_sequence2"], str)
        or len(result["aligned_sequence1"]) != len(result["aligned_sequence2"])
    ):
        raise EngineError("The C++ engine returned an invalid alignment.")
    if (
        not isinstance(result["score"], int)
        or isinstance(result["score"], bool)
        or result["score"] < 0
        or not isinstance(result["identity_percent"], (int, float))
        or isinstance(result["identity_percent"], bool)
        or not math.isfinite(result["identity_percent"])
        or not 0 <= result["identity_percent"] <= 100
        or not isinstance(result["computation_time_ms"], (int, float))
        or isinstance(result["computation_time_ms"], bool)
        or not math.isfinite(result["computation_time_ms"])
        or result["computation_time_ms"] < 0
    ):
        raise EngineError("The C++ engine returned invalid numeric result fields.")

    coordinates = ("start1", "end1", "start2", "end2")
    if any(
        not isinstance(result[field], int) or isinstance(result[field], bool)
        for field in coordinates
    ):
        raise EngineError("The C++ engine returned invalid alignment coordinates.")
    if not (
        0 <= result["start1"] <= result["end1"] <= len(sequence1)
        and 0 <= result["start2"] <= result["end2"] <= len(sequence2)
    ):
        raise EngineError("The C++ engine returned out-of-range alignment coordinates.")

    aligned1 = result["aligned_sequence1"]
    aligned2 = result["aligned_sequence2"]
    if (
        any(base not in "ACGTN-" for base in aligned1 + aligned2)
        or aligned1.replace("-", "") != sequence1[result["start1"] : result["end1"]]
        or aligned2.replace("-", "") != sequence2[result["start2"] : result["end2"]]
        or (result["score"] > 0 and not aligned1)
    ):
        raise EngineError("The C++ engine returned an alignment inconsistent with its inputs.")

    if include_matrix:
        matrix = result.get("scoring_matrix")
        path = result.get("traceback_path")
        expected_rows = len(sequence1) + 1
        expected_columns = len(sequence2) + 1
        if (
            not isinstance(matrix, list)
            or len(matrix) != expected_rows
            or any(
                not isinstance(row, list)
                or len(row) != expected_columns
                or any(
                    not isinstance(value, int) or isinstance(value, bool)
                    for value in row
                )
                for row in matrix
            )
        ):
            raise EngineError("The C++ engine returned an invalid scoring matrix.")
        if not isinstance(path, list) or any(
            not isinstance(cell, list)
            or len(cell) != 2
            or any(
                not isinstance(index, int) or isinstance(index, bool)
                for index in cell
            )
            for cell in path
        ):
            raise EngineError("The C++ engine returned an invalid traceback path.")
        if any(
            not (0 <= cell[0] < expected_rows and 0 <= cell[1] < expected_columns)
            for cell in path
        ):
            raise EngineError("The C++ engine returned an out-of-range traceback path.")
        if max(max(row) for row in matrix) != result["score"]:
            raise EngineError("The C++ engine matrix does not match its optimal score.")
    return result


def run_cpp_alignment(
    sequence1,
    sequence2,
    match_score,
    mismatch_penalty,
    gap_penalty,
    include_matrix=False,
    executable=ENGINE_PATH,
):
    sequence1 = normalize_sequence(sequence1, "Sequence 1")
    sequence2 = normalize_sequence(sequence2, "Sequence 2")
    cell_count = validate_matrix_size(sequence1, sequence2)
    if include_matrix and cell_count > MAX_MATRIX_EXPORT_CELLS:
        raise EngineError(
            f"Scoring-matrix export is limited to {MAX_MATRIX_EXPORT_CELLS:,} cells."
        )
    if (
        not isinstance(match_score, int)
        or not isinstance(mismatch_penalty, int)
        or not isinstance(gap_penalty, int)
        or match_score <= 0
        or mismatch_penalty > 0
        or gap_penalty > 0
    ):
        raise EngineError(
            "Match score must be positive; mismatch and gap penalties must not be positive."
        )
    if not executable.is_file():
        raise EngineError(
            f"C++ engine not found at {executable}. From the repository root, "
            "build it with: make"
        )

    command = [
        str(executable),
        "--seq1",
        sequence1,
        "--seq2",
        sequence2,
        "--match",
        str(match_score),
        "--mismatch",
        str(mismatch_penalty),
        "--gap",
        str(gap_penalty),
    ]
    if include_matrix:
        command.append("--include-matrix")

    try:
        completed = subprocess.run(
            command,
            cwd=PROJECT_ROOT,
            capture_output=True,
            text=True,
            check=True,
            timeout=ENGINE_TIMEOUT_SECONDS,
        )
    except subprocess.TimeoutExpired as error:
        raise EngineError(
            f"Alignment exceeded the {ENGINE_TIMEOUT_SECONDS}-second time limit. "
            "Try shorter sequences."
        ) from error
    except subprocess.CalledProcessError as error:
        details = (error.stderr or "").strip()
        if details:
            raise EngineError(f"The C++ engine rejected the request: {details}") from error
        raise EngineError(
            f"The C++ engine exited with status {error.returncode}."
        ) from error
    except OSError as error:
        raise EngineError(f"Could not start the C++ engine: {error}") from error

    try:
        result = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        raise EngineError("The C++ engine returned invalid JSON.") from error
    scoring = {
        "match": match_score,
        "mismatch": mismatch_penalty,
        "gap": gap_penalty,
    }
    return _validate_engine_result(
        result, sequence1, sequence2, scoring, include_matrix
    )
