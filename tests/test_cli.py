import json
import subprocess
import sys


def main():
    executable = sys.argv[1]

    exact_match = subprocess.run(
        [executable, "--seq1", "acgt", "--seq2", "ACGT"],
        check=True,
        capture_output=True,
        text=True,
    )
    result = json.loads(exact_match.stdout)
    assert result["sequence1"] == "ACGT"
    assert result["score"] == 8
    assert result["aligned_sequence1"] == "ACGT"
    assert result["aligned_sequence2"] == "ACGT"
    assert result["identity_percent"] == 100.0
    assert result["scoring"] == {"match": 2, "mismatch": -1, "gap": -2}
    assert result["computation_time_ms"] >= 0
    assert "scoring_matrix" not in result
    assert "traceback_path" not in result

    gapped_match = subprocess.run(
        [
            executable,
            "--seq1",
            "ACGT",
            "--seq2",
            "AGT",
            "--match",
            "2",
            "--mismatch",
            "-1",
            "--gap",
            "-1",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    result = json.loads(gapped_match.stdout)
    assert result["score"] == 5
    assert result["aligned_sequence1"] == "ACGT"
    assert result["aligned_sequence2"] == "A-GT"
    assert result["identity_percent"] == 75.0

    matrix_output = subprocess.run(
        [
            executable,
            "--seq1",
            "ACGT",
            "--seq2",
            "AGT",
            "--mismatch",
            "-1",
            "--gap",
            "-1",
            "--include-matrix",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    result = json.loads(matrix_output.stdout)
    assert result["score"] == 5
    assert len(result["scoring_matrix"]) == 5
    assert all(len(row) == 4 for row in result["scoring_matrix"])
    assert result["scoring_matrix"][2][2] == 1
    assert result["scoring_matrix"][4][3] == result["score"]
    assert result["traceback_path"] == [[1, 1], [2, 1], [3, 2], [4, 3]]

    oversized_export = subprocess.run(
        [
            executable,
            "--seq1",
            "A" * 200,
            "--seq2",
            "C" * 200,
            "--include-matrix",
        ],
        capture_output=True,
        text=True,
    )
    assert oversized_export.returncode != 0
    assert "limited to 40,000 cells" in oversized_export.stderr

    invalid_input = subprocess.run(
        [executable, "--seq1", "ACGX", "--seq2", "ACGT"],
        capture_output=True,
        text=True,
    )
    assert invalid_input.returncode != 0
    assert "only A, C, G, T, and N" in invalid_input.stderr

    print("All CLI JSON tests passed.")


if __name__ == "__main__":
    main()
