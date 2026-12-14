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
