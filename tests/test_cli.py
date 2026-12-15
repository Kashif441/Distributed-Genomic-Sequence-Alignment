"""CLI / JSON integration tests for build/genome_align (serial and OpenMP)."""

import json
import os
import random
import subprocess
import sys
import tempfile


def run(executable, *args, check=True):
    completed = subprocess.run(
        [executable, *args], capture_output=True, text=True, timeout=120
    )
    if check and completed.returncode != 0:
        raise AssertionError(f"{args} failed: {completed.stderr}")
    return completed


def run_json(executable, *args):
    return json.loads(run(executable, *args).stdout)


def test_backward_compatible_output(executable):
    result = run_json(executable, "--seq1", "acgt", "--seq2", "ACGT")
    assert result["sequence1"] == "ACGT"
    assert result["score"] == 8
    assert result["aligned_sequence1"] == "ACGT"
    assert result["aligned_sequence2"] == "ACGT"
    assert result["identity_percent"] == 100.0
    assert result["scoring"] == {"match": 2, "mismatch": -1, "gap": -2}
    assert result["computation_time_ms"] >= 0
    for key in ("start1", "end1", "start2", "end2"):
        assert key in result

    result = run_json(executable, "--seq1", "ACGT", "--seq2", "AGT",
                      "--match", "2", "--mismatch", "-1", "--gap", "-1")
    assert result["score"] == 5
    assert result["aligned_sequence1"] == "ACGT"
    assert result["aligned_sequence2"] == "A-GT"
    assert result["identity_percent"] == 75.0


def test_known_answer_all_shared_memory_modes(executable):
    for extra in ([], ["align"], ["--mode", "openmp", "--threads", "4", "--tile", "2"]):
        args = ["--seq1", "ACGTACGT", "--seq2", "ACGTCGT",
                "--match", "2", "--mismatch", "-1", "--gap", "-2"]
        if extra[:1] == ["align"]:
            args = ["align", *args]
        else:
            args = [*args, *extra]
        result = run_json(executable, *args)
        assert result["score"] == 12, result
        assert result["aligned_sequence1"] == "ACGTACGT"
        assert result["aligned_sequence2"] == "ACGT-CGT"
        assert result["identity_percent"] == 87.5
        assert (result["matches"], result["mismatches"], result["gaps"]) == (7, 0, 1)
        assert result["alignment_length"] == 8
        assert result["query_coverage_percent"] == 100.0


def test_openmp_matches_serial(executable):
    rng = random.Random(5)
    for trial in range(15):
        a = "".join(rng.choice("ACGT") for _ in range(rng.randint(50, 400)))
        b = "".join(rng.choice("ACGT") for _ in range(rng.randint(50, 400)))
        serial = run_json(executable, "--seq1", a, "--seq2", b)
        parallel = run_json(executable, "--seq1", a, "--seq2", b, "--mode", "openmp",
                            "--threads", str(1 + trial % 4), "--tile", str(8 + trial))
        for key in ("score", "aligned_sequence1", "aligned_sequence2",
                    "start1", "end1", "start2", "end2"):
            assert serial[key] == parallel[key], (trial, key)


def test_matrix_export(executable):
    result = run_json(executable, "--seq1", "ACGTACGT", "--seq2", "ACGTCGT", "--export-matrix")
    matrix = result["matrix"]
    assert matrix["rows"] == 9 and matrix["columns"] == 8
    assert len(matrix["values"]) == 9 and len(matrix["values"][0]) == 8
    end = matrix["traceback_path"][-1]
    assert matrix["values"][end[0]][end[1]] == result["score"]
    too_big = run(executable, "--seq1", "A" * 400, "--seq2", "ACGT", "--export-matrix",
                  check=False)
    assert too_big.returncode != 0 and "Matrix export is limited" in too_big.stderr


def test_search(executable):
    rng = random.Random(9)
    records = {f"SYN{i:03d}": "".join(rng.choice("ACGT") for _ in range(rng.randint(200, 600)))
               for i in range(20)}
    with tempfile.TemporaryDirectory() as folder:
        library = os.path.join(folder, "library.fasta")
        with open(library, "w") as handle:
            for name, sequence in records.items():
                handle.write(f">{name} synthetic record {name}\n{sequence}\n")
        query = records["SYN007"][30:180]
        outputs = []
        for mode in (["--mode", "serial"], ["--mode", "openmp", "--threads", "4"]):
            outputs.append(run_json(executable, "search", "--query", query,
                                    "--library", library, "--top", "5", *mode))
        serial, parallel = outputs
        assert serial["task"] == "search"
        assert serial["references_searched"] == 20
        assert serial["comparisons"] == 40
        assert serial["results"][0]["reference_id"] == "SYN007"
        assert serial["results"][0]["identity_percent"] == 100.0
        assert serial["results"][0]["query_coverage_percent"] == 100.0
        assert serial["results"][0]["orientation"] == "forward"
        assert serial["results"][0]["reference_start"] == 30
        assert [r["reference_id"] for r in serial["results"]] == \
            [r["reference_id"] for r in parallel["results"]]
        assert [r["score"] for r in serial["results"]] == [r["score"] for r in parallel["results"]]

        missing = run(executable, "search", "--query", "ACGT", "--library",
                      os.path.join(folder, "missing.fasta"), check=False)
        assert missing.returncode != 0 and "Cannot open reference library" in missing.stderr


def test_invalid_input(executable):
    invalid = run(executable, "--seq1", "ACGX", "--seq2", "ACGT", check=False)
    assert invalid.returncode != 0
    assert "only A, C, G, T, and N" in invalid.stderr
    wrong_mode = run(executable, "--seq1", "A", "--seq2", "A", "--mode", "mpi", check=False)
    assert wrong_mode.returncode != 0 and "genome_align_mpi" in wrong_mode.stderr
    threads = run(executable, "--seq1", "A", "--seq2", "A", "--threads", "4", check=False)
    assert threads.returncode != 0 and "--mode openmp" in threads.stderr


def main():
    executable = sys.argv[1]
    tests = [test_backward_compatible_output, test_known_answer_all_shared_memory_modes,
             test_openmp_matches_serial, test_matrix_export, test_search, test_invalid_input]
    for test in tests:
        test(executable)
    print(f"All CLI JSON tests passed ({len(tests)} groups).")


if __name__ == "__main__":
    main()
