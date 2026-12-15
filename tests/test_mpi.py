"""MPI and hybrid engine tests: results must equal the serial engine exactly.

Usage: python tests/test_mpi.py build/genome_align build/genome_align_mpi
"""

import json
import os
import random
import shlex
import subprocess
import sys
import tempfile

MPIRUN = os.environ.get("MPIRUN", "mpirun")
MPIRUN_FLAGS = shlex.split(os.environ.get("MPIRUN_FLAGS", "--use-hwthread-cpus --bind-to none"))


def run(command, check=True):
    completed = subprocess.run(command, capture_output=True, text=True, timeout=300)
    if check and completed.returncode != 0:
        raise AssertionError(f"{command} failed:\n{completed.stderr}")
    return completed


def mpi(executable, processes, *args, check=True):
    return run([MPIRUN, *MPIRUN_FLAGS, "-np", str(processes), executable, *args], check=check)


PAIR_KEYS = ("score", "aligned_sequence1", "aligned_sequence2", "start1", "end1",
             "start2", "end2", "matches", "mismatches", "gaps")


def test_pairwise(serial_exe, mpi_exe):
    rng = random.Random(3)
    cases = [("ACGTACGT", "ACGTCGT"), ("AAAA", "TTTT"), ("ACGT", "A")]
    for _ in range(6):
        alphabet = rng.choice(["ACGT", "AC"])
        cases.append(("".join(rng.choice(alphabet) for _ in range(rng.randint(20, 700))),
                      "".join(rng.choice(alphabet) for _ in range(rng.randint(5, 700)))))
    configs = [("mpi", 1, 1), ("mpi", 2, 1), ("mpi", 3, 1), ("mpi", 4, 1),
               ("hybrid", 2, 2), ("hybrid", 3, 2)]
    for index, (a, b) in enumerate(cases):
        expected = json.loads(run([serial_exe, "--seq1", a, "--seq2", b]).stdout)
        for mode, processes, threads in configs:
            args = ["--seq1", a, "--seq2", b, "--mode", mode, "--tile", str(7 + index * 13)]
            if mode == "hybrid":
                args += ["--threads", str(threads)]
            result = json.loads(mpi(mpi_exe, processes, *args).stdout)
            assert result["engine"] == {"mode": mode, "threads": threads,
                                        "processes": processes}, result["engine"]
            for key in PAIR_KEYS:
                assert result[key] == expected[key], (index, mode, processes, key)


def test_search(serial_exe, mpi_exe):
    rng = random.Random(17)
    records = {}
    for i in range(23):  # deliberately not divisible by the process counts
        length = rng.choice([120, 300, 900, 1500])
        records[f"R{i:02d}"] = "".join(rng.choice("ACGT") for _ in range(length))
    records["R23"] = records["R05"]  # exact duplicate -> tie must rank by index
    with tempfile.TemporaryDirectory() as folder:
        library = os.path.join(folder, "lib.fasta")
        with open(library, "w") as handle:
            for name, sequence in records.items():
                handle.write(f">{name} test record\n{sequence}\n")
        source = records["R05"]
        queries = {
            "exact": source[10:110],
            "reverse": "".join({"A": "T", "C": "G", "G": "C", "T": "A"}[c]
                               for c in reversed(source[10:110])),
        }
        for label, query in queries.items():
            base = ["search", "--query", query, "--library", library, "--top", "8"]
            expected = json.loads(run([serial_exe, *base]).stdout)
            top = expected["results"][0]
            assert top["reference_id"] == "R05", label
            assert top["identity_percent"] == 100.0 and top["query_coverage_percent"] == 100.0
            assert expected["results"][1]["reference_id"] == "R23" and top["tied"]
            assert top["orientation"] == ("forward" if label == "exact" else "reverse_complement")
            for mode, processes, threads in [("mpi", 1, 1), ("mpi", 2, 1), ("mpi", 4, 1),
                                             ("mpi", 7, 1), ("hybrid", 2, 3), ("hybrid", 4, 2)]:
                args = [*base, "--mode", mode]
                if mode == "hybrid":
                    args += ["--threads", str(threads)]
                result = json.loads(mpi(mpi_exe, processes, *args).stdout)
                assert result["engine"]["processes"] == processes
                assert len(result["rank_load"]) == processes
                assert sum(r["comparisons"] for r in result["rank_load"]) == 48
                got = [(r["reference_id"], r["score"], r["orientation"], r["reference_start"])
                       for r in result["results"]]
                want = [(r["reference_id"], r["score"], r["orientation"], r["reference_start"])
                        for r in expected["results"]]
                assert got == want, (label, mode, processes)
                assert result["cells_computed"] == expected["cells_computed"]


def test_errors(mpi_exe):
    bad = mpi(mpi_exe, 2, "--seq1", "ACGX", "--seq2", "ACGT", check=False)
    assert bad.returncode != 0 and "only A, C, G, T, and N" in bad.stderr
    threads = mpi(mpi_exe, 2, "--seq1", "A", "--seq2", "A", "--threads", "2", check=False)
    assert threads.returncode != 0 and "--mode hybrid" in threads.stderr
    matrix = mpi(mpi_exe, 2, "--seq1", "A", "--seq2", "A", "--export-matrix", check=False)
    assert matrix.returncode != 0 and "not available for distributed" in matrix.stderr
    cpus = os.cpu_count() or 1
    over = mpi(mpi_exe, 2, "--seq1", "A", "--seq2", "A", "--mode", "hybrid",
               "--threads", str(cpus), check=False)
    assert over.returncode != 0 and "oversubscription refused" in over.stderr


def main():
    serial_exe, mpi_exe = sys.argv[1], sys.argv[2]
    test_pairwise(serial_exe, mpi_exe)
    test_search(serial_exe, mpi_exe)
    test_errors(mpi_exe)
    print("All MPI and hybrid tests passed (pairwise, search, error handling).")


if __name__ == "__main__":
    main()
