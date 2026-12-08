import subprocess
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

from streamlit.testing.v1 import AppTest


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY_ROOT))

from backend.app import (  # noqa: E402
    ENGINE_PATH,
    EngineError,
    InputError,
    normalize_sequence,
    parse_fasta_bytes,
    run_cpp_alignment,
    validate_matrix_size,
)


class FrontendBackendTests(unittest.TestCase):
    def test_normalizes_manual_sequence(self):
        self.assertEqual(normalize_sequence(" acg\n tn "), "ACGTN")

    def test_rejects_invalid_and_empty_sequence(self):
        with self.assertRaisesRegex(InputError, "invalid character"):
            normalize_sequence("ACGX", "Sequence 1")
        with self.assertRaisesRegex(InputError, "must not be empty"):
            normalize_sequence(" \n\t")

    def test_parses_single_record_fasta(self):
        contents = b">sample sequence\nacg\n tn\n"
        self.assertEqual(parse_fasta_bytes(contents, "sample.fa"), "ACGTN")

    def test_rejects_multiple_fasta_records(self):
        contents = b">one\nACGT\n>two\nTGCA\n"
        with self.assertRaisesRegex(InputError, "exactly one FASTA record"):
            parse_fasta_bytes(contents, "multiple.fa")

    def test_rejects_oversized_matrix(self):
        with self.assertRaisesRegex(InputError, "scoring-matrix cells"):
            validate_matrix_size("A" * 1500, "C" * 1500)

    def test_cpp_engine_returns_known_alignment(self):
        result = run_cpp_alignment("ACGT", "AGT", 2, -1, -1)
        self.assertEqual(result["score"], 5)
        self.assertEqual(result["aligned_sequence1"], "ACGT")
        self.assertEqual(result["aligned_sequence2"], "A-GT")
        self.assertEqual(result["identity_percent"], 75.0)
        self.assertGreaterEqual(result["computation_time_ms"], 0)

    def test_missing_cpp_executable_has_actionable_error(self):
        missing_path = ENGINE_PATH.parent / "missing-genome-align"
        with self.assertRaisesRegex(EngineError, "build it with: make"):
            run_cpp_alignment("A", "A", 2, -1, -2, missing_path)

    def test_cpp_engine_failure_is_reported(self):
        with self.assertRaisesRegex(EngineError, "engine rejected the request"):
            run_cpp_alignment("A", "A", 2, 1, -2)

    def test_cpp_engine_timeout_is_reported(self):
        with patch(
            "backend.app.subprocess.run",
            side_effect=subprocess.TimeoutExpired("genome_align", 30),
        ):
            with self.assertRaisesRegex(EngineError, "30-second time limit"):
                run_cpp_alignment("A", "A", 2, -1, -2)

    def test_streamlit_page_runs_cpp_engine(self):
        app = AppTest.from_file(str(REPOSITORY_ROOT / "backend" / "app.py")).run(
            timeout=10
        )
        self.assertEqual(len(app.exception), 0)

        run_button = next(button for button in app.button if button.label == "Run Alignment")
        run_button.click().run(timeout=10)

        self.assertEqual(len(app.exception), 0)
        self.assertEqual(len(app.metric), 3)
        self.assertEqual(app.metric[0].value, "8")
        self.assertEqual(app.metric[1].value, "100.00%")


if __name__ == "__main__":
    unittest.main()
