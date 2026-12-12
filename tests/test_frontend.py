import json
import subprocess
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from streamlit.testing.v1 import AppTest


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY_ROOT))

from backend.app import format_plain_text_result  # noqa: E402
from backend.engine import (  # noqa: E402
    ENGINE_PATH,
    ENGINE_TIMEOUT_SECONDS,
    EngineError,
    run_cpp_alignment,
)
from backend.validation import (  # noqa: E402
    MAX_FASTA_FILE_BYTES,
    InputError,
    generate_synthetic_sequences,
    get_sequence,
    normalize_sequence,
    parse_fasta_bytes,
    validate_matrix_size,
)
from backend.visualizations import (  # noqa: E402
    color_alignment_html,
    gc_content_percent,
    runtime_history_figure,
    scoring_matrix_figure,
    summarize_alignment,
    wavefront_figure,
)


class ValidationTests(unittest.TestCase):
    def test_normalizes_manual_sequence_and_ignores_whitespace(self):
        self.assertEqual(normalize_sequence(" acg\n tn "), "ACGTN")

    def test_rejects_invalid_and_empty_sequence(self):
        with self.assertRaisesRegex(InputError, "invalid character"):
            normalize_sequence("ACGX", "Sequence 1")
        with self.assertRaisesRegex(InputError, "must not be empty"):
            normalize_sequence(" \n\t")

    def test_parses_single_record_fasta(self):
        contents = b"\xef\xbb\xbf>sample sequence\nacg\n tn\n"
        self.assertEqual(parse_fasta_bytes(contents, "sample.fa"), "ACGTN")

    def test_rejects_multiple_and_malformed_fasta_records(self):
        with self.assertRaisesRegex(InputError, "exactly one FASTA record"):
            parse_fasta_bytes(b">one\nACGT\n>two\nTGCA\n", "multiple.fa")
        with self.assertRaisesRegex(InputError, "FASTA header"):
            parse_fasta_bytes(b"ACGT\n", "no-header.fa")
        with self.assertRaisesRegex(InputError, "UTF-8"):
            parse_fasta_bytes(b">\xff", "invalid-encoding.fa")

    def test_rejects_oversized_fasta_upload(self):
        with self.assertRaisesRegex(InputError, "upload limit"):
            parse_fasta_bytes(
                b">sample\n" + b"A" * (MAX_FASTA_FILE_BYTES + 1), "large.fa"
            )

    def test_reads_uploaded_fasta_and_rejects_missing_file(self):
        upload = SimpleNamespace(
            name="query.fa",
            size=12,
            getvalue=lambda: b">query\nacgt\n",
        )
        self.assertEqual(get_sequence("", upload, "Query sequence"), "ACGT")
        with self.assertRaisesRegex(InputError, "must not be empty"):
            get_sequence("", None, "Query sequence")

    def test_rejects_oversized_matrix(self):
        with self.assertRaisesRegex(InputError, "scoring-matrix cells"):
            validate_matrix_size("A" * 1500, "C" * 1500)

    def test_synthetic_sequences_are_reproducible(self):
        first = generate_synthetic_sequences(80, 321)
        self.assertEqual(first, generate_synthetic_sequences(80, 321))
        self.assertEqual(len(first[0]), 80)
        self.assertTrue(set(first[0] + first[1]) <= set("ACGT"))


class EngineIntegrationTests(unittest.TestCase):
    def test_cpp_engine_returns_known_gapped_alignment(self):
        result = run_cpp_alignment("ACGT", "AGT", 2, -1, -1)
        self.assertEqual(result["score"], 5)
        self.assertEqual(result["aligned_sequence1"], "ACGT")
        self.assertEqual(result["aligned_sequence2"], "A-GT")
        self.assertEqual(result["identity_percent"], 75.0)
        self.assertGreaterEqual(result["computation_time_ms"], 0)
        self.assertNotIn("scoring_matrix", result)

    def test_cpp_matrix_export_is_the_engine_matrix_and_traceback(self):
        result = run_cpp_alignment("ACGT", "AGT", 2, -1, -1, include_matrix=True)
        self.assertEqual(result["scoring_matrix"][2][2], 1)
        self.assertEqual(result["scoring_matrix"][4][3], result["score"])
        self.assertEqual(
            result["traceback_path"], [[1, 1], [2, 1], [3, 2], [4, 3]]
        )
        figure = scoring_matrix_figure(result)
        self.assertEqual(
            [list(row) for row in figure.data[0].z], result["scoring_matrix"]
        )

    def test_missing_cpp_executable_has_actionable_error(self):
        missing_path = ENGINE_PATH.parent / "missing-genome-align"
        with self.assertRaisesRegex(EngineError, "build it with: make"):
            run_cpp_alignment("A", "A", 2, -1, -2, executable=missing_path)

    def test_cpp_engine_failure_is_reported(self):
        with self.assertRaisesRegex(EngineError, "Match score must be positive"):
            run_cpp_alignment("A", "A", 2, 1, -2)

    def test_cpp_engine_timeout_is_reported(self):
        with patch(
            "backend.engine.subprocess.run",
            side_effect=subprocess.TimeoutExpired("genome_align", ENGINE_TIMEOUT_SECONDS),
        ):
            with self.assertRaisesRegex(
                EngineError, f"{ENGINE_TIMEOUT_SECONDS}-second time limit"
            ):
                run_cpp_alignment("A", "A", 2, -1, -2)

    def test_matrix_export_limit_is_checked_before_subprocess(self):
        with patch("backend.engine.subprocess.run") as run:
            with self.assertRaisesRegex(EngineError, "limited to 40,000 cells"):
                run_cpp_alignment(
                    "A" * 200, "C" * 200, 2, -1, -2, include_matrix=True
                )
        run.assert_not_called()

    def test_invalid_engine_json_is_reported(self):
        completed = subprocess.CompletedProcess(
            args=[], returncode=0, stdout="{invalid", stderr=""
        )
        with patch("backend.engine.subprocess.run", return_value=completed):
            with self.assertRaisesRegex(EngineError, "invalid JSON"):
                run_cpp_alignment("A", "A", 2, -1, -2)

    def test_engine_uses_safe_argument_list_and_timeout(self):
        expected = {
            "sequence1": "A",
            "sequence2": "A",
            "scoring": {"match": 2, "mismatch": -1, "gap": -2},
            "score": 2,
            "aligned_sequence1": "A",
            "aligned_sequence2": "A",
            "start1": 0,
            "end1": 1,
            "start2": 0,
            "end2": 1,
            "identity_percent": 100.0,
            "computation_time_ms": 0.1,
        }
        completed = subprocess.CompletedProcess(
            args=[], returncode=0, stdout=json.dumps(expected), stderr=""
        )
        with patch("backend.engine.subprocess.run", return_value=completed) as run:
            run_cpp_alignment("A", "A", 2, -1, -2)

        args, kwargs = run.call_args
        self.assertIsInstance(args[0], list)
        self.assertNotIn("shell", kwargs)
        self.assertEqual(kwargs["timeout"], ENGINE_TIMEOUT_SECONDS)
        self.assertIn("--seq1", args[0])


class VisualizationTests(unittest.TestCase):
    def test_alignment_statistics_and_escaped_markup(self):
        stats = summarize_alignment("AC-G", "ATCG")
        self.assertEqual(stats, {
            "alignment_length": 4,
            "matches": 2,
            "mismatches": 1,
            "gaps": 1,
        })
        markup = color_alignment_html("<", "A")
        self.assertIn("&lt;", markup)
        self.assertNotIn("<span class=\"alignment-match\"><</span>", markup)

    def test_gc_content_excludes_unknown_bases(self):
        self.assertEqual(gc_content_percent("GNCAT"), 50.0)
        self.assertIsNone(gc_content_percent("NNN"))

    def test_performance_and_wavefront_figures_use_supplied_data(self):
        history = [{"Runtime (ms)": 1.25}]
        self.assertEqual(runtime_history_figure(history).data[0].y, (1.25,))
        self.assertEqual(len(wavefront_figure(4, 5).data[0].z), 4)

    def test_plain_text_download_contains_engine_result(self):
        result = {
            "score": 5,
            "identity_percent": 75.0,
            "computation_time_ms": 0.1,
            "start1": 0,
            "end1": 4,
            "start2": 0,
            "end2": 3,
            "aligned_sequence1": "ACGT",
            "aligned_sequence2": "A-GT",
        }
        inputs = {"mode": "Sequential"}
        stats = summarize_alignment("ACGT", "A-GT")
        text = format_plain_text_result(result, inputs, stats)
        self.assertIn("Score: 5", text)
        self.assertIn("Reference  ACGT", text)
        self.assertIn("Query      A-GT", text)


class StreamlitApplicationTests(unittest.TestCase):
    def navigate_to(self, app, page):
        navigation = next(
            radio for radio in app.radio if radio.label == "Primary navigation"
        )
        navigation.set_value(page)
        app.run(timeout=30)

    def test_landing_call_to_action_opens_pairwise_workspace(self):
        app = AppTest.from_file(str(REPOSITORY_ROOT / "backend" / "app.py")).run(
            timeout=30
        )
        self.assertEqual(len(app.exception), 0)
        self.assertIn("Start Exploring", [button.label for button in app.button])
        self.assertIn("Explore Datasets", [button.label for button in app.button])

        next(button for button in app.button if button.label == "Start Exploring").click()
        app.run(timeout=30)

        self.assertEqual(len(app.exception), 0)
        self.assertIn("Run Alignment", [button.label for button in app.button])

        self.navigate_to(app, "Home")
        next(
            button for button in app.button if button.label == "Explore Datasets"
        ).click()
        app.run(timeout=30)

        self.assertEqual(len(app.exception), 0)
        self.assertEqual(app.session_state["primary_navigation"], "Dataset Library")
        self.assertTrue(
            any("dataset browser" in block.value.lower() for block in app.markdown)
        )

    def test_dashboard_runs_engine_and_exposes_downloads(self):
        app = AppTest.from_file(str(REPOSITORY_ROOT / "backend" / "app.py")).run(
            timeout=30
        )
        self.navigate_to(app, "Pairwise Alignment")
        self.assertEqual(len(app.exception), 0)
        self.assertIn("Run Alignment", [button.label for button in app.button])

        next(button for button in app.button if button.label == "Run Alignment").click()
        app.run(timeout=30)

        self.assertEqual(len(app.exception), 0)
        metrics = {metric.label: metric.value for metric in app.metric}
        self.assertEqual(metrics["Optimal score"], "8")
        self.assertEqual(metrics["Identity"], "100.00%")
        downloads = app.get("download_button")
        self.assertEqual(
            {download.label for download in downloads},
            {"Download JSON result", "Download plain-text alignment"},
        )

    def test_dashboard_hides_stale_result_after_sequence_edit(self):
        app = AppTest.from_file(str(REPOSITORY_ROOT / "backend" / "app.py")).run(
            timeout=30
        )
        self.navigate_to(app, "Pairwise Alignment")
        next(button for button in app.button if button.label == "Run Alignment").click()
        app.run(timeout=30)
        app.text_area[0].set_value("TTTT")
        app.run(timeout=30)

        self.assertEqual(len(app.exception), 0)
        self.assertTrue(
            any(
                "Inputs or settings changed" in warning.value
                for warning in app.warning
            )
        )

    def test_dashboard_reports_invalid_manual_input(self):
        app = AppTest.from_file(str(REPOSITORY_ROOT / "backend" / "app.py")).run(
            timeout=30
        )
        self.navigate_to(app, "Pairwise Alignment")
        app.text_area[0].set_value("ACGX")
        app.run(timeout=30)

        self.assertEqual(len(app.exception), 0)
        self.assertTrue(
            any("invalid character" in error.value for error in app.error)
        )

    def test_sequence_editor_state_survives_navigation(self):
        app = AppTest.from_file(str(REPOSITORY_ROOT / "backend" / "app.py")).run(
            timeout=30
        )
        self.navigate_to(app, "Pairwise Alignment")
        app.text_area[0].set_value("ACGTTGCA")
        app.run(timeout=30)
        self.assertEqual(app.text_area[0].value, "ACGTTGCA")

        self.navigate_to(app, "Performance Lab")
        self.assertEqual(
            app.session_state["saved_reference_sequence"], "ACGTTGCA"
        )
        self.navigate_to(app, "Pairwise Alignment")

        self.assertEqual(app.text_area[0].value, "ACGTTGCA")
        self.assertEqual(len(app.exception), 0)

    def test_unimplemented_reference_pages_are_explicit_empty_states(self):
        app = AppTest.from_file(str(REPOSITORY_ROOT / "backend" / "app.py")).run(
            timeout=30
        )
        for page, message in (
            ("Reference Search", "no verified NCBI reference records"),
            ("Dataset Library", "not implemented yet"),
        ):
            self.navigate_to(app, page)
            self.assertTrue(
                any(message in block.value for block in app.markdown)
            )
            self.assertIn(
                "Open pairwise alignment",
                [button.label for button in app.button],
            )


if __name__ == "__main__":
    unittest.main()
