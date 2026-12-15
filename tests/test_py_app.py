"""Frontend integration tests: every page renders and the workspaces perform real runs."""

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from streamlit.testing.v1 import AppTest  # noqa: E402

from genomealign import config, datasets  # noqa: E402

APP = str(ROOT / "app" / "streamlit_app.py")


def open_page(page: str | None = None) -> AppTest:
    app = AppTest.from_file(APP, default_timeout=120)
    app.run()
    if page:
        app.switch_page(page)
        app.run()
    return app


def markdown_text(app: AppTest) -> str:
    return "\n".join(m.value for m in app.markdown)


@unittest.skipUnless(config.SERIAL_EXECUTABLE.exists(), "engines not built")
class PageRenderTests(unittest.TestCase):
    def assert_clean(self, app: AppTest):
        self.assertFalse(app.exception, [e.value for e in app.exception])
        self.assertFalse(app.error, [e.value for e in app.error])

    def test_home(self):
        app = open_page()
        self.assert_clean(app)
        text = markdown_text(app)
        self.assertIn("Decode DNA.", text)
        self.assertIn("Discover connections.", text)
        self.assertIn("Explore biological similarities through high-performance parallel", text)

    def test_every_page_renders(self):
        for page in ("views/search.py", "views/pairwise.py", "views/datasets.py",
                     "views/performance.py", "views/about.py"):
            with self.subTest(page=page):
                self.assert_clean(open_page(page))

    def test_pairwise_known_answer_through_ui(self):
        app = open_page("views/pairwise.py")
        app.text_area(key="pair_seq1").set_value("ACGTACGT")
        app.text_area(key="pair_seq2").set_value("ACGTCGT")
        app.run()
        app.button(key="run_pair").click()
        app.run()
        self.assert_clean(app)
        result = app.session_state["pair_result"]
        self.assertEqual(result["score"], 12)
        self.assertEqual(result["aligned_sequence2"], "ACGT-CGT")
        self.assertIn("matrix", result)  # small input -> genuine matrix exported
        self.assertIn("87.5%", markdown_text(app))

    def test_reference_search_through_ui(self):
        genuine = [lib for lib in datasets.list_libraries() if lib.kind == datasets.GENUINE]
        if not genuine:
            self.skipTest("no genuine library downloaded")
        record = datasets.library_records(genuine[-1])[0]
        app = open_page("views/search.py")
        app.text_area(key="search_query").set_value(record["sequence"][100:400])
        app.selectbox(key="search_library").set_value(genuine[0].key)
        app.run()  # the button is enabled only after the query has been validated
        app.button(key="run_search").click()
        app.run()
        self.assert_clean(app)
        result = app.session_state["search_result"]
        self.assertEqual(result["results"][0]["reference_id"], record["accession"])
        self.assertEqual(len(app.dataframe), 1)
        # Changing the inputs marks the results as stale instead of silently keeping them.
        app.text_area(key="search_query").set_value("ACGTACGTACGTAAAA")
        app.run()
        self.assertIn("Inputs have changed", markdown_text(app))

    def test_invalid_query_shows_error(self):
        app = open_page("views/search.py")
        app.text_area(key="search_query").set_value("ACGTXYZ")
        app.run()
        self.assertTrue(any("other than A, C, G, T and N" in e.value for e in app.error))
        self.assertTrue(app.button(key="run_search").disabled)


if __name__ == "__main__":
    unittest.main()
