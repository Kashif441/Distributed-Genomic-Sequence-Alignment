"""Python-layer tests: FASTA parsing, datasets, synthetic data, engines, benchmarks."""

import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import pandas as pd  # noqa: E402

from genomealign import benchmark, config, datasets, engine, synthetic  # noqa: E402
from genomealign.engine import Scoring, Workers  # noqa: E402
from genomealign.fasta import SequenceError, composition, normalize_dna, parse_fasta  # noqa: E402
from genomealign.ncbi import parse_gbseq_xml  # noqa: E402

FIXTURES = json.loads((ROOT / "data" / "test_cases" / "known_answers.json").read_text())


class FastaTests(unittest.TestCase):
    def test_multi_record_and_normalisation(self):
        records = parse_fasta(">a first\nacgt\nACGT\n\n>b\nttnn\n")
        self.assertEqual([r.identifier for r in records], ["a", "b"])
        self.assertEqual(records[0].sequence, "ACGTACGT")
        self.assertEqual(records[0].description, "first")

    def test_plain_sequence_and_iupac_conversion(self):
        records = parse_fasta("ACGRYT")
        self.assertEqual(records[0].sequence, "ACGNNT")
        self.assertEqual(records[0].converted_ambiguous, 2)
        self.assertTrue(records[0].warnings)

    def test_rejections(self):
        with self.assertRaisesRegex(SequenceError, "other than"):
            normalize_dna("ACGU")
        with self.assertRaisesRegex(SequenceError, "twice"):
            parse_fasta(">x\nA\n>x\nC\n")
        with self.assertRaisesRegex(SequenceError, "empty"):
            normalize_dna("   ")
        with self.assertRaisesRegex(SequenceError, "limit"):
            normalize_dna("A" * 11, max_length=10)
        with self.assertRaisesRegex(SequenceError, "before the first"):
            parse_fasta("ACGT\n>x\nA", allow_plain=False)
        with self.assertRaisesRegex(SequenceError, "larger than"):
            parse_fasta("A" * (config.MAX_UPLOAD_BYTES + 1))

    def test_composition(self):
        stats = composition("GGCCATNN")
        self.assertEqual(stats["counts"]["N"], 2)
        self.assertAlmostEqual(stats["gc_percent"], 4 / 6 * 100)

    def test_genbank_xml_parser(self):
        xml = b"""<?xml version="1.0"?><GBSet><GBSeq>
          <GBSeq_length>8</GBSeq_length><GBSeq_moltype>DNA</GBSeq_moltype>
          <GBSeq_definition>Parser fixture</GBSeq_definition>
          <GBSeq_accession-version>EXAMPLE_0001.1</GBSeq_accession-version>
          <GBSeq_organism>Fixture organism</GBSeq_organism><GBSeq_taxonomy>Test</GBSeq_taxonomy>
          <GBSeq_feature-table><GBFeature><GBFeature_key>gene</GBFeature_key><GBFeature_quals>
          <GBQualifier><GBQualifier_name>gene</GBQualifier_name><GBQualifier_value>abc</GBQualifier_value>
          </GBQualifier></GBFeature_quals></GBFeature></GBSeq_feature-table>
          <GBSeq_sequence>acgtacgt</GBSeq_sequence></GBSeq></GBSet>"""
        record = parse_gbseq_xml(xml)[0]
        self.assertEqual((record.accession, record.organism, record.gene, record.length),
                         ("EXAMPLE_0001.1", "Fixture organism", "abc", 8))
        self.assertEqual(record.source_url, "https://www.ncbi.nlm.nih.gov/nuccore/EXAMPLE_0001.1")


class DatasetTests(unittest.TestCase):
    def setUp(self):
        self.folder = Path(tempfile.mkdtemp())
        (self.folder / "real").mkdir()
        sources = {"categories": {"demo": {"label": "Demo", "term_template": "{name}", "targets": []}}}
        (self.folder / "sources.json").write_text(json.dumps(sources))
        (self.folder / "real" / "demo.fasta").write_text(">R1.1 Org one | g\nACGTACGT\n>R2.1 Org two\nGGGG\n")
        meta = {"records": [{"accession": "R1.1", "accession_base": "R1", "organism": "Org one",
                             "gene": "g", "category": "demo", "genuine": True, "source_url": "u"}]}
        (self.folder / "metadata.json").write_text(json.dumps(meta))
        self.patches = [mock.patch.object(config, name, value) for name, value in {
            "DATA_DIR": self.folder, "REAL_DIR": self.folder / "real", "CUSTOM_DIR": self.folder / "custom",
            "SYNTHETIC_DIR": self.folder / "synthetic", "METADATA_PATH": self.folder / "metadata.json",
            "SOURCES_PATH": self.folder / "sources.json"}.items()]
        for patch in self.patches:
            patch.start()

    def tearDown(self):
        for patch in self.patches:
            patch.stop()
        shutil.rmtree(self.folder)

    def test_statistics_come_from_files(self):
        library = datasets.get_library("real:demo")
        self.assertEqual((library.record_count, library.total_bases), (2, 12))
        rows = datasets.library_records(library)
        self.assertEqual(rows[0]["organism"], "Org one")
        self.assertEqual(rows[1]["organism"], "")  # no metadata -> nothing invented

    def test_custom_library_upload(self):
        library, warnings = datasets.save_custom_library("My Lab", ">c1\nACGTR\n>c2\nTTTT\n")
        self.assertEqual(library.key, "custom:my-lab")
        self.assertEqual(library.record_count, 2)
        self.assertEqual(len(warnings), 1)
        meta = datasets.metadata_index()
        self.assertFalse(meta["c1"]["genuine"])
        with self.assertRaisesRegex(SequenceError, "already exists"):
            datasets.save_custom_library("my lab", ">c3\nA\n")
        with self.assertRaisesRegex(SequenceError, "genuine NCBI"):
            datasets.save_custom_library("clash", ">R1.1\nACGT\n")

    def test_duplicate_detection(self):
        from genomealign.fasta import FastaRecord
        pairs = [(FastaRecord("R1.2", "", "AAAA"), {"accession": "R1.2", "accession_base": "R1"}),
                 (FastaRecord("R9.1", "", "CCCC"), {"accession": "R9.1", "accession_base": "R9",
                                                     "category": "demo"})]
        self.assertEqual(datasets.add_genuine_records(pairs, "demo"), 1)
        self.assertEqual(datasets.get_library("real:demo").record_count, 3)

    def test_accession_parsing(self):
        self.assertEqual(datasets.parse_accession_list("nm_000518.5, NR_024570.1 NM_000518.5"),
                         ["NM_000518.5", "NR_024570.1"])
        with self.assertRaises(SequenceError):
            datasets.parse_accession_list("not-an-accession")
        with self.assertRaises(SequenceError):
            datasets.parse_accession_list(" ".join(f"AB{i:06d}" for i in range(30)))

    def test_import_with_offline_client(self):
        class FakeClient:
            def fetch(self, accessions):
                return parse_gbseq_xml(
                    b"<GBSet><GBSeq><GBSeq_length>4</GBSeq_length><GBSeq_accession-version>TEST_000002.1"
                    b"</GBSeq_accession-version><GBSeq_organism>Fixture</GBSeq_organism>"
                    b"<GBSeq_sequence>acgt</GBSeq_sequence></GBSeq></GBSet>")
        report = datasets.import_accessions("TEST_000002.1", client=FakeClient())
        self.assertEqual(report["added"], ["TEST_000002.1"])
        self.assertEqual(datasets.get_library("real:imported").record_count, 1)
        again = datasets.import_accessions("TEST_000002.1", client=FakeClient())
        self.assertEqual(again["added"], [])


class SyntheticTests(unittest.TestCase):
    def test_reproducible(self):
        spec = synthetic.SyntheticSpec("repro", length=300, references=5, query_length=100, seed=9)
        a, b = synthetic.generate(spec), synthetic.generate(spec)
        self.assertEqual([r.sequence for r in a["references"]], [r.sequence for r in b["references"]])
        self.assertEqual(a["query"].sequence, b["query"].sequence)
        other = synthetic.generate(synthetic.SyntheticSpec("repro", length=300, references=5,
                                                           query_length=100, seed=10))
        self.assertNotEqual(a["references"][0].sequence, other["references"][0].sequence)

    def test_written_dataset_is_marked_synthetic(self):
        with tempfile.TemporaryDirectory() as folder:
            spec = synthetic.SyntheticSpec("marked", length=200, references=3, query_length=50)
            synthetic.write(synthetic.generate(spec), root=Path(folder))
            manifest = synthetic.load_manifest("marked", root=Path(folder))
            self.assertTrue(manifest["synthetic"])
            self.assertEqual(manifest["reference_count"], 3)
            with self.assertRaises(FileExistsError):
                synthetic.write(synthetic.generate(spec), root=Path(folder))

    def test_validation(self):
        for bad in (dict(name="Bad Name"), dict(name="x", length=5), dict(name="x", substitution_rate=0.9),
                    dict(name="x", query_length=5000, length=1000)):
            with self.assertRaises(ValueError):
                synthetic.generate(synthetic.SyntheticSpec(**bad))


class BenchmarkMathTests(unittest.TestCase):
    def test_formulas(self):
        self.assertAlmostEqual(benchmark.speedup(100.0, 25.0), 4.0)
        self.assertAlmostEqual(benchmark.efficiency(4.0, 8), 50.0)

    def test_summary(self):
        raw = pd.DataFrame([
            {"workload": "w", "mode": "serial", "configuration": "Sequential", "processes": 1, "threads": 1,
             "workers": 1, "engine_ms": v, "wall_ms": v + 5, "score": 10, "top_hit": "a"} for v in (90, 100, 110)
        ] + [
            {"workload": "w", "mode": "openmp", "configuration": "OpenMP · 4 threads", "processes": 1,
             "threads": 4, "workers": 4, "engine_ms": v, "wall_ms": v + 5, "score": 10, "top_hit": "a"}
            for v in (20, 25, 40)])
        summary = benchmark.summarize(raw).set_index("mode")
        self.assertEqual(summary.loc["serial", "median_ms"], 100)
        self.assertAlmostEqual(summary.loc["openmp", "speedup"], 4.0)
        self.assertAlmostEqual(summary.loc["openmp", "efficiency_percent"], 100.0)
        self.assertTrue(summary.loc["openmp", "same_result_as_serial"])


@unittest.skipUnless(config.SERIAL_EXECUTABLE.exists(), "build/genome_align not built")
class EngineIntegrationTests(unittest.TestCase):
    def modes(self):
        return [Workers(m, threads=2, processes=2).normalized() for m in engine.available_modes()]

    def test_known_answers_on_every_engine(self):
        for workers in self.modes():
            for case in FIXTURES["alignment_cases"]:
                result = engine.align(case["seq1"], case["seq2"], Scoring(**case["scoring"]), workers)
                for key in ("score", "aligned_sequence1", "aligned_sequence2", "identity_percent",
                            "matches", "mismatches", "gaps"):
                    self.assertEqual(result[key], case[key], (workers.mode, case["name"], key))

    def test_invalid_inputs_are_rejected(self):
        for case in FIXTURES["invalid_inputs"]:
            scoring = Scoring(gap=int(case.get("gap", -2)))
            with self.assertRaises((SequenceError, engine.EngineError), msg=case["name"]):
                engine.align(case["seq1"], case["seq2"], scoring, Workers())
        command = engine.build_command("align", Workers(), ["--seq1", "ACGX", "--seq2", "ACGT"])
        with self.assertRaisesRegex(engine.EngineError, "only A, C, G, T, and N"):
            engine.run_command(command)

    def test_matrix_export_is_genuine(self):
        result = engine.align("ACGTACGT", "ACGTCGT", Scoring(), Workers(), export_matrix=True)
        values, path = result["matrix"]["values"], result["matrix"]["traceback_path"]
        self.assertEqual(values[path[-1][0]][path[-1][1]], result["score"])
        with self.assertRaises(SequenceError):
            engine.align("A" * 300, "ACGT", Scoring(), Workers(), export_matrix=True)
        with self.assertRaises(SequenceError):
            engine.align("ACGT", "ACGT", Scoring(), Workers("mpi", processes=2), export_matrix=True)

    def test_limits(self):
        with self.assertRaisesRegex(SequenceError, "limit"):
            engine.align("A" * 7000, "A" * 7000, Scoring(), Workers())
        with self.assertRaisesRegex(SequenceError, "exceeds"):
            Workers("hybrid", threads=config.available_cpus(), processes=2).validate()
        with self.assertRaises(SequenceError):
            Scoring(match=0).validate()

    def test_genuine_fragment_search_on_every_engine(self):
        libraries = [lib for lib in datasets.list_libraries()
                     if lib.kind == datasets.GENUINE and lib.key != "real:all"]
        if not libraries:
            self.skipTest("no genuine library downloaded")
        library = datasets.get_library("real:all") if len(libraries) > 1 else libraries[0]
        source = datasets.library_records(libraries[0])[0]
        start = len(source["sequence"]) // 4
        query = source["sequence"][start:start + 250]
        reverse = query.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
        for workers in self.modes():
            for text, strand in ((query, "forward"), (reverse, "reverse_complement")):
                result = engine.search(text, library, Scoring(), workers, top=5)
                top = result["results"][0]
                self.assertEqual(top["reference_id"], source["accession"], workers.mode)
                self.assertEqual(top["identity_percent"], 100.0)
                self.assertEqual(top["query_coverage_percent"], 100.0)
                self.assertEqual(top["orientation"], strand)
                self.assertEqual(top["reference_start"], start)
                self.assertTrue(top["genuine"] and top["source_url"].startswith("https://www.ncbi"))

    def test_timeout_kills_the_engine(self):
        a, b = benchmark.pairwise_sequences(5000)
        with tempfile.TemporaryDirectory() as folder:
            Path(folder, "a").write_text(a)
            Path(folder, "b").write_text(b)
            command = engine.build_command("align", Workers(), ["--seq1-file", f"{folder}/a",
                                                                "--seq2-file", f"{folder}/b"])
            with self.assertRaisesRegex(engine.EngineError, "time limit"):
                engine.run_command(command, timeout=0.02)
        leftover = subprocess.run(["pgrep", "-f", f"{folder}/a"], capture_output=True, text=True)
        self.assertEqual(leftover.stdout.strip(), "")

    def test_missing_executable(self):
        with mock.patch.object(config, "SERIAL_EXECUTABLE", ROOT / "build" / "does_not_exist"):
            self.assertFalse(engine.engine_status()["serial"]["available"])
            with self.assertRaisesRegex(engine.EngineError, "not found"):
                engine.align("ACGT", "ACGT", Scoring(), Workers())


if __name__ == "__main__":
    unittest.main()
