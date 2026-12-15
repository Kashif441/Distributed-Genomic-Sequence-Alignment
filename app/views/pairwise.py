import json

import pandas as pd
import streamlit as st

import plots
import ui
from genomealign import config, datasets, engine
from genomealign.fasta import SequenceError, composition, parse_fasta

ui.page_header(
    "Workspace · Pairwise alignment", "Align two DNA sequences",
    "Find the optimal local alignment between two sequences: the best-scoring region they share, "
    "with every match, mismatch and gap accounted for.")

for slot in ("1", "2"):
    if f"pair_prefill_{slot}" in st.session_state:
        st.session_state[f"pair_seq{slot}"] = st.session_state.pop(f"pair_prefill_{slot}")
if "pair_seq1" not in st.session_state and "pair_seq2" not in st.session_state:
    st.session_state["pair_seq1"] = ">example_1\nACGTACGT"
    st.session_state["pair_seq2"] = ">example_2\nACGTCGT"

rows = [r for lib in datasets.list_libraries()
        if lib.kind == datasets.GENUINE and lib.key != "real:all"
        for r in datasets.library_records(lib)]
lookup = {r["accession"]: r for r in rows}


def _set(slot: str, text: str) -> None:
    st.session_state[f"pair_seq{slot}"] = text


def _use_reference(slot: str) -> None:
    accession = st.session_state.get(f"pair_ref{slot}")
    if accession in lookup:
        record = lookup[accession]
        _set(slot, f">{accession} {record['organism']} {record['gene']}\n{record['sequence']}")


def editor(slot: str, column) -> str:
    with column:
        with st.container(border=True):
            st.markdown(f"#### Sequence {slot}")
            st.text_area("DNA sequence (raw or FASTA)", key=f"pair_seq{slot}", height=150,
                         label_visibility="collapsed")
            c1, c2 = st.columns(2)
            with c1.popover("Upload FASTA", width="stretch"):
                upload = st.file_uploader("FASTA file", type=["fasta", "fa", "fna", "fas", "txt"],
                                          key=f"pair_upload{slot}")
                if upload is not None:
                    try:
                        record = parse_fasta(upload.getvalue().decode("utf-8", errors="replace"),
                                             label=upload.name)[0]
                        st.button("Use first record", key=f"pair_use_upload{slot}", on_click=_set,
                                  args=(slot, f">{record.header}\n{record.sequence}"))
                    except SequenceError as error:
                        st.error(str(error))
            with c2.popover("Built-in reference", width="stretch"):
                if lookup:
                    st.selectbox("Genuine NCBI record", list(lookup), key=f"pair_ref{slot}",
                                 format_func=lambda a: f"{lookup[a]['organism']} · {lookup[a]['gene']} · "
                                                       f"{lookup[a]['length']:,} bp")
                    st.button("Load record", key=f"pair_load{slot}", on_click=_use_reference, args=(slot,))
                else:
                    st.caption("No genuine records available.")
            text = st.session_state.get(f"pair_seq{slot}", "")
            if not text.strip():
                return ""
            try:
                sequence = parse_fasta(text, label=f"Sequence {slot}")[0].sequence
            except SequenceError as error:
                st.error(str(error))
                return ""
            stats = composition(sequence)
            chips = [(f"{len(sequence):,} bases", ""), (f"GC {stats['gc_percent']:.1f}%", "gold")]
            if stats["counts"]["N"]:
                chips.append((f"{stats['counts']['N']} N", "warn"))
            st.markdown(ui.chips(chips), unsafe_allow_html=True)
            return sequence


c1, c2 = st.columns(2, gap="medium")
seq1 = editor("1", c1)
seq2 = editor("2", c2)

with st.container(border=True):
    s1, s2 = st.columns([1, 1.2], gap="large")
    with s1:
        st.markdown("#### Scoring")
        scoring = ui.scoring_controls("pair")
        matrix_possible = bool(seq1 and seq2) and (len(seq1) + 1) * (len(seq2) + 1) <= config.MAX_MATRIX_EXPORT_CELLS \
            and len(seq1) < config.MAX_MATRIX_EXPORT_SIDE and len(seq2) < config.MAX_MATRIX_EXPORT_SIDE
    with s2:
        st.markdown("#### Engine")
        workers = ui.engine_controls("pair")
        matrix_supported = workers.mode in ("serial", "openmp")
        show_matrix = st.toggle(
            "Export the scoring matrix for visualisation", value=True,
            disabled=not (matrix_possible and matrix_supported), key="pair_matrix",
            help="Available for Sequential and OpenMP runs when both sequences are under ~199 bases.")
        show_matrix = bool(show_matrix and matrix_possible and matrix_supported)
        if not matrix_supported:
            st.caption("Matrix export is unavailable for MPI/Hybrid: the matrix is partitioned across ranks.")
        elif seq1 and seq2 and not matrix_possible:
            st.caption("Matrix export is limited to sequences of about 199 bases.")
    cells = (len(seq1) + 1) * (len(seq2) + 1) if seq1 and seq2 else 0
    too_big = cells > config.MAX_PAIRWISE_CELLS
    if too_big:
        st.error(f"This alignment needs {cells:,} matrix cells; the limit is {config.MAX_PAIRWISE_CELLS:,}.")
    run = st.button("Align sequences", type="primary", disabled=not (seq1 and seq2) or too_big,
                    key="run_pair")

signature = ui.signature(seq1, seq2, vars(scoring), vars(workers.normalized()), show_matrix)
if run:
    with st.spinner(f"Aligning with {workers.label()}…"):
        try:
            result = engine.align(seq1, seq2, scoring, workers, export_matrix=bool(show_matrix))
            st.session_state["pair_result"] = result
            st.session_state["pair_signature"] = signature
            st.session_state.pop("pair_error", None)
        except (SequenceError, engine.EngineError) as error:
            st.session_state["pair_error"] = str(error)
            st.session_state.pop("pair_result", None)

if "pair_error" in st.session_state:
    st.error(f"Alignment failed: {st.session_state['pair_error']}")
result = st.session_state.get("pair_result")
if not result:
    st.stop()

ui.section("Alignment result")
if st.session_state.get("pair_signature") != signature:
    ui.note("Inputs have changed since this alignment was computed. The result below belongs to the "
            "previous inputs.")
eng = result["engine"]
ui.tiles([
    ("Alignment score", str(result["score"]), "Smith–Waterman optimum"),
    ("Identity", f"{result['identity_percent']:.1f}%", f"{result['matches']} of {result['alignment_length']} columns"),
    ("Query coverage", f"{result['query_coverage_percent']:.1f}%", "of sequence 1"),
    ("Runtime", ui.fmt_ms(result["computation_time_ms"]), f"end-to-end {ui.fmt_ms(result['wall_time_ms'])}"),
], dark_first=True)
ui.tiles([
    ("Matches", str(result["matches"]), ""), ("Mismatches", str(result["mismatches"]), "includes N pairs"),
    ("Gaps", str(result["gaps"]), "gap columns"), ("Aligned length", str(result["alignment_length"]), "columns"),
    ("Sequence 1 region", f"{result['start1'] + 1}–{result['end1']}" if result["alignment_length"] else "—",
     f"of {result['sequence1_length']:,} bp"),
    ("Sequence 2 region", f"{result['start2'] + 1}–{result['end2']}" if result["alignment_length"] else "—",
     f"of {result['sequence2_length']:,} bp"),
])
st.caption(f"Computed by {engine.Workers(eng['mode'], eng['threads'], eng['processes']).label()} · "
           f"coordinates are 1-based and inclusive · reference coverage "
           f"{result['reference_coverage_percent']:.1f}% of sequence 2")

st.markdown(ui.alignment_html(result["aligned_sequence1"], result["aligned_sequence2"], result["start1"],
                              result["start2"], "Sequence 1", "Sequence 2"), unsafe_allow_html=True)

c1, c2 = st.columns([1, 1.3], gap="large")
with c1:
    comps = {"Sequence 1": composition(result["sequence1"]), "Sequence 2": composition(result["sequence2"])}
    st.plotly_chart(plots.composition(comps), width="stretch", config={"displayModeBar": False})
with c2:
    if "matrix" in result:
        st.plotly_chart(plots.scoring_matrix(result["matrix"], result["sequence1"], result["sequence2"]),
                        width="stretch", config={"displayModeBar": False})
    else:
        ui.note("The scoring matrix was not exported for this run. Enable matrix export (Sequential or "
                "OpenMP, sequences under ~199 bases) to see the genuine matrix values and traceback.")

export = {k: v for k, v in result.items() if k != "matrix"}
summary_csv = pd.DataFrame([{k: export[k] for k in (
    "score", "identity_percent", "query_coverage_percent", "reference_coverage_percent", "alignment_length",
    "matches", "mismatches", "gaps", "start1", "end1", "start2", "end2", "sequence1_length",
    "sequence2_length", "computation_time_ms", "wall_time_ms")} | {"mode": eng["mode"], "threads": eng["threads"],
                                                                  "processes": eng["processes"]}]).to_csv(index=False)
d1, d2, d3, _ = st.columns([1, 1, 1, 1.5])
d1.download_button("Download JSON", json.dumps(result, indent=2), "genomealign_alignment.json",
                   "application/json", width="stretch", key="dl_pair_json")
d2.download_button("Download CSV", summary_csv, "genomealign_alignment.csv", "text/csv", width="stretch",
                   key="dl_pair_csv")
d3.download_button("Download alignment", f">sequence1 aligned {result['start1'] + 1}-{result['end1']}\n"
                   f"{result['aligned_sequence1']}\n>sequence2 aligned {result['start2'] + 1}-{result['end2']}\n"
                   f"{result['aligned_sequence2']}\n", "genomealign_alignment.fasta", "text/plain",
                   width="stretch", key="dl_pair_fasta")
