import json

import pandas as pd
import streamlit as st

import data_cache
import plots
import ui
from genomealign import config, datasets, engine
from genomealign.fasta import SequenceError, composition, parse_fasta

ui.page_header(
    "Workspace · Reference search", "Search the reference library",
    "Submit one DNA sequence. Our Smith–Waterman engine compares it with every record of the "
    "selected library on both strands and ranks the closest matches.")

libraries = data_cache.libraries()
by_key = {lib.key: lib for lib in libraries}

if "search_prefill" in st.session_state:
    st.session_state["search_query"] = st.session_state.pop("search_prefill")


def _set_query(text: str) -> None:
    st.session_state["search_query"] = text


def _insert_fragment() -> None:
    wanted = st.session_state["sample_accession"]
    record = next((r for r in data_cache.all_genuine_records() if r["accession"] == wanted), None)
    if record:
        start = int(st.session_state["sample_start"])
        length = int(st.session_state["sample_length"])
        fragment = record["sequence"][start:start + length]
        st.session_state["search_query"] = f">{record['accession']}:{start + 1}-{start + len(fragment)}\n{fragment}"


left, right = st.columns([1.35, 1], gap="large")

with left:
    with st.container(border=True):
        st.markdown("#### Query sequence")
        paste_tab, upload_tab, sample_tab = st.tabs(["Paste", "Upload FASTA", "Fragment of a reference"])
        with paste_tab:
            st.text_area("DNA sequence (raw or FASTA)", key="search_query", height=190,
                         placeholder=">my_query\nACGTTGCA…  (A, C, G, T, N — up to "
                                     f"{config.MAX_SEARCH_QUERY_LENGTH:,} bases)")
        with upload_tab:
            upload = st.file_uploader("FASTA file", type=["fasta", "fa", "fna", "fas", "txt"],
                                      key="search_upload")
            if upload is not None:
                try:
                    records = parse_fasta(upload.getvalue().decode("utf-8", errors="replace"),
                                          label=upload.name)
                    choice = st.selectbox("Record", range(len(records)),
                                          format_func=lambda i: f"{records[i].identifier} · "
                                                                f"{len(records[i].sequence):,} bp")
                    chosen = records[choice]
                    st.button("Use this record as the query", on_click=_set_query,
                              args=(f">{chosen.header}\n{chosen.sequence}",), key="use_upload")
                except SequenceError as error:
                    st.error(str(error))
        with sample_tab:
            st.caption("Copy an exact fragment of a genuine record — a controlled test: its source "
                       "should rank first with 100% identity.")
            rows = data_cache.all_genuine_records()
            if rows:
                lookup = {r["accession"]: r for r in rows}
                accession = st.selectbox(
                    "Reference record", list(lookup), key="sample_accession",
                    format_func=lambda a: f"{lookup[a]['organism']} · {lookup[a]['gene']} · {a}")
                record_length = lookup[accession]["length"]
                c1, c2 = st.columns(2)
                length = c2.number_input("Fragment length", 20,
                                         min(record_length, config.MAX_SEARCH_QUERY_LENGTH),
                                         min(300, record_length), step=10, key=f"sample_length_{accession}")
                start = c1.number_input("Start position (0-based)", 0, max(0, record_length - int(length)),
                                        0, step=10, key=f"sample_start_{accession}_{int(length)}")
                st.session_state["sample_length"] = int(length)
                st.session_state["sample_start"] = int(start)
                st.button("Insert fragment as query", on_click=_insert_fragment, key="insert_fragment")
            else:
                st.info("No genuine records yet — run scripts/download_dataset.py.")

    query_text = st.session_state.get("search_query", "") or ""
    query, query_error = "", ""
    if query_text.strip():
        try:
            parsed = parse_fasta(query_text, label="Query")
            query = parsed[0].sequence
            if len(parsed) > 1:
                query_error = "Only the first FASTA record is used as the query."
        except SequenceError as error:
            query_error = str(error)
    if query:
        stats = composition(query)
        chips = [(f"{len(query):,} bases", ""), (f"GC {stats['gc_percent']:.1f}%", "gold")]
        if stats["counts"]["N"]:
            chips.append((f"{stats['counts']['N']} N (never scored as matches)", "warn"))
        st.markdown(ui.chips(chips), unsafe_allow_html=True)
    if query_error:
        (st.warning if query else st.error)(query_error)

with right:
    with st.container(border=True):
        st.markdown("#### Search settings")
        if not libraries:
            st.error("No reference library is available.")
            st.stop()
        library_key = st.selectbox(
            "Reference library", list(by_key), key="search_library",
            format_func=lambda k: f"{by_key[k].label} — {by_key[k].record_count} records")
        library = by_key[library_key]
        st.caption(f"{library.record_count} records · {library.total_bases:,} bp · {library.description}")
        c1, c2 = st.columns(2)
        both = c1.toggle("Search both strands", True, key="search_both",
                         help="Also align the reverse complement of the query.")
        top = c2.number_input("Results to report", 1, config.MAX_TOP_HITS, 10, key="search_top")
        with st.expander("Scoring parameters"):
            scoring = ui.scoring_controls("search")
        workers = ui.engine_controls("search")
        run = st.button("Run reference search", type="primary", width="stretch",
                        disabled=not query, key="run_search")

current_signature = ui.signature(query, library_key, both, int(top), vars(scoring), vars(workers.normalized()))
autorun = st.session_state.pop("search_autorun", False)   # one-click demo from the home page
if (run or autorun) and query:
    with st.spinner(f"Searching {library.record_count} references with {workers.label()}…"):
        try:
            result = engine.search(query, library, scoring, workers, top=int(top), both_strands=both)
            st.session_state["search_result"] = result
            st.session_state["search_signature"] = current_signature
            st.session_state.pop("search_error", None)
        except (SequenceError, engine.EngineError) as error:
            st.session_state["search_error"] = str(error)
            st.session_state.pop("search_result", None)

if "search_error" in st.session_state:
    st.error(f"Search failed: {st.session_state['search_error']}")

result = st.session_state.get("search_result")
if not result:
    ui.note("The search is limited to the selected local library. A high-scoring match means the "
            "query resembles that reference; it is <b>not</b> a definitive species identification, and "
            "percentage identity is not a confidence score.", kind="green")
    st.stop()

# ------------------------------------------------------------------ results
ui.section("Ranked matches")
if st.session_state.get("search_signature") != current_signature:
    ui.note("Inputs have changed since this search was run. The results below belong to the previous "
            "inputs — run the search again to update them.")
hits = result["results"]
ui.tiles([
    ("Best score", str(hits[0]["score"]) if hits else "0", hits[0]["reference_id"] if hits else "no match"),
    ("References searched", f"{result['references_searched']:,}", result["library_label"]),
    ("Comparisons", f"{result['comparisons']:,}", f"{result['strands']} strand(s)"),
    ("Cells computed", f"{result['cells_computed'] / 1e6:,.1f} M", "DP matrix cells"),
    ("Engine time", ui.fmt_ms(result["computation_time_ms"]), f"end-to-end {ui.fmt_ms(result['wall_time_ms'])}"),
    ("Engine", engine.Workers(result["engine"]["mode"], result["engine"]["threads"],
                              result["engine"]["processes"]).label(), ""),
], dark_first=True)
ui.note("Matches are limited to the references in this library. Identity measures similarity within the "
        "aligned region only; it is not identification confidence, and the true source of a sequence may "
        "be absent from the library.")
if result.get("library_kind") == datasets.SYNTHETIC:
    st.markdown(ui.chips([("Synthetic library — not biological data", "warn")]), unsafe_allow_html=True)

if not hits:
    st.warning("No positive-scoring local alignment was found in this library.")
    st.stop()

table = pd.DataFrame([{
    "Rank": h["rank"], "Organism": h.get("organism") or "—", "Gene": h.get("gene") or "—",
    "Accession": h["reference_id"], "Score": h["score"], "Identity %": h["identity_percent"],
    "Query coverage %": h["query_coverage_percent"], "Aligned length": h["alignment_length"],
    "Matches": h["matches"], "Mismatches": h["mismatches"], "Gaps": h["gaps"],
    "Strand": "forward" if h["orientation"] == "forward" else "reverse compl.",
    "Query range": f"{h['query_start'] + 1}–{h['query_end']}",
    "Reference range": f"{h['reference_start'] + 1}–{h['reference_end']}",
    "Tied": "yes" if h["tied"] else "", "Source": h.get("source_url") or None,
} for h in hits])
ui.data_table(table.to_dict("records"), numeric=("Rank", "Score", "Aligned length", "Matches", "Mismatches", "Gaps"),
              formats={"Identity %": "{:.1f}%", "Query coverage %": "{:.1f}%"},
              bars={"Identity %": 100, "Query coverage %": 100}, links={"Source": "NCBI ↗"},
              max_height=460)
if any(h["tied"] for h in hits):
    st.caption("Tied scores are ordered deterministically by library position.")

chart_col, detail_col = st.columns([1, 1.25], gap="large")
with chart_col:
    st.plotly_chart(plots.search_scores(hits), width="stretch", config={"displayModeBar": False})
    if result.get("rank_load"):
        st.plotly_chart(plots.rank_load(result["rank_load"]), width="stretch",
                        config={"displayModeBar": False})


@st.fragment
def inspector(hits: list[dict]) -> None:
    """Switching between matches reruns only this panel, not the whole results page."""
    st.markdown("#### Alignment inspector")
    index = st.selectbox("Match", range(len(hits)), key="search_detail",
                         format_func=lambda i: f"#{hits[i]['rank']} · {hits[i].get('organism') or hits[i]['reference_id']}"
                                               f" · {hits[i]['reference_id']}")
    hit = hits[index]
    st.markdown(ui.chips([
        (f"score {hit['score']}", ""), (f"identity {hit['identity_percent']:.1f}%", ""),
        (f"coverage {hit['query_coverage_percent']:.1f}%", "gold"),
        (f"{hit['matches']} matches · {hit['mismatches']} mismatches · {hit['gaps']} gaps", "gold"),
        ("reverse-complement strand" if hit["orientation"] != "forward" else "forward strand", ""),
    ]), unsafe_allow_html=True)
    label1 = "Query (rc)" if hit["orientation"] != "forward" else "Query"
    st.markdown(ui.alignment_html(hit["aligned_sequence1"], hit["aligned_sequence2"], hit["start1"],
                                  hit["start2"], label1, hit["reference_id"], width=40),
                unsafe_allow_html=True)
    if hit["orientation"] != "forward":
        st.caption("Query positions are numbered on the reverse complement of the query.")
    if hit.get("source_url"):
        st.markdown(f"[Open {hit['reference_id']} at NCBI ↗]({hit['source_url']})")


with detail_col:
    inspector(hits)

c1, c2, _ = st.columns([1, 1, 2])
c1.download_button("Download JSON", json.dumps(result, indent=2), "genomealign_search.json",
                   "application/json", width="stretch", key="dl_search_json")
c2.download_button("Download CSV", table.to_csv(index=False), "genomealign_search.csv", "text/csv",
                   width="stretch", key="dl_search_csv")
