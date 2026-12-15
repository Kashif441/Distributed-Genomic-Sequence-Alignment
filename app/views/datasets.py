import pandas as pd
import streamlit as st

import data_cache
import plots
import ui
from genomealign import config, datasets, synthetic
from genomealign.fasta import SequenceError, composition
from genomealign.ncbi import NCBIError

ui.page_header(
    "Library · Reference data", "Dataset library",
    "Genuine nucleotide records from NCBI GenBank and RefSeq, kept locally for offline searching. "
    "Every figure on this page is counted from the files on disk.")

libraries = data_cache.libraries()
genuine = data_cache.genuine_categories()
all_rows = data_cache.all_genuine_records()

lengths = [r["length"] for r in all_rows]
ui.tiles([
    ("Genuine records", f"{len(all_rows):,}", "NCBI GenBank / RefSeq"),
    ("Categories", f"{len(genuine)}", ""),
    ("Total bases", f"{sum(lengths):,}", "searchable"),
    ("Mean length", f"{(sum(lengths) / len(lengths)) if lengths else 0:,.0f} bp",
     f"range {min(lengths) if lengths else 0:,}–{max(lengths) if lengths else 0:,}"),
    ("Organisms", f"{len({r['organism'] for r in all_rows}):,}", "distinct names"),
], dark_first=True)

browse, import_tab, upload_tab, synthetic_tab = st.tabs(
    ["Browse records", "Import from NCBI", "Upload FASTA library", "Generate synthetic data"])

MAX_ROWS = 250


@st.fragment
def browse_records() -> None:
    """Filtering and inspecting records reruns only this tab, not the whole page."""
    if not all_rows:
        ui.note("No genuine records are stored yet. Populate the library with "
                "<code>python scripts/download_dataset.py</code> (requires internet access).")
    else:
        labels = {lib.categories[0]: lib.label for lib in genuine}
        chosen = st.pills("Category", list(labels), selection_mode="multi", default=list(labels),
                          format_func=lambda k: labels[k], key="ds_categories")
        needle = st.text_input("Find", key="ds_find", placeholder="Organism, gene or accession",
                               label_visibility="collapsed").strip().lower()
        rows = [r for r in all_rows if r["category"] in (chosen or [])
                and (not needle or needle in r["organism"].lower() or needle in (r["gene"] or "").lower()
                     or needle in r["accession"].lower())]
        shown = rows[:MAX_ROWS]
        st.caption(f"{len(rows):,} of {len(all_rows):,} records match"
                   + (f" · first {MAX_ROWS} listed — refine the search to narrow it down" if len(rows) > MAX_ROWS else ""))
        if shown:
            ui.data_table([{
                "Organism": r["organism"], "Gene / product": r["gene"], "Accession": r["accession"],
                "Category": r["category_label"], "Length (bp)": r["length"], "GC %": r["gc_percent"],
                "Retrieved": r["retrieved"], "Source": r["source_url"] or None,
            } for r in shown], numeric=("Length (bp)", "GC %"), formats={"Length (bp)": "{:,}", "GC %": "{:.1f}"},
                links={"Source": "NCBI ↗"}, max_height=400)

            st.markdown("#### Record inspector")
            lookup = {r["accession"]: r for r in shown}
            accession = st.selectbox("Record", list(lookup), key="ds_record",
                                     format_func=lambda a: f"{lookup[a]['organism']} · {lookup[a]['gene']} · {a}")
            record = lookup[accession]
            left, right = st.columns([1.3, 1], gap="large")
            with left:
                st.markdown(f"**{record['organism']}** — {record['definition']}")
                st.markdown(ui.chips([(record["accession"], ""), (record["category_label"], "gold"),
                                      (f"{record['length']:,} bp", ""), (f"GC {record['gc_percent']:.1f}%", "gold")]),
                            unsafe_allow_html=True)
                preview = record["sequence"][:600]
                spaced = " ".join(preview[i:i + 10] for i in range(0, len(preview), 10))
                st.markdown(f'<div class="ga-seq">{spaced}{" …" if record["length"] > 600 else ""}</div>',
                            unsafe_allow_html=True)
                st.caption(f"First {min(600, record['length'])} of {record['length']:,} bases · retrieved "
                           f"{record['retrieved']} · [source record ↗]({record['source_url']})")
            with right:
                st.plotly_chart(plots.composition({accession: composition(record["sequence"])}),
                                width="stretch", config={"displayModeBar": False})

                def _to_search(seq=record["sequence"], acc=accession):
                    st.session_state["search_prefill"] = f">{acc}\n{seq[:config.MAX_SEARCH_QUERY_LENGTH]}"

                def _to_pair(slot, seq=record["sequence"], acc=accession, org=record["organism"]):
                    st.session_state[f"pair_prefill_{slot}"] = f">{acc} {org}\n{seq}"

                if st.button("Use as search query", key="ds_to_search", width="stretch", on_click=_to_search):
                    st.switch_page("views/search.py")
                b1, b2 = st.columns(2)
                if b1.button("Pairwise · seq 1", key="ds_to_p1", width="stretch", on_click=_to_pair, args=("1",)):
                    st.switch_page("views/pairwise.py")
                if b2.button("Pairwise · seq 2", key="ds_to_p2", width="stretch", on_click=_to_pair, args=("2",)):
                    st.switch_page("views/pairwise.py")
                if record["length"] > config.MAX_SEARCH_QUERY_LENGTH:
                    st.caption(f"Search queries are truncated to the first {config.MAX_SEARCH_QUERY_LENGTH:,} bases.")

    custom = [lib for lib in libraries if lib.kind != datasets.GENUINE]
    if custom:
        st.markdown("#### Other libraries")
        ui.data_table([{
            "Library": lib.label, "Type": "user upload (unverified)" if lib.kind == datasets.CUSTOM else "synthetic",
            "Records": lib.record_count, "Total bp": lib.total_bases, "Description": lib.description,
        } for lib in custom], numeric=("Records", "Total bp"), formats={"Total bp": "{:,}"}, wrap=("Description",))


with browse:
    browse_records()


def _finish(tab: str, messages: list[tuple[str, str]]) -> None:
    """Reruns the page so counts and tables above the form include the new data."""
    data_cache.invalidate()
    st.session_state["datasets_flash"] = (tab, messages)
    st.rerun()


def _show_flash(tab: str) -> None:
    if st.session_state.get("datasets_flash", ("",))[0] == tab:
        for kind, text in st.session_state.pop("datasets_flash")[1]:
            getattr(st, kind)(text)


# ------------------------------------------------------------------ import
with import_tab:
    st.markdown("Download additional genuine records from NCBI Nucleotide by accession number. "
                "Records are stored with full provenance and become searchable immediately.")
    with st.form("ncbi_import"):
        accessions = st.text_input("Accession numbers", placeholder="e.g. NM_000518.5, NR_024570.1",
                                   help=f"Up to {config.MAX_IMPORT_ACCESSIONS} accessions, separated by "
                                        "spaces or commas. Records longer than "
                                        f"{config.MAX_REFERENCE_LENGTH:,} bp are not imported.")
        submitted = st.form_submit_button("Import from NCBI", type="primary")
    _show_flash("import")
    if submitted:
        with st.spinner("Contacting NCBI E-utilities…"):
            try:
                report = datasets.import_accessions(accessions)
                if report["added"]:
                    _finish("import", [("success", f"Imported: {', '.join(report['added'])}")]
                            + [("warning", line) for line in report["skipped"]])
                for line in report["skipped"]:
                    st.warning(line)
                if not report["added"] and not report["skipped"]:
                    st.info("Nothing was imported.")
            except (SequenceError, NCBIError) as error:
                st.error(str(error))
            except Exception as error:  # network failures surface as readable messages
                st.error(f"Import failed: {error}")

# ------------------------------------------------------------------ upload
with upload_tab:
    st.markdown("Add your own multi-record FASTA file as a separate, clearly labelled library. Uploaded "
                "records are **not** verified against NCBI and are never mixed with genuine records.")
    with st.form("custom_upload"):
        name = st.text_input("Library name", placeholder="e.g. lab-isolates")
        upload = st.file_uploader("FASTA file", type=["fasta", "fa", "fna", "fas", "txt"])
        submitted = st.form_submit_button("Save library", type="primary")
    _show_flash("upload")
    if submitted:
        if upload is None:
            st.error("Choose a FASTA file to upload.")
        else:
            try:
                library, warnings = datasets.save_custom_library(
                    name or upload.name.rsplit(".", 1)[0], upload.getvalue().decode("utf-8", errors="replace"))
                _finish("upload", [("success", f"Saved '{library.label}' with {library.record_count} records "
                                    f"({library.total_bases:,} bp). It is now selectable in Reference Search.")]
                        + [("warning", warning) for warning in warnings[:10]])
            except SequenceError as error:
                st.error(str(error))

# --------------------------------------------------------------- synthetic
with synthetic_tab:
    st.markdown("Generate a reproducible synthetic dataset for controlled testing and benchmarking. "
                "References are mutated copies of one random ancestor; the query is drawn from one of them. "
                "**Synthetic data is not biological** and is labelled as such everywhere.")
    with st.form("synthetic_form"):
        c1, c2, c3 = st.columns(3)
        name = c1.text_input("Dataset name", "custom-set")
        length = c2.select_slider("Sequence length", [100, 250, 500, 1000, 2000, 3000, 5000], 1000)
        references = c3.number_input("References", 1, 2000, 32)
        c4, c5, c6, c7 = st.columns(4)
        seed = c4.number_input("Random seed", 0, 2**31 - 1, 42)
        substitution = c5.number_input("Substitution rate", 0.0, 0.5, 0.05, 0.01)
        insertion = c6.number_input("Insertion rate", 0.0, 0.5, 0.01, 0.005)
        deletion = c7.number_input("Deletion rate", 0.0, 0.5, 0.01, 0.005)
        query_length = st.slider("Query length", 10, 5000, 500)
        submitted = st.form_submit_button("Generate dataset", type="primary")
    _show_flash("synthetic")
    if submitted:
        spec = synthetic.SyntheticSpec(name.strip().lower(), int(length), int(references),
                                       min(int(query_length), int(length)), int(seed), float(substitution),
                                       float(insertion), float(deletion))
        try:
            folder = synthetic.write(synthetic.generate(spec))
            manifest = synthetic.load_manifest(spec.name)
            _finish("synthetic", [
                ("success", f"Created synthetic:{spec.name} — {manifest['reference_count']} references "
                 f"({manifest['reference_length_min']}–{manifest['reference_length_max']} bp), query "
                 f"{manifest['query_length']} bp drawn from {manifest['query_source']}."),
                ("caption", f"Saved to {folder.relative_to(config.REPO_ROOT)}")])
        except (ValueError, FileExistsError) as error:
            st.error(str(error))
