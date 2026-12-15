import streamlit as st

import data_cache
import ui
from assets import ICONS, helix_svg
from genomealign import engine

genuine = data_cache.genuine_categories()
genuine_records = sum(lib.record_count for lib in genuine)
status = data_cache.engine_status()
available = [m for m in engine.MODES if status[m]["available"]]


def _start_demo() -> None:
    """One-click demonstration on genuine data: a fragment of an E. coli 16S rRNA record."""
    records = data_cache.all_genuine_records()
    record = next((r for r in records if r["accession"] == "NR_114042.1"), None) or next(
        (r for r in records if r["category"] == "bacterial_16s"), None)
    if record is None:
        return
    start, length = 200, 300
    fragment = record["sequence"][start:start + length]
    st.session_state["search_prefill"] = f">{record['accession']}:{start + 1}-{start + len(fragment)}\n{fragment}"
    st.session_state["search_library"] = "real:all"
    if "openmp" in available:
        st.session_state["search_mode"] = "openmp"
    st.session_state["search_autorun"] = True

# ---------------------------------------------------------------- hero
left, right = st.columns([1.12, 1], gap="large", vertical_alignment="center")
with left:
    st.markdown(
        '<div class="ga-hero"><div class="ga-eyebrow">DNA similarity studio</div>'
        '<h1>Decode DNA.<br><em>Discover connections.</em></h1>'
        '<p class="lead">Explore biological similarities through high-performance parallel '
        'and distributed computing.</p></div>', unsafe_allow_html=True)
    c1, c2, _ = st.columns([1, 1, 0.35])
    with c1.container(key="cta_primary"):
        st.page_link("views/search.py", label="Start Exploring")
    with c2.container(key="cta_secondary"):
        st.page_link("views/datasets.py", label="Explore Datasets")
    st.markdown(
        f'<p class="meta" style="margin-top:1.3rem">{genuine_records:,} genuine NCBI reference sequences · '
        f'{len(available)} of 4 compute engines online</p>',
        unsafe_allow_html=True)
with right:
    st.markdown(f'<div class="ga-hero-art">{helix_svg()}</div>', unsafe_allow_html=True)

# --------------------------------------------------------------- figures
ui.tiles([
    ("Reference records", f"{genuine_records:,}", "downloaded from NCBI GenBank / RefSeq"),
    ("Categories", f"{len(genuine)}", "16S · COI · rbcL · human mRNA"),
    ("Library size", f"{sum(lib.total_bases for lib in genuine):,} bp", "searched base by base"),
    ("Engines online", f"{len(available)} / 4", ", ".join(engine.MODE_LABELS[m].split(' ')[0] for m in available)),
], dark_first=True)

# ------------------------------------------------------------------- demo
with st.container(key="demo"):
    d1, d2 = st.columns([2.2, 1], vertical_alignment="center")
    d1.markdown('<div class="ga-demo"><b>See it work in one click</b><span>A 300-base fragment of a genuine '
                '<i>Escherichia coli</i> 16S rRNA record is searched against the whole reference library. '
                'Its source should rank first, followed by its closest relatives.</span></div>',
                unsafe_allow_html=True)
    if d2.button("Run the live demo", type="primary", width="stretch", key="run_demo", on_click=_start_demo,
                 disabled=not genuine_records):
        st.switch_page("views/search.py")

# ------------------------------------------------------------- workspaces
ui.section("Three analysis workspaces",
           "Every result is computed by GenomeAlign's native Smith–Waterman engines — "
           "no external alignment service is involved.")
cards = [
    ("search", "Reference Search", "Submit one DNA sequence and rank it against the genuine reference "
     "library on both strands, with full alignments for the best matches.", "views/search.py", "Search references"),
    ("pairwise", "Pairwise Alignment", "Compare two sequences to find their optimal local alignment, with "
     "identity, gaps, coordinates and the scoring matrix itself.", "views/pairwise.py", "Align two sequences"),
    ("performance", "Performance Laboratory", "Run identical workloads on Sequential, OpenMP, MPI and Hybrid "
     "engines and measure runtime, speedup and efficiency.", "views/performance.py", "Open the lab"),
]
columns = st.columns(3, gap="medium")
for column, (icon, title, text, path, cta) in zip(columns, cards):
    with column:
        st.markdown(f'<div class="ga-card"><div class="icon">{ICONS[icon]}</div><h3>{title}</h3>'
                    f'<p>{text}</p></div>', unsafe_allow_html=True)
        with st.container(key=f"golink_{icon}"):
            st.page_link(path, label=cta)

# ---------------------------------------------------------------- engines
ui.section("Computational engines",
           "Engines are detected automatically. An engine that is not installed is never simulated.")
descriptions = {
    "serial": "Reference implementation: full dynamic-programming matrix with traceback.",
    "openmp": "Shared memory: anti-diagonal wavefront for one alignment, thread pool for searches.",
    "mpi": "Distributed memory: references and matrix column blocks spread across processes.",
    "hybrid": "MPI processes, each running an OpenMP team — two levels of parallelism.",
}
columns = st.columns(4, gap="small")
for column, mode in zip(columns, engine.MODES):
    state = status[mode]
    dot = "on" if state["available"] else "off"
    detail = descriptions[mode] if state["available"] else f"Unavailable: {state['reason']}"
    column.markdown(f'<div class="ga-engine"><div class="ga-dot {dot}"></div><div>'
                    f'<b>{engine.MODE_LABELS[mode]}</b><span>{detail}</span></div></div>',
                    unsafe_allow_html=True)

# --------------------------------------------------------------- library
ui.section("A genuine reference library",
           "Every record keeps its accession, organism, gene annotation, NCBI source link and "
           "retrieval date. Counts below are read from the library files and update as it grows.")
columns = st.columns(len(genuine) or 1, gap="small")
for column, library in zip(columns, genuine):
    mean = library.total_bases / library.record_count if library.record_count else 0
    column.markdown(
        f'<div class="ga-tile"><div class="k">{library.label}</div><div class="v">{library.record_count:,}</div>'
        f'<div class="n">records · mean {mean:,.0f} bp</div></div>', unsafe_allow_html=True)

st.markdown(
    '<div class="ga-band"><h2>One exact algorithm, four ways to scale</h2>'
    '<p>The same Smith–Waterman recurrence runs sequentially, across shared-memory threads, across '
    'distributed processes and as a hybrid of both. Every engine returns identical alignments, so what '
    'you measure in the Performance Laboratory is the cost or benefit of parallelism itself.</p></div>',
    unsafe_allow_html=True)
c1, c2, _ = st.columns([0.5, 0.75, 3], gap="small")
with c1.container(key="golink_about"):
    st.page_link("views/about.py", label="How it works")
with c2.container(key="golink_perf2"):
    st.page_link("views/performance.py", label="See measured results")
