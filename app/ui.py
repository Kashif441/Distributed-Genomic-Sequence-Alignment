"""Design system and shared components for GenomeAlign Studio."""

from __future__ import annotations

import html
import json

import streamlit as st

from assets import ICONS, LOGO_MARK
from genomealign import config, engine
from genomealign.engine import Scoring, Workers

FOREST, MOSS, SAGE, IVORY, GOLD = "#142820", "#304B3C", "#C4E6AD", "#F5F3E9", "#B99762"
INK_SOFT = "#3D5246"      # secondary text: 8.4:1 on ivory
LINE = "#D9D4C0"
CARD = "#FBFAF4"

PAGES = [
    ("home", "Home", "views/home.py"),
    ("search", "Reference Search", "views/search.py"),
    ("pairwise", "Pairwise", "views/pairwise.py"),
    ("datasets", "Datasets", "views/datasets.py"),
    ("performance", "Performance", "views/performance.py"),
    ("about", "About", "views/about.py"),
]

CSS = f"""
<style>
:root {{
  --forest:{FOREST}; --moss:{MOSS}; --sage:{SAGE}; --ivory:{IVORY}; --gold:{GOLD};
  --ink-soft:{INK_SOFT}; --line:{LINE}; --card:{CARD};
  --sans: Manrope, Inter, "Segoe UI", system-ui, sans-serif;
  --mono: "JetBrains Mono", "Cascadia Code", Consolas, monospace;
}}
html, body, .stApp {{ background: var(--ivory); color: var(--forest); font-family: var(--sans); }}
header[data-testid="stHeader"], [data-testid="stToolbar"], [data-testid="stDecoration"],
[data-testid="stSidebarCollapsedControl"], footer, #MainMenu {{ display:none !important; }}
[data-testid="stMainBlockContainer"], .block-container {{
  max-width: 1240px; padding: 1.1rem 2.2rem 4rem; }}
@media (max-width: 760px) {{ [data-testid="stMainBlockContainer"], .block-container {{ padding: .8rem 1rem 3rem; }} }}

h1, h2, h3, h4 {{ font-family: var(--sans) !important; color: var(--forest) !important;
  letter-spacing: -0.02em; }}
p, li, label, .stMarkdown {{ color: var(--forest); }}
a {{ color: var(--moss); }}

/* ---------- navigation ---------- */
.st-key-topnav {{ border-bottom: 1px solid var(--line); padding: .35rem 0 .7rem; margin-bottom: .6rem; }}
.st-key-topnav [data-testid="stHorizontalBlock"] {{ align-items: center; gap: .25rem; }}
.ga-brand {{ display:flex; align-items:center; gap:.65rem; font-weight:800; font-size:1.22rem;
  letter-spacing:-.02em; color:var(--forest); white-space:nowrap; }}
.ga-brand small {{ display:block; font-weight:600; font-size:.7rem; letter-spacing:.14em;
  text-transform:uppercase; color:var(--ink-soft); margin-top:-2px; }}
[class*="st-key-nav_"] [data-testid="stPageLink"] a {{
  justify-content:center; border-radius:999px; padding:.42rem .2rem; border:1px solid transparent;
  transition: background .15s ease, border-color .15s ease; }}
[class*="st-key-nav_"] [data-testid="stPageLink"] a:hover {{ background: #ECE8D8; border-color: var(--line); }}
[class*="st-key-nav_"] [data-testid="stPageLink"] p {{ font-weight:650; font-size:.92rem; color:var(--forest);
  white-space:nowrap; }}
[class*="st-key-navactive_"] [data-testid="stPageLink"] a {{ background: var(--forest); }}
[class*="st-key-navactive_"] [data-testid="stPageLink"] p {{ color: var(--ivory) !important; }}

/* ---------- buttons & links styled as buttons ---------- */
.stButton > button, .stDownloadButton > button, .stFormSubmitButton > button {{
  border-radius: 999px; font-weight: 700; padding: .55rem 1.25rem; min-height: 2.75rem;
  font-family: var(--sans); }}
button[data-testid="stBaseButton-primary"], button[data-testid="stBaseButton-primaryFormSubmit"] {{
  background: var(--forest) !important; color: var(--ivory) !important; border: 1px solid var(--forest) !important; }}
button[data-testid="stBaseButton-primary"]:hover, button[data-testid="stBaseButton-primaryFormSubmit"]:hover {{
  background: var(--moss) !important; border-color: var(--moss) !important; }}
button[data-testid="stBaseButton-primary"] p, button[data-testid="stBaseButton-primaryFormSubmit"] p {{ color: var(--ivory) !important; }}
button[data-testid="stBaseButton-secondary"], button[data-testid="stBaseButton-secondaryFormSubmit"] {{
  background: transparent !important; color: var(--forest) !important; border: 1.5px solid var(--forest) !important; }}
button[data-testid="stBaseButton-secondary"]:hover {{ background: #ECE8D8 !important; }}
button:disabled {{ opacity: .45 !important; }}
.st-key-cta_primary [data-testid="stPageLink"] a, .st-key-cta_secondary [data-testid="stPageLink"] a,
[class*="st-key-golink"] [data-testid="stPageLink"] a {{
  border-radius:999px; padding:.78rem 1.5rem; justify-content:center; font-weight:750; }}
.st-key-cta_primary [data-testid="stPageLink"] a {{ background: var(--forest); }}
.st-key-cta_primary [data-testid="stPageLink"] p {{ color: var(--ivory) !important; font-weight:750; font-size:1.02rem; }}
.st-key-cta_primary [data-testid="stPageLink"] a:hover {{ background: var(--moss); }}
.st-key-cta_secondary [data-testid="stPageLink"] a {{ border:1.5px solid var(--forest); background: transparent; }}
.st-key-cta_secondary [data-testid="stPageLink"] p {{ color: var(--forest) !important; font-weight:750; font-size:1.02rem; }}
.st-key-cta_secondary [data-testid="stPageLink"] a:hover {{ background:#ECE8D8; }}
[class*="st-key-golink"] [data-testid="stPageLink"] a {{ border:1.5px solid var(--forest); padding:.55rem 1rem; }}
[class*="st-key-golink"] [data-testid="stPageLink"] p {{ font-weight:750; color:var(--forest) !important; }}
[class*="st-key-golink"] [data-testid="stPageLink"] a:hover {{ background: var(--forest); }}
[class*="st-key-golink"] [data-testid="stPageLink"] a:hover p {{ color: var(--ivory) !important; }}

/* ---------- inputs ---------- */
textarea {{ font-family: var(--mono) !important; font-size: .86rem !important; letter-spacing: .03em; }}
[data-testid="stWidgetLabel"] p {{ font-weight: 700; font-size: .9rem; color: var(--forest); }}
[data-baseweb="input"], [data-baseweb="textarea"], [data-baseweb="select"] > div {{ background: #FFFEF8 !important; }}
[data-testid="stFileUploaderDropzone"] {{ background: #FFFEF8; border: 1.5px dashed #B9B39A; }}
[data-testid="stExpander"] details {{ border-radius: 14px; border-color: var(--line); background: var(--card); }}
[data-testid="stExpander"] summary p {{ font-weight: 700; }}
[data-testid="stTabs"] [data-baseweb="tab-list"] {{ gap: .4rem; border-bottom: 1px solid var(--line); }}
[data-testid="stTabs"] [data-baseweb="tab"] p {{ font-weight: 700; font-size: .95rem; }}
[data-testid="stTabs"] [data-baseweb="tab-highlight"] {{ background: var(--forest); height: 3px; }}
[data-testid="stAlert"] {{ border-radius: 14px; }}
[data-testid="stMetric"] {{ background: var(--card); border:1px solid var(--line); border-radius: 16px; padding: .9rem 1rem; }}
[data-testid="stMetricValue"] {{ font-weight: 800; color: var(--forest); }}
[data-testid="stMetricLabel"] p {{ font-weight: 700; color: var(--ink-soft); text-transform: uppercase;
  letter-spacing: .06em; font-size: .74rem; }}
[data-testid="stVerticalBlockBorderWrapper"]:has(> div > [data-testid="stVerticalBlock"]) {{ border-radius: 20px; }}
[data-testid="stDataFrame"] {{ border-radius: 14px; overflow: hidden; border: 1px solid var(--line); }}

/* ---------- editorial building blocks ---------- */
.ga-eyebrow {{ font-size:.76rem; font-weight:800; letter-spacing:.16em; text-transform:uppercase;
  color: var(--moss); display:flex; align-items:center; gap:.55rem; margin-bottom:.7rem; }}
.ga-eyebrow::before {{ content:""; width:26px; height:2px; background: var(--gold); display:inline-block; }}
.ga-hero h1 {{ font-size: clamp(2.6rem, 5.6vw, 4.6rem); line-height: 1.02; font-weight: 800;
  letter-spacing: -0.045em; margin: 0 0 1.2rem; padding:0; }}
.ga-hero h1 em {{ font-style: normal; color: var(--moss); background: linear-gradient(transparent 78%, rgba(196,230,173,.75) 78%); }}
.ga-hero .lead {{ font-size: 1.22rem; line-height: 1.6; color: var(--ink-soft); max-width: 33rem; margin-bottom: 1.6rem; }}
.ga-page-head {{ position: relative; padding: 1.3rem 0 1rem; margin-bottom: .6rem; overflow: hidden; border-radius: 0 0 28px 0; }}
.ga-page-head h1 {{ font-size: clamp(2rem, 3.6vw, 2.9rem); font-weight: 800; letter-spacing:-.035em;
  line-height:1.08; margin: 0 0 .55rem; padding:0; }}
.ga-page-head p.lead {{ font-size: 1.08rem; line-height: 1.6; color: var(--ink-soft); max-width: 46rem; margin:0; }}
.ga-page-head .ga-blob {{ position:absolute; right:-60px; top:-90px; opacity:.8; z-index:0; pointer-events:none; }}
.ga-page-head > *:not(.ga-blob) {{ position: relative; z-index: 1; }}
.ga-section-title {{ font-size: 1.75rem; font-weight: 800; letter-spacing: -.03em; margin: 2.4rem 0 .35rem; }}
.ga-section-text {{ color: var(--ink-soft); font-size: 1.02rem; line-height:1.6; max-width: 44rem; margin-bottom: 1.2rem; }}
.ga-hero-art svg {{ width: 100%; height: auto; display:block; }}
.ga-tiles {{ display:grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: .9rem; margin: .4rem 0 1rem; }}
.ga-tile {{ background: var(--card); border: 1px solid var(--line); border-radius: 18px; padding: 1rem 1.15rem; }}
.ga-tile .v {{ font-size: clamp(1.15rem, 1.9vw, 1.75rem); overflow-wrap:anywhere; font-weight: 800; letter-spacing:-.03em; line-height:1.15; color: var(--forest); }}
.ga-tile .k {{ font-size: .74rem; font-weight: 800; letter-spacing: .1em; text-transform: uppercase; color: var(--ink-soft); }}
.ga-tile .n {{ font-size: .82rem; color: var(--ink-soft); margin-top: .2rem; }}
.ga-tile.dark {{ background: var(--forest); border-color: var(--forest); }}
.ga-tile.dark .v {{ color: var(--sage); }} .ga-tile.dark .k, .ga-tile.dark .n {{ color: #D9E6CF; }}
.ga-card {{ background: var(--card); border:1px solid var(--line); border-radius: 22px; padding: 1.4rem 1.4rem 1.2rem;
  height: 100%; min-height: 15.2rem; margin-bottom: .8rem; }}
.ga-card .icon {{ width: 52px; height: 52px; border-radius: 16px; display:flex; align-items:center; justify-content:center;
  background: var(--sage); color: var(--forest); margin-bottom: 1rem; }}
.ga-card h3 {{ font-size: 1.22rem; font-weight: 800; margin: 0 0 .45rem; padding: 0; }}
.ga-card p {{ color: var(--ink-soft); line-height: 1.55; font-size: .97rem; margin: 0; }}
.ga-engine {{ display:flex; gap:.8rem; align-items:flex-start; background: var(--card); border:1px solid var(--line);
  border-radius: 18px; padding: 1rem 1.1rem; height:100%; }}
.ga-dot {{ width: 11px; height: 11px; border-radius: 50%; margin-top: .4rem; flex: none; }}
.ga-dot.on {{ background: #2F8A4E; box-shadow: 0 0 0 4px rgba(47,138,78,.16); }}
.ga-dot.off {{ background: #A0553F; box-shadow: 0 0 0 4px rgba(160,85,63,.16); }}
.ga-engine b {{ font-size: 1.02rem; }} .ga-engine span {{ display:block; color: var(--ink-soft); font-size: .88rem; line-height:1.45; }}
.ga-band {{ background: var(--forest); color: var(--ivory); border-radius: 28px; padding: 2.2rem 2.2rem; margin: 2.6rem 0 1rem;
  position: relative; overflow: hidden; }}
.ga-band h2 {{ color: var(--ivory) !important; font-size: 1.9rem; font-weight: 800; margin: 0 0 .5rem; padding:0; }}
.ga-band p {{ color: #DCE7D3; font-size: 1.04rem; line-height: 1.6; max-width: 40rem; margin:0; }}
.ga-chip {{ display:inline-block; padding: .18rem .62rem; border-radius: 999px; font-size: .76rem; font-weight: 750;
  background: #E7EEDD; color: var(--forest); border: 1px solid #CFDCC2; margin: 0 .3rem .3rem 0; }}
.ga-chip.gold {{ background: #F3EAD8; border-color: #E0CDA6; }}
.ga-chip.warn {{ background: #F6E3DC; border-color: #E5C2B5; color: #6B2E1E; }}
.ga-note {{ border-left: 4px solid var(--gold); background: #F7F0E1; padding: .8rem 1rem; border-radius: 0 12px 12px 0;
  color: var(--forest); font-size: .93rem; line-height: 1.55; margin: .6rem 0 1rem; }}
.ga-note.green {{ border-left-color: var(--moss); background: #EAF1E2; }}
.ga-footer {{ margin-top: 3.5rem; padding-top: 1.2rem; border-top: 1px solid var(--line); color: var(--ink-soft);
  font-size: .86rem; display:flex; justify-content:space-between; flex-wrap:wrap; gap:.6rem; }}

/* ---------- alignment viewer ---------- */
.ga-aln {{ background: #FFFEF8; border: 1px solid var(--line); border-radius: 16px; padding: 1rem 1.1rem;
  overflow-x: auto; }}
.ga-aln .blk {{ margin-bottom: .9rem; }}
.ga-aln .row {{ font-family: var(--mono); font-size: .9rem; line-height: 1.55; white-space: pre; display:flex; }}
.ga-aln .lab {{ width: 7.5rem; flex:none; color: var(--ink-soft); font-weight: 600; overflow:hidden; text-overflow: ellipsis; }}
.ga-aln .pos {{ width: 4.2rem; flex:none; text-align:right; padding-right:.7rem; color: var(--ink-soft); }}
.ga-aln .m {{ background: #DCEBCD; color: #0E2418; }}
.ga-aln .x {{ background: #F1DDB8; color: #4A2F06; font-weight: 700; }}
.ga-aln .g {{ background: #E9E6DA; color: #5B6158; }}
.ga-aln .bar {{ color: var(--moss); }}
.ga-legend {{ display:flex; gap: 1rem; flex-wrap: wrap; font-size: .84rem; color: var(--ink-soft); margin-top: .3rem; }}
.ga-legend i {{ font-style: normal; font-family: var(--mono); padding: 0 .35rem; border-radius: 4px; margin-right: .35rem; }}
.ga-seq {{ font-family: var(--mono); font-size: .84rem; line-height: 1.6; word-break: break-all; background: #FFFEF8;
  border: 1px solid var(--line); border-radius: 14px; padding: .8rem 1rem; color: var(--forest); max-height: 220px; overflow:auto; }}
</style>
"""


def inject_css() -> None:
    st.markdown(CSS, unsafe_allow_html=True)


def top_nav(active: str) -> None:
    with st.container(key="topnav"):
        columns = st.columns([2.3, 0.75, 1.45, 0.95, 0.95, 1.15, 0.8], vertical_alignment="center")
        columns[0].markdown(
            f'<div class="ga-brand">{LOGO_MARK}<div>GenomeAlign<small>Studio</small></div></div>',
            unsafe_allow_html=True)
        for column, (key, label, path) in zip(columns[1:], PAGES):
            prefix = "navactive_" if key == active else "nav_"
            with column.container(key=f"{prefix}{key}"):
                st.page_link(path, label=label)


def page_header(eyebrow: str, title: str, lead: str) -> None:
    from assets import organic_blob
    st.markdown(
        f'<div class="ga-page-head"><div class="ga-blob">{organic_blob(width=360, opacity=0.38)}</div>'
        f'<div class="ga-eyebrow">{html.escape(eyebrow)}</div><h1>{html.escape(title)}</h1>'
        f'<p class="lead">{lead}</p></div>', unsafe_allow_html=True)


def section(title: str, text: str = "") -> None:
    body = f'<div class="ga-section-title">{html.escape(title)}</div>'
    if text:
        body += f'<div class="ga-section-text">{text}</div>'
    st.markdown(body, unsafe_allow_html=True)


def tiles(items: list[tuple[str, str, str]], dark_first: bool = False) -> None:
    cells = []
    for index, (label, value, note) in enumerate(items):
        cls = "ga-tile dark" if dark_first and index == 0 else "ga-tile"
        note_html = f'<div class="n">{html.escape(note)}</div>' if note else ""
        cells.append(f'<div class="{cls}"><div class="k">{html.escape(label)}</div>'
                     f'<div class="v">{html.escape(value)}</div>{note_html}</div>')
    st.markdown(f'<div class="ga-tiles">{"".join(cells)}</div>', unsafe_allow_html=True)


def note(text: str, kind: str = "gold") -> None:
    cls = "ga-note green" if kind == "green" else "ga-note"
    st.markdown(f'<div class="{cls}">{text}</div>', unsafe_allow_html=True)


def chips(labels: list[tuple[str, str]]) -> str:
    return "".join(f'<span class="ga-chip {kind}">{html.escape(text)}</span>' for text, kind in labels)


def footer() -> None:
    st.markdown(
        '<div class="ga-footer"><span><b>GenomeAlign Studio</b> · Parallel and Distributed Computing project</span>'
        '<span>Smith–Waterman in C++17 · OpenMP · MPI · Hybrid · Reference data from NCBI</span></div>',
        unsafe_allow_html=True)


def fmt_ms(value: float) -> str:
    if value >= 1000:
        return f"{value / 1000:,.2f} s"
    if value >= 10:
        return f"{value:,.0f} ms"
    if value >= 0.01:
        return f"{value:,.2f} ms"
    return "< 0.01 ms"


# --------------------------------------------------------- alignment view

def alignment_html(a1: str, a2: str, start1: int, start2: int, label1: str, label2: str,
                   width: int = 60) -> str:
    """Colour-coded alignment in blocks; positions are 1-based like sequence viewers."""
    if not a1:
        return '<div class="ga-aln"><span style="color:#3D5246">No positive-scoring local alignment.</span></div>'
    blocks = []
    pos1, pos2 = start1, start2
    for offset in range(0, len(a1), width):
        s1, s2 = a1[offset:offset + width], a2[offset:offset + width]
        top, mid, bottom = [], [], []
        for x, y in zip(s1, s2):
            if x == "-" or y == "-":
                cls, bar = "g", " "
            elif x == y and x != "N":
                cls, bar = "m", "|"
            else:
                cls, bar = "x", "·"
            top.append(f'<span class="{cls}">{x}</span>')
            bottom.append(f'<span class="{cls}">{y}</span>')
            mid.append(bar)
        n1 = sum(c != "-" for c in s1)
        n2 = sum(c != "-" for c in s2)
        first1 = pos1 + 1
        first2 = pos2 + 1
        blocks.append(
            '<div class="blk">'
            f'<div class="row"><span class="lab">{html.escape(label1)}</span><span class="pos">{first1}</span>{"".join(top)}</div>'
            f'<div class="row"><span class="lab"></span><span class="pos"></span><span class="bar">{"".join(mid)}</span></div>'
            f'<div class="row"><span class="lab">{html.escape(label2)}</span><span class="pos">{first2}</span>{"".join(bottom)}</div>'
            '</div>')
        pos1 += n1
        pos2 += n2
    legend = ('<div class="ga-legend"><span><i class="m" style="background:#DCEBCD">A</i>match</span>'
              '<span><i style="background:#F1DDB8">A</i>mismatch or N</span>'
              '<span><i style="background:#E9E6DA">-</i>gap</span>'
              '<span><i>|</i>identical base</span></div>')
    return f'<div class="ga-aln">{"".join(blocks)}</div>{legend}'


# -------------------------------------------------------- shared controls

def scoring_controls(prefix: str) -> Scoring:
    c1, c2, c3 = st.columns(3)
    match = c1.number_input("Match", 1, config.MAX_ABS_SCORE, 2, key=f"{prefix}_match")
    mismatch = c2.number_input("Mismatch", -config.MAX_ABS_SCORE, 0, -1, key=f"{prefix}_mismatch")
    gap = c3.number_input("Gap", -config.MAX_ABS_SCORE, 0, -2, key=f"{prefix}_gap")
    return Scoring(int(match), int(mismatch), int(gap))


def engine_controls(prefix: str, allow: tuple[str, ...] = engine.MODES) -> Workers:
    """Mode selector showing only genuinely available engines, plus worker counts."""
    status = engine.engine_status()
    modes = [m for m in allow if status[m]["available"]]
    cpus = config.available_cpus()
    if not modes:
        st.error("No computational engine is available. Build it with `make`.")
        st.stop()
    mode = st.segmented_control(
        "Execution engine", modes, default=modes[0], key=f"{prefix}_mode",
        format_func=lambda m: engine.MODE_LABELS[m].replace(" MPI + OpenMP", ""),
        width="stretch")
    mode = mode or modes[0]
    unavailable = [f"{engine.MODE_LABELS[m]}: {status[m]['reason']}" for m in allow
                   if not status[m]["available"]]
    threads, processes = 1, 1
    if mode in ("openmp", "hybrid") or mode == "mpi":
        c1, c2 = st.columns(2)
        if mode in ("mpi", "hybrid"):
            processes = c1.slider("MPI processes", 1, min(8, cpus), 2 if mode == "hybrid" else 4,
                                  key=f"{prefix}_procs_{mode}")
        if mode in ("openmp", "hybrid"):
            limit = max(1, min(12, cpus // max(1, processes)))
            default = min(4 if mode == "openmp" else 2, limit)
            threads = (c2 if mode == "hybrid" else c1).slider(
                "OpenMP threads per process" if mode == "hybrid" else "OpenMP threads",
                1, limit, default, key=f"{prefix}_threads_{mode}_{limit}")
    workers = Workers(mode, threads, processes)
    st.caption(f"{workers.total} worker(s) of {cpus} logical CPUs"
               + (" · " + "; ".join(unavailable) if unavailable else ""))
    return workers


def signature(*values) -> str:
    return json.dumps(values, sort_keys=True, default=str)
