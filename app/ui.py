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

# Two deliberately designed palettes. Every colour in the stylesheet, the charts and the
# diagrams is read from these tokens, so both themes stay consistent.
THEMES = {
    "light": dict(
        bg=IVORY, bg2="#ECE8D8", card=CARD, ink=FOREST, soft=INK_SOFT, line=LINE, accent=MOSS,
        sage=SAGE, gold=GOLD, input="#FFFEF8", hover="#ECE8D8", btn=FOREST, btn_ink=IVORY,
        btn_hover=MOSS, band=FOREST, band_ink=IVORY, band_soft="#DCE7D3", band_line=FOREST,
        hi_bg=FOREST, hi_v=SAGE, hi_k="#D9E6CF", chip_bg="#E7EEDD", chip_bd="#CFDCC2", chip_ink=FOREST,
        chipg_bg="#F3EAD8", chipg_bd="#E0CDA6", warn_bg="#F6E3DC", warn_bd="#E5C2B5", warn_ink="#6B2E1E",
        note_bg="#F7F0E1", noteg_bg="#EAF1E2", m_bg="#DCEBCD", m_ink="#0E2418", x_bg="#F1DDB8",
        x_ink="#4A2F06", g_bg="#E9E6DA", g_ink="#5B6158", mark="rgba(196,230,173,.75)",
        shadow="0 1px 2px rgba(20,40,32,.04)", ring="rgba(48,75,60,.35)", scheme="light"),
    "dark": dict(
        bg="#0D1713", bg2="#142820", card="#1B3026", ink=IVORY, soft="#A8BEB0", line=MOSS, accent=SAGE,
        sage=SAGE, gold=GOLD, input="#122219", hover="#243B2F", btn=SAGE, btn_ink="#0D1713",
        btn_hover="#D6EFC4", band="#142820", band_ink=IVORY, band_soft="#B9CDBE", band_line=MOSS,
        hi_bg=SAGE, hi_v="#0D1713", hi_k="#24402F", chip_bg="#22392D", chip_bd="#35543F", chip_ink="#DCEBCD",
        chipg_bg="#2E291C", chipg_bd="#5C4A2C", warn_bg="#3A2219", warn_bd="#6B3A2A", warn_ink="#F1C3B3",
        note_bg="#221F16", noteg_bg="#16261E", m_bg="#28472F", m_ink="#E2F4D4", x_bg="#4D3B1B",
        x_ink="#F6DDAA", g_bg="#24322B", g_ink="#9DB2A5", mark="rgba(196,230,173,.28)",
        shadow="0 1px 2px rgba(0,0,0,.3)", ring="rgba(196,230,173,.45)", scheme="dark"),
}


def theme_name() -> str:
    return "dark" if st.session_state.get("ga_theme") == "dark" else "light"


def palette() -> dict:
    return THEMES[theme_name()]


def _variables(p: dict) -> str:
    return "".join(f"--{k.replace('_', '-')}:{v};" for k, v in p.items() if k != "scheme")


CSS = """
:root { --sans: Manrope, Inter, "Segoe UI", system-ui, sans-serif;
  --mono: "JetBrains Mono", "Cascadia Code", Consolas, monospace; }
html, body, .stApp, [data-testid="stAppViewContainer"], [data-testid="stMain"] {
  background: var(--bg) !important; color: var(--ink); font-family: var(--sans); }
header[data-testid="stHeader"], [data-testid="stToolbar"], [data-testid="stDecoration"],
[data-testid="stSidebarCollapsedControl"], footer, #MainMenu { display:none !important; }
[data-testid="stMainBlockContainer"], .block-container { max-width: 1240px; padding: 1.1rem 2.2rem 3rem; }
h1, h2, h3, h4, h5 { font-family: var(--sans) !important; color: var(--ink) !important; letter-spacing: -0.02em; }
p, li, label, .stMarkdown, [data-testid="stMarkdownContainer"] { color: var(--ink); }
a { color: var(--accent); }
code { background: var(--bg2) !important; color: var(--ink) !important; }
.katex { color: var(--ink); }
[data-testid="stCaptionContainer"], [data-testid="stCaptionContainer"] p { color: var(--soft) !important; }
::selection { background: var(--sage); color: #0D1713; }

/* real script state: a thin bar appears only while the server is actually running a rerun */
.stApp[data-test-script-state="running"]::before { content:""; position:fixed; top:0; left:0; right:0; height:3px;
  z-index:999999; background: linear-gradient(90deg, transparent, var(--gold), var(--sage), transparent);
  background-size: 50% 100%; background-repeat:no-repeat; opacity:0;
  animation: ga-run 1s linear .15s infinite, ga-in .1s linear .15s forwards; }
@keyframes ga-run { from { background-position: -50% 0; } to { background-position: 150% 0; } }
@keyframes ga-in { to { opacity: 1; } }
/* keep stale content readable during reruns instead of fading it out */
[data-stale="true"] { opacity: 1 !important; transition: none !important; }

/* ---------- navigation ---------- */
.st-key-topnav { border-bottom: 1px solid var(--line); padding: .35rem 0 .7rem; margin-bottom: .6rem; }
.st-key-topnav [data-testid="stHorizontalBlock"] { align-items: center; gap: .25rem; }
.ga-brand { display:flex; align-items:center; gap:.65rem; font-weight:800; font-size:1.22rem;
  letter-spacing:-.02em; color:var(--ink); white-space:nowrap; }
.ga-brand small { display:block; font-weight:600; font-size:.7rem; letter-spacing:.14em;
  text-transform:uppercase; color:var(--soft); margin-top:-2px; }
.ga-brand svg rect:first-child { fill: var(--hi-bg); }
[class*="st-key-nav_"] [data-testid="stPageLink"] a, [class*="st-key-navactive_"] [data-testid="stPageLink"] a {
  justify-content:center; border-radius:999px; padding:.42rem .2rem; border:1px solid transparent;
  transition: background .12s ease, border-color .12s ease; }
[class*="st-key-nav_"] [data-testid="stPageLink"] a:hover { background: var(--hover); border-color: var(--line); }
[class*="st-key-nav_"] [data-testid="stPageLink"] p, [class*="st-key-navactive_"] [data-testid="stPageLink"] p {
  font-weight:650; font-size:.92rem; color:var(--ink); white-space:nowrap; }
[class*="st-key-navactive_"] [data-testid="stPageLink"] a { background: var(--btn); }
[class*="st-key-navactive_"] [data-testid="stPageLink"] p { color: var(--btn-ink) !important; }
.st-key-theme_toggle button { border-radius: 999px !important; min-height: 2.4rem !important; width: 2.4rem;
  padding: 0 !important; border: 1px solid var(--line) !important; background: var(--card) !important; }
.st-key-theme_toggle button:hover { background: var(--hover) !important; }
.st-key-theme_toggle button p, .st-key-theme_toggle button span { color: var(--accent) !important; font-size: 1.15rem; }
@media (max-width: 900px) {
  .st-key-topnav [data-testid="stHorizontalBlock"] { flex-wrap: wrap !important; }
  .st-key-topnav [data-testid="stColumn"] { width: auto !important; flex: 0 0 auto !important; min-width: 0 !important; }
  .st-key-topnav [data-testid="stColumn"]:first-child { flex: 1 0 100% !important; }
  .ga-brand { padding-bottom: 1.4rem; }   /* offsets the negative margin of Streamlit markdown */
  [class*="st-key-nav"] [data-testid="stPageLink"] a { padding: .38rem .75rem; }
}
@media (max-width: 640px) {
  [data-testid="stMainBlockContainer"], .block-container { padding: .7rem .9rem 2.5rem; }
  .ga-hero h1 { font-size: 2.5rem !important; }
  .ga-card { min-height: 0 !important; }
}

/* ---------- buttons: consistent hover, active and focus states ---------- */
.stButton > button, .stDownloadButton > button, .stFormSubmitButton > button {
  border-radius: 999px; font-weight: 700; padding: .55rem 1.25rem; min-height: 2.75rem; font-family: var(--sans);
  transition: background .12s ease, border-color .12s ease, transform .06s ease; }
button:active:not(:disabled), [data-testid="stPageLink"] a:active { transform: translateY(1px) scale(.985); }
button:focus-visible, a:focus-visible, [data-testid="stPageLink"] a:focus-visible {
  outline: none !important; box-shadow: 0 0 0 3px var(--ring) !important; }
button[data-testid="stBaseButton-primary"], button[data-testid="stBaseButton-primaryFormSubmit"] {
  background: var(--btn) !important; color: var(--btn-ink) !important; border: 1px solid var(--btn) !important; }
button[data-testid="stBaseButton-primary"]:hover, button[data-testid="stBaseButton-primaryFormSubmit"]:hover {
  background: var(--btn-hover) !important; border-color: var(--btn-hover) !important; }
button[data-testid="stBaseButton-primary"] p, button[data-testid="stBaseButton-primaryFormSubmit"] p { color: var(--btn-ink) !important; }
button[data-testid="stBaseButton-secondary"], button[data-testid="stBaseButton-secondaryFormSubmit"],
[data-testid="stPopover"] > div > button, [data-testid="stPopoverButton"] {
  background: transparent !important; color: var(--ink) !important; border: 1.5px solid var(--ink) !important; }
button[data-testid="stBaseButton-secondary"] p, [data-testid="stPopoverButton"] p { color: var(--ink) !important; }
button[data-testid="stBaseButton-secondary"]:hover, [data-testid="stPopoverButton"]:hover { background: var(--hover) !important; }
button:disabled { opacity: .45 !important; }
.st-key-cta_primary [data-testid="stPageLink"] a, .st-key-cta_secondary [data-testid="stPageLink"] a,
[class*="st-key-golink"] [data-testid="stPageLink"] a {
  border-radius:999px; padding:.78rem 1.5rem; justify-content:center; font-weight:750;
  transition: background .12s ease, color .12s ease; }
.st-key-cta_primary [data-testid="stPageLink"] a { background: var(--btn); }
.st-key-cta_primary [data-testid="stPageLink"] p { color: var(--btn-ink) !important; font-weight:750; font-size:1.02rem; }
.st-key-cta_primary [data-testid="stPageLink"] a:hover { background: var(--btn-hover); }
.st-key-cta_secondary [data-testid="stPageLink"] a { border:1.5px solid var(--ink); background: transparent; }
.st-key-cta_secondary [data-testid="stPageLink"] p { color: var(--ink) !important; font-weight:750; font-size:1.02rem; }
.st-key-cta_secondary [data-testid="stPageLink"] a:hover { background: var(--hover); }
[class*="st-key-golink"] [data-testid="stPageLink"] a { border:1.5px solid var(--ink); padding:.55rem 1rem; }
[class*="st-key-golink"] [data-testid="stPageLink"] p { font-weight:750; color:var(--ink) !important; }
[class*="st-key-golink"] [data-testid="stPageLink"] a:hover { background: var(--btn); border-color: var(--btn); }
[class*="st-key-golink"] [data-testid="stPageLink"] a:hover p { color: var(--btn-ink) !important; }

/* ---------- inputs and native widgets (themed in both modes) ---------- */
textarea { font-family: var(--mono) !important; font-size: .86rem !important; letter-spacing: .03em; }
[data-testid="stWidgetLabel"] p { font-weight: 700; font-size: .9rem; color: var(--ink); }
[data-baseweb="input"], [data-baseweb="base-input"], [data-baseweb="textarea"], [data-baseweb="select"] > div,
[data-testid="stNumberInputContainer"] { background: var(--input) !important; border-color: var(--line) !important; }
input, textarea, [data-baseweb="select"] div { color: var(--ink) !important; -webkit-text-fill-color: var(--ink); }
input::placeholder, textarea::placeholder { color: var(--soft) !important; -webkit-text-fill-color: var(--soft); opacity:.8; }
[data-baseweb="select"] svg, [data-testid="stNumberInput"] svg, [data-testid="stExpander"] svg { color: var(--ink); fill: currentColor; }
[data-testid="stNumberInputStepDown"], [data-testid="stNumberInputStepUp"] { background: var(--input) !important; color: var(--ink) !important; }
[data-testid="stNumberInputStepDown"]:hover, [data-testid="stNumberInputStepUp"]:hover { background: var(--hover) !important; }
[data-baseweb="popover"] [role="listbox"], [data-baseweb="popover"] ul, [data-baseweb="menu"] {
  background: var(--card) !important; border: 1px solid var(--line); }
[data-baseweb="popover"] li, [role="option"] { color: var(--ink) !important; background: transparent; }
[data-baseweb="popover"] li:hover, [role="option"][aria-selected="true"] { background: var(--hover) !important; }
[data-baseweb="tooltip"] div, [data-testid="stTooltipContent"] { background: var(--bg2) !important; color: var(--ink) !important; }
[data-testid="stPopoverBody"] { background: var(--card) !important; border: 1px solid var(--line) !important; }
[data-testid="stFileUploaderDropzone"] { background: var(--input) !important; border: 1.5px dashed var(--line) !important; }
[data-testid="stFileUploaderDropzone"] span, [data-testid="stFileUploaderDropzone"] small,
[data-testid="stFileUploaderDropzoneInstructions"] div { color: var(--soft) !important; }
[data-testid="stExpander"] details { border-radius: 14px; border-color: var(--line) !important; background: var(--card) !important; }
[data-testid="stExpander"] summary, [data-testid="stExpander"] summary p { font-weight: 700; color: var(--ink) !important; }
[data-testid="stExpander"] summary:hover { background: var(--hover); }
[data-testid="stTabs"] [data-baseweb="tab-list"] { gap: .4rem; border-bottom: 1px solid var(--line); background: transparent; }
[data-testid="stTabs"] [data-baseweb="tab"] { background: transparent !important; }
[data-testid="stTabs"] [data-baseweb="tab"] p { font-weight: 700; font-size: .95rem; color: var(--soft); }
[data-testid="stTabs"] [data-baseweb="tab"][aria-selected="true"] p { color: var(--ink); }
[data-testid="stTabs"] [data-baseweb="tab-highlight"] { background: var(--accent) !important; height: 3px; }
[data-testid="stTabs"] [data-baseweb="tab-border"] { background: var(--line) !important; }
button[data-testid^="stBaseButton-segmented_control"], button[data-testid^="stBaseButton-pills"] {
  background: var(--input) !important; border-color: var(--line) !important; color: var(--ink) !important; }
button[data-testid^="stBaseButton-segmented_control"] p, button[data-testid^="stBaseButton-pills"] p { color: var(--ink) !important; }
button[data-testid$="Active"] { background: var(--hover) !important; border-color: var(--accent) !important; }
button[data-testid$="Active"] p { font-weight: 750; }
/* Current Streamlit renders these with React Aria, so they are matched by test id and role. */
[data-testid="stTextAreaRootElement"], [data-testid="stTextInputRootElement"], [data-testid="stSelectbox"] [role="group"],
[data-testid="stMultiSelect"] [role="group"] { background: var(--input) !important; border-color: var(--line) !important; }
[data-testid="stSelectbox"] button, [data-testid="stSelectbox"] svg { color: var(--ink) !important; background: transparent !important; }
[data-testid="stButtonGroup"] button { background: var(--input) !important; border-color: var(--line) !important; color: var(--ink) !important; }
[data-testid="stButtonGroup"] button p { color: var(--ink) !important; }
[data-testid="stButtonGroup"] button:hover { background: var(--hover) !important; }
[data-testid="stButtonGroup"] button[aria-checked="true"], [data-testid="stButtonGroup"] button[aria-pressed="true"] {
  background: var(--hover) !important; border-color: var(--accent) !important; }
[data-testid="stVerticalBlock"] { border-color: var(--line) !important; }
[role="listbox"] { background: var(--card) !important; color: var(--ink) !important; }
[role="option"]:hover, [role="option"][data-focused] { background: var(--hover) !important; }
[role="tooltip"], [role="tooltip"] * { background: var(--bg2) !important; color: var(--ink) !important; }
[data-testid="stCaptionContainer"] { opacity: 1 !important; }
[data-testid="stCaptionContainer"] a, .ga-table a, [data-testid="stMarkdownContainer"] p a { color: var(--accent) !important; }
[data-testid="stTabs"] [role="tab"] p { color: var(--soft); }
[data-testid="stTabs"] [role="tab"][aria-selected="true"] p { color: var(--ink); }
[data-testid="stSlider"] [data-testid="stSliderThumbValue"], [data-testid="stSliderTickBarMin"],
[data-testid="stSliderTickBarMax"] { color: var(--ink) !important; }
[data-baseweb="checkbox"] > div:first-child, [data-baseweb="slider"] div[role="slider"] { box-shadow: none; }
[data-testid="stAlert"] { border-radius: 14px; }
[data-testid="stAlert"] p, [data-testid="stAlert"] div { color: var(--ink) !important; }
[data-testid="stForm"], [data-testid="stVerticalBlockBorderWrapper"] { border-color: var(--line) !important; }
[data-testid="stVerticalBlockBorderWrapper"]:has(> div > [data-testid="stVerticalBlock"]) { border-radius: 20px; }
[data-testid="stJson"] { background: var(--input) !important; border-radius: 12px; }
[data-testid="stProgress"] > div > div { background: var(--bg2) !important; }

/* ---------- themed HTML data tables ---------- */
.ga-table-wrap { border: 1px solid var(--line); border-radius: 14px; overflow: auto; background: var(--card); margin: .3rem 0 .6rem; }
table.ga-table { border-collapse: collapse; width: 100%; font-size: .88rem; color: var(--ink); }
table.ga-table th { position: sticky; top: 0; background: var(--bg2); color: var(--soft); font-weight: 700; text-align: left;
  padding: .55rem .7rem; border-bottom: 1px solid var(--line); white-space: nowrap; z-index: 1; }
table.ga-table td { padding: .48rem .7rem; border-bottom: 1px solid var(--line); white-space: nowrap; }
table.ga-table tr:last-child td { border-bottom: none; }
table.ga-table tr:hover td { background: var(--hover); }
table.ga-table .num { text-align: right; font-variant-numeric: tabular-nums; }
table.ga-table .wrap { white-space: normal; min-width: 12rem; }
.ga-bar { display:flex; align-items:center; gap:.5rem; justify-content:flex-end; }
.ga-bar i { display:block; width: 76px; height: 6px; border-radius: 99px; background: var(--bg2); overflow:hidden; flex:none; }
.ga-bar i b { display:block; height:100%; background: var(--accent); border-radius: 99px; }
.ga-ok { color: #3E9A5F; font-weight: 800; } .ga-bad { color: #C0583F; font-weight: 800; }

/* ---------- editorial building blocks ---------- */
.ga-eyebrow { font-size:.76rem; font-weight:800; letter-spacing:.16em; text-transform:uppercase;
  color: var(--accent); display:flex; align-items:center; gap:.55rem; margin-bottom:.7rem; }
.ga-eyebrow::before { content:""; width:26px; height:2px; background: var(--gold); display:inline-block; }
.ga-hero h1 { font-size: clamp(2.6rem, 5.6vw, 4.6rem); line-height: 1.02; font-weight: 800;
  letter-spacing: -0.045em; margin: 0 0 1.2rem; padding:0; }
.ga-hero h1 em { font-style: normal; color: var(--accent); background: linear-gradient(transparent 78%, var(--mark) 78%); }
.ga-hero .lead { font-size: 1.22rem; line-height: 1.6; color: var(--soft); max-width: 33rem; margin-bottom: 1.6rem; }
.ga-hero .meta { color: var(--soft); font-size: .9rem; }
.ga-page-head { position: relative; padding: 1.3rem 0 1rem; margin-bottom: .6rem; overflow: hidden; border-radius: 0 0 28px 0; }
.ga-page-head h1 { font-size: clamp(2rem, 3.6vw, 2.9rem); font-weight: 800; letter-spacing:-.035em;
  line-height:1.08; margin: 0 0 .55rem; padding:0; }
.ga-page-head p.lead { font-size: 1.08rem; line-height: 1.6; color: var(--soft); max-width: 46rem; margin:0; }
.ga-page-head .ga-blob { position:absolute; right:-60px; top:-90px; z-index:0; pointer-events:none; }
.ga-page-head .ga-blob path { fill: var(--sage); opacity: .3; }
.ga-page-head > *:not(.ga-blob) { position: relative; z-index: 1; }
.ga-section-title { font-size: 1.75rem; font-weight: 800; letter-spacing: -.03em; margin: 2.4rem 0 .35rem; color: var(--ink); }
.ga-section-text { color: var(--soft); font-size: 1.02rem; line-height:1.6; max-width: 44rem; margin-bottom: 1.2rem; }
.ga-hero-art svg { width: 100%; height: auto; display:block; }
.ga-tiles { display:grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: .9rem; margin: .4rem 0 1rem; }
.ga-tile { background: var(--card); border: 1px solid var(--line); border-radius: 18px; padding: 1rem 1.15rem; box-shadow: var(--shadow); }
.ga-tile .v { font-size: clamp(1.15rem, 1.9vw, 1.75rem); overflow-wrap:anywhere; font-weight: 800; letter-spacing:-.03em; line-height:1.15; color: var(--ink); }
.ga-tile .k { font-size: .74rem; font-weight: 800; letter-spacing: .1em; text-transform: uppercase; color: var(--soft); }
.ga-tile .n { font-size: .82rem; color: var(--soft); margin-top: .2rem; }
.ga-tile.dark { background: var(--hi-bg); border-color: var(--hi-bg); }
.ga-tile.dark .v { color: var(--hi-v); } .ga-tile.dark .k, .ga-tile.dark .n { color: var(--hi-k); }
.ga-card { background: var(--card); border:1px solid var(--line); border-radius: 22px; padding: 1.4rem 1.4rem 1.2rem;
  height: 100%; min-height: 15.2rem; margin-bottom: .8rem; box-shadow: var(--shadow); }
.ga-card .icon { width: 52px; height: 52px; border-radius: 16px; display:flex; align-items:center; justify-content:center;
  background: var(--sage); color: #142820; margin-bottom: 1rem; }
.ga-card h3 { font-size: 1.22rem; font-weight: 800; margin: 0 0 .45rem; padding: 0; }
.ga-card p { color: var(--soft); line-height: 1.55; font-size: .97rem; margin: 0; }
.ga-engine { display:flex; gap:.8rem; align-items:flex-start; background: var(--card); border:1px solid var(--line);
  border-radius: 18px; padding: 1rem 1.1rem; height:100%; }
.ga-dot { width: 11px; height: 11px; border-radius: 50%; margin-top: .4rem; flex: none; }
.ga-dot.on { background: #3E9A5F; box-shadow: 0 0 0 4px rgba(62,154,95,.18); }
.ga-dot.off { background: #A0553F; box-shadow: 0 0 0 4px rgba(160,85,63,.18); }
.ga-engine b { font-size: 1.02rem; color: var(--ink); } .ga-engine span { display:block; color: var(--soft); font-size: .88rem; line-height:1.45; }
.ga-band { background: var(--band); color: var(--band-ink); border: 1px solid var(--band-line); border-radius: 28px;
  padding: 2.2rem 2.2rem; margin: 2.6rem 0 1rem; position: relative; overflow: hidden; }
.ga-band h2 { color: var(--band-ink) !important; font-size: 1.9rem; font-weight: 800; margin: 0 0 .5rem; padding:0; }
.ga-band p { color: var(--band-soft); font-size: 1.04rem; line-height: 1.6; max-width: 40rem; margin:0; }
.ga-chip { display:inline-block; padding: .18rem .62rem; border-radius: 999px; font-size: .76rem; font-weight: 750;
  background: var(--chip-bg); color: var(--chip-ink); border: 1px solid var(--chip-bd); margin: 0 .3rem .3rem 0; }
.ga-chip.gold { background: var(--chipg-bg); border-color: var(--chipg-bd); }
.ga-chip.warn { background: var(--warn-bg); border-color: var(--warn-bd); color: var(--warn-ink); }
.ga-note { border-left: 4px solid var(--gold); background: var(--note-bg); padding: .8rem 1rem; border-radius: 0 12px 12px 0;
  color: var(--ink); font-size: .93rem; line-height: 1.55; margin: .6rem 0 1rem; }
.ga-note.green { border-left-color: var(--accent); background: var(--noteg-bg); }
.ga-footer { margin-top: 3rem; padding-top: 1.1rem; border-top: 1px solid var(--line); color: var(--soft);
  font-size: .86rem; display:flex; justify-content:space-between; flex-wrap:wrap; gap:.6rem; }
.st-key-demo { background: var(--card); border: 1px solid var(--line); border-left: 4px solid var(--gold);
  border-radius: 18px; padding: .9rem 1.2rem; margin: .6rem 0 .2rem; }
.ga-demo b { display:block; font-size: 1.12rem; color: var(--ink); margin-bottom: .2rem; }
.ga-demo span { color: var(--soft); font-size: .95rem; line-height: 1.55; }
.ga-diagram { background: var(--card); border: 1px solid var(--line); border-radius: 18px; padding: 1rem; }
.ga-diagram svg { width: 100%; height: auto; display: block; }
svg .ink { fill: var(--ink); } svg .soft { fill: var(--soft); } svg .inks { stroke: var(--ink); }
svg .empty, svg .boxl { fill: var(--bg2); }

/* ---------- alignment viewer ---------- */
.ga-aln { background: var(--input); border: 1px solid var(--line); border-radius: 16px; padding: 1rem 1.1rem; overflow-x: auto; }
.ga-aln .blk { margin-bottom: .9rem; }
.ga-aln .row { font-family: var(--mono); font-size: .9rem; line-height: 1.55; white-space: pre; display:flex; color: var(--ink); }
.ga-aln .lab { width: 7.5rem; flex:none; color: var(--soft); font-weight: 600; overflow:hidden; text-overflow: ellipsis; }
.ga-aln .pos { width: 4.2rem; flex:none; text-align:right; padding-right:.7rem; color: var(--soft); }
.ga-aln .m, .ga-legend .m { background: var(--m-bg); color: var(--m-ink); }
.ga-aln .x, .ga-legend .x { background: var(--x-bg); color: var(--x-ink); font-weight: 700; }
.ga-aln .g, .ga-legend .g { background: var(--g-bg); color: var(--g-ink); }
.ga-aln .bar { color: var(--accent); }
.ga-legend { display:flex; gap: 1rem; flex-wrap: wrap; font-size: .84rem; color: var(--soft); margin-top: .3rem; }
.ga-legend i { font-style: normal; font-family: var(--mono); padding: 0 .35rem; border-radius: 4px; margin-right: .35rem; }
.ga-seq { font-family: var(--mono); font-size: .84rem; line-height: 1.6; word-break: break-all; background: var(--input);
  border: 1px solid var(--line); border-radius: 14px; padding: .8rem 1rem; color: var(--ink); max-height: 220px; overflow:auto; }
"""


def inject_css() -> None:
    p = palette()
    st.markdown(f"<style>:root{{{_variables(p)} color-scheme:{p['scheme']};}}{CSS}</style>",
                unsafe_allow_html=True)


def _toggle_theme() -> None:
    st.session_state["ga_theme"] = "light" if theme_name() == "dark" else "dark"


def top_nav(active: str) -> None:
    with st.container(key="topnav"):
        columns = st.columns([2.2, 0.75, 1.45, 0.95, 0.95, 1.15, 0.8, 0.45], vertical_alignment="center")
        columns[0].markdown(
            f'<div class="ga-brand">{LOGO_MARK}<div>GenomeAlign<small>Studio</small></div></div>',
            unsafe_allow_html=True)
        for column, (key, label, path) in zip(columns[1:], PAGES):
            prefix = "navactive_" if key == active else "nav_"
            with column.container(key=f"{prefix}{key}"):
                st.page_link(path, label=label)
        dark = theme_name() == "dark"
        columns[-1].button(":material/light_mode:" if dark else ":material/dark_mode:", key="theme_toggle",
                           on_click=_toggle_theme, type="tertiary",
                           help="Switch to light theme" if dark else "Switch to dark theme")


def page_header(eyebrow: str, title: str, lead: str) -> None:
    from assets import organic_blob
    st.markdown(
        f'<div class="ga-page-head"><div class="ga-blob">{organic_blob(width=360, opacity=1)}</div>'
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
    st.markdown('<div class="ga-footer"><span><b>GenomeAlign Studio</b></span>'
                '<span>DNA similarity search and alignment</span></div>', unsafe_allow_html=True)


def data_table(rows: list[dict], *, numeric: tuple = (), formats: dict | None = None,
               bars: dict | None = None, links: dict | None = None, wrap: tuple = (),
               booleans: tuple = (), max_height: int | None = None) -> None:
    """Themed, lightweight HTML table (canvas data grids ignore the page theme).

    bars: column -> maximum value (renders a proportional bar plus the value)
    links: column -> link text (cell value is the URL)
    """
    if not rows:
        return
    formats, bars, links = formats or {}, bars or {}, links or {}
    columns = list(rows[0])
    head = "".join(f'<th class="{"num" if c in numeric or c in bars else ""}">{html.escape(c)}</th>' for c in columns)
    body = []
    for row in rows:
        cells = []
        for c in columns:
            value = row.get(c)
            if c in links:
                text = (f'<a href="{html.escape(str(value))}" target="_blank" rel="noopener">{links[c]}</a>'
                        if value else "—")
                cells.append(f"<td>{text}</td>")
                continue
            if c in booleans:
                cells.append(f'<td class="num">{"<span class=ga-ok>✓</span>" if value else "<span class=ga-bad>✗</span>"}</td>')
                continue
            shown = formats[c].format(value) if c in formats and value is not None else ("—" if value in (None, "") else str(value))
            if c in bars and value is not None:
                width = max(0.0, min(100.0, 100.0 * float(value) / bars[c]))
                cells.append(f'<td class="num"><div class="ga-bar"><i><b style="width:{width:.1f}%"></b></i>'
                             f'{html.escape(shown)}</div></td>')
            else:
                cls = "num" if c in numeric else ("wrap" if c in wrap else "")
                cells.append(f'<td class="{cls}">{html.escape(shown)}</td>')
        body.append(f"<tr>{''.join(cells)}</tr>")
    style = f' style="max-height:{max_height}px"' if max_height else ""
    st.markdown(f'<div class="ga-table-wrap"{style}><table class="ga-table"><thead><tr>{head}</tr></thead>'
                f'<tbody>{"".join(body)}</tbody></table></div>', unsafe_allow_html=True)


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
        return '<div class="ga-aln"><span style="color:var(--soft)">No positive-scoring local alignment.</span></div>'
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
    legend = ('<div class="ga-legend"><span><i class="m">A</i>match</span>'
              '<span><i class="x">A</i>mismatch or N</span>'
              '<span><i class="g">-</i>gap</span>'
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
    import data_cache
    status = data_cache.engine_status()
    modes = [m for m in allow if status[m]["available"]]
    cpus = config.available_cpus()
    if not modes:
        st.error("No computational engine is available. Build it with `make`.")
        st.stop()
    mode = st.segmented_control(
        "Execution engine", modes, key=f"{prefix}_mode",
        default=None if f"{prefix}_mode" in st.session_state else modes[0],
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
