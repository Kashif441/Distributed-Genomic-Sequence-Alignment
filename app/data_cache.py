"""Process-wide caches for data that is expensive to read on every Streamlit rerun.

Results are shared read-only objects (st.cache_resource, no copying). Anything that
changes the files on disk calls invalidate(); a short TTL also picks up changes made
outside the app, such as `scripts/download_dataset.py --expand`.
"""

from __future__ import annotations

import streamlit as st

from genomealign import benchmark, datasets, engine

TTL = 60


@st.cache_resource(ttl=TTL, show_spinner=False)
def libraries() -> list[datasets.Library]:
    return datasets.list_libraries()


@st.cache_resource(ttl=TTL, show_spinner=False)
def records(library_key: str) -> list[dict]:
    library = next((lib for lib in libraries() if lib.key == library_key), None)
    return datasets.library_records(library) if library else []


def genuine_categories() -> list[datasets.Library]:
    return [lib for lib in libraries() if lib.kind == datasets.GENUINE and lib.key != "real:all"]


@st.cache_resource(ttl=TTL, show_spinner=False)
def all_genuine_records() -> list[dict]:
    return [row for lib in genuine_categories() for row in records(lib.key)]


@st.cache_resource(ttl=300, show_spinner=False)
def engine_status() -> dict:
    return engine.engine_status()


def available_modes() -> list[str]:
    return [mode for mode, info in engine_status().items() if info["available"]]


@st.cache_resource(ttl=TTL, show_spinner=False)
def saved_runs() -> list[dict]:
    return benchmark.load_saved_runs()


@st.cache_resource(show_spinner=False)
def hardware() -> dict:
    return benchmark.hardware_info()


def invalidate() -> None:
    """Call after anything writes datasets or benchmark results."""
    for function in (libraries, records, all_genuine_records, saved_runs):
        function.clear()
