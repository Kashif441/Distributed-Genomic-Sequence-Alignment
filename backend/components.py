import base64
from pathlib import Path

import streamlit as st


PROJECT_ROOT = Path(__file__).resolve().parents[1]
LOGO_PATH = Path(__file__).resolve().parent / "dna_helix.svg"
HERO_IMAGE_PATH = PROJECT_ROOT / "assets" / "images" / "genomealign-hero.svg"
NAVIGATION_PAGES = (
    "Home",
    "Reference Search",
    "Pairwise Alignment",
    "Dataset Library",
    "Performance Lab",
    "About",
)
PERSISTED_WIDGET_VALUES = (
    ("reference_sequence_input", "saved_reference_sequence", "TTACGTAA"),
    ("query_sequence_input", "saved_query_sequence", "GGACGTCC"),
    ("reference_input_source", "saved_reference_source", "Manual"),
    ("query_input_source", "saved_query_source", "Manual"),
    ("execution_mode", "saved_execution_mode", "Sequential"),
    ("match_score_input", "saved_match_score", 2),
    ("mismatch_penalty_input", "saved_mismatch_penalty", -1),
    ("gap_penalty_input", "saved_gap_penalty", -2),
    ("include_scoring_matrix", "saved_include_scoring_matrix", True),
)


def snapshot_widget_state():
    if st.session_state.get("last_rendered_page") != "Pairwise Alignment":
        return
    for widget_key, saved_key, _ in PERSISTED_WIDGET_VALUES:
        if widget_key in st.session_state:
            st.session_state[saved_key] = st.session_state[widget_key]


def navigate_to_page(page):
    snapshot_widget_state()
    st.session_state["primary_navigation"] = page


def _image_data_uri(image_path):
    encoded = base64.b64encode(image_path.read_bytes()).decode("ascii")
    return f"data:image/svg+xml;base64,{encoded}"


def render_navigation():
    if st.session_state.get("primary_navigation") not in NAVIGATION_PAGES:
        st.session_state["primary_navigation"] = "Home"

    brand_column, navigation_column = st.columns([2, 8])
    with brand_column:
        logo_uri = _image_data_uri(LOGO_PATH)
        st.markdown(
            f"""
            <div class="brand-lockup">
              <img src="{logo_uri}" alt="GenomeAlign DNA mark"/>
              <div>
                <span class="brand-name">GenomeAlign</span>
                <span class="brand-edition">STUDIO</span>
              </div>
            </div>
            """,
            unsafe_allow_html=True,
        )
    with navigation_column:
        st.radio(
            "Primary navigation",
            options=NAVIGATION_PAGES,
            horizontal=True,
            key="primary_navigation",
            on_change=snapshot_widget_state,
            label_visibility="collapsed",
        )
    st.markdown('<div class="navigation-rule"></div>', unsafe_allow_html=True)
    return st.session_state["primary_navigation"]


def render_landing_page():
    hero_copy, hero_art = st.columns([1.05, 0.95])
    with hero_copy:
        st.markdown(
            """
            <div class="hero-copy">
              <p class="eyebrow">SEQUENCE SCIENCE, BUILT TO SCALE</p>
              <h1>Decode DNA.<br/>Discover connections.</h1>
              <p class="hero-description">
                Explore genetic similarities through a research-focused
                alignment workflow, starting with a tested C++ sequential
                engine and growing toward parallel computing.
              </p>
            </div>
            """,
            unsafe_allow_html=True,
        )
        action_column, secondary_column = st.columns(2)
        with action_column:
            st.button(
                "Start Exploring",
                type="primary",
                use_container_width=True,
                on_click=navigate_to_page,
                args=("Pairwise Alignment",),
                key="landing_start_exploring",
            )
        with secondary_column:
            st.button(
                "Explore Datasets",
                use_container_width=True,
                on_click=navigate_to_page,
                args=("Dataset Library",),
                key="landing_explore_datasets",
            )
    with hero_art:
        image_uri = _image_data_uri(HERO_IMAGE_PATH)
        st.markdown(
            f"""
            <div class="hero-art-panel">
              <img src="{image_uri}" alt="Illustration of a DNA helix and
              sequence-comparison matrix"/>
              <p class="art-caption">A visual guide to sequence comparison</p>
            </div>
            """,
            unsafe_allow_html=True,
        )

    st.markdown(
        """
        <div class="landing-intro">
          <p class="eyebrow">A CLEAR VIEW OF SEQUENCE SIMILARITY</p>
          <h2>From biological sequence to computational insight.</h2>
          <p>
            GenomeAlign compares DNA sequences with local alignment. Its
            current release provides a real, measured sequential baseline;
            reference-library search and parallel engines are planned work,
            not simulated features.
          </p>
        </div>
        """,
        unsafe_allow_html=True,
    )

    feature_columns = st.columns(3)
    feature_cards = (
        (
            "01 / Pairwise alignment",
            "Compare a reference and query with the C++17 Smith–Waterman engine. "
            "Inspect the alignment, scoring matrix, traceback, and measured runtime.",
            "Available now",
        ),
        (
            "02 / Reference search",
            "Search one query against a curated biological reference library. "
            "The verified dataset and search workflow are planned for Stage B.",
            "Planned · Stage B",
        ),
        (
            "03 / Parallel computing",
            "Build from the sequential baseline toward OpenMP shared-memory "
            "computation. OpenMP, MPI, and Hybrid are not available yet.",
            "Planned · Stage C",
        ),
    )
    for column, (title, description, status) in zip(feature_columns, feature_cards):
        with column:
            with st.container(border=True):
                st.markdown(f"#### {title}")
                st.markdown(description)
                st.markdown(f'<p class="card-status">{status}</p>', unsafe_allow_html=True)

    st.markdown('<div class="section-spacer"></div>', unsafe_allow_html=True)
    status_left, status_right = st.columns([1.1, 0.9])
    with status_left:
        st.markdown(
            """
            <div class="engine-panel">
              <p class="eyebrow">ENGINE AVAILABILITY</p>
              <h3>One honest baseline. A clear path forward.</h3>
              <p>
                Every result currently comes from the sequential C++ engine.
                Parallel timing and speedup values remain blank until those
                engines are implemented and measured.
              </p>
            </div>
            """,
            unsafe_allow_html=True,
        )
    with status_right:
        engine_columns = st.columns(2)
        for column, engine, status in (
            (engine_columns[0], "Sequential", "Ready"),
            (engine_columns[1], "OpenMP", "Planned"),
            (engine_columns[0], "MPI", "Planned"),
            (engine_columns[1], "Hybrid", "Planned"),
        ):
            with column:
                st.markdown(
                    f'<div class="engine-status"><span>{engine}</span>'
                    f'<strong>{status}</strong></div>',
                    unsafe_allow_html=True,
                )

    st.markdown(
        """
        <div class="data-note">
          <strong>Data integrity</strong>
          <span>
            This checkout does not include verified NCBI reference records.
            Stage B will add genuine datasets; illustrative artwork and
            generated sequences are not presented as biological records.
          </span>
        </div>
        """,
        unsafe_allow_html=True,
    )


def render_stage_placeholder(title, description, stage):
    st.markdown(
        f"""
        <div class="page-heading">
          <p class="eyebrow">GENOMEALIGN STUDIO · DEVELOPMENT ROADMAP</p>
          <h1>{title}</h1>
          <p>{description}</p>
        </div>
        """,
        unsafe_allow_html=True,
    )
    with st.container(border=True):
        st.markdown(f"### Planned in Stage {stage}")
        if title == "Reference Search":
            st.markdown(
                "Reference-library search is not implemented yet. This checkout "
                "contains no verified NCBI reference records, so there are no "
                "ranked biological search results to show."
            )
        else:
            st.markdown(
                "The dataset browser, NCBI record import, and custom reference "
                "library loading are not implemented yet. No biological records "
                "are being represented as available."
            )
        st.button(
            "Open pairwise alignment",
            type="primary",
            on_click=navigate_to_page,
            args=("Pairwise Alignment",),
            key=f"{title.lower().replace(' ', '_')}_open_pairwise",
        )
