import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import streamlit as st

APP_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = APP_DIR.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from backend.components import (
    PERSISTED_WIDGET_VALUES,
    render_landing_page,
    render_navigation,
    render_stage_placeholder,
)
from backend.engine import (
    ENGINE_PATH,
    ENGINE_TIMEOUT_SECONDS,
    EngineError,
    run_cpp_alignment,
)
from backend.validation import (
    MAX_FASTA_FILE_BYTES,
    MAX_MATRIX_CELLS,
    MAX_MATRIX_EXPORT_CELLS,
    MAX_SEQUENCE_LENGTH,
    MAX_SYNTHETIC_SEQUENCE_LENGTH,
    InputError,
    generate_synthetic_sequences,
    get_sequence,
    load_fasta_file,
    validate_matrix_size,
)
from backend.visualizations import (
    base_composition_figure,
    color_alignment_html,
    gc_content_percent,
    nucleotide_counts,
    runtime_history_figure,
    scoring_matrix_figure,
    summarize_alignment,
    wavefront_figure,
)


SAMPLE_REFERENCE = PROJECT_ROOT / "data" / "sample_reference.fasta"
SAMPLE_QUERY = PROJECT_ROOT / "data" / "sample_query.fasta"
EXECUTION_MODES = ("Sequential", "OpenMP", "MPI", "Hybrid")
MAX_HISTORY_ENTRIES = 30


def initialize_page_state():
    for widget_key, saved_key, default in PERSISTED_WIDGET_VALUES:
        if saved_key not in st.session_state:
            st.session_state[saved_key] = default
        if widget_key not in st.session_state:
            st.session_state[widget_key] = st.session_state[saved_key]

    st.session_state.setdefault("run_history", [])


def restore_page_widget_values():
    for widget_key, saved_key, default in PERSISTED_WIDGET_VALUES:
        if saved_key not in st.session_state:
            st.session_state[saved_key] = default
        st.session_state[widget_key] = st.session_state[saved_key]


def input_signature(reference, query, scoring, mode, include_matrix):
    payload = {
        "reference": reference,
        "query": query,
        "scoring": scoring,
        "mode": mode,
        "include_matrix": include_matrix,
    }
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def read_stylesheet():
    return (APP_DIR / "styles.css").read_text(encoding="utf-8")


def format_execution_mode(mode):
    if mode == "Sequential":
        return "Sequential · available"
    return f"{mode} · unavailable"


def record_successful_run(result, inputs):
    history = st.session_state.setdefault("run_history", [])
    history.insert(
        0,
        {
            "Run time (UTC)": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S"),
            "Mode": inputs["mode"],
            "Reference bases": len(inputs["reference"]),
            "Query bases": len(inputs["query"]),
            "Score": result["score"],
            "Runtime (ms)": result["computation_time_ms"],
        },
    )
    del history[MAX_HISTORY_ENTRIES:]


def format_plain_text_result(result, inputs, stats):
    return "\n".join(
        [
            "GenomeAlign Studio — Smith–Waterman local alignment",
            f"Execution mode: {inputs['mode']}",
            f"Score: {result['score']}",
            f"Identity: {result['identity_percent']:.6f}%",
            f"Alignment length: {stats['alignment_length']}",
            f"Matches: {stats['matches']}",
            f"Mismatches: {stats['mismatches']}",
            f"Gap columns: {stats['gaps']}",
            f"Engine runtime: {result['computation_time_ms']:.6f} ms",
            (
                "Reference coordinates (0-based, half-open): "
                f"[{result['start1']}, {result['end1']})"
            ),
            (
                "Query coordinates (0-based, half-open): "
                f"[{result['start2']}, {result['end2']})"
            ),
            "",
            f"Reference  {result['aligned_sequence1']}",
            f"Query      {result['aligned_sequence2']}",
            "",
            "N is treated literally by the engine: N-N is a match; N versus a "
            "canonical base is a mismatch.",
        ]
    )


def show_current_result(result, inputs):
    st.subheader("Alignment summary")
    alignment_stats = summarize_alignment(
        result["aligned_sequence1"], result["aligned_sequence2"]
    )

    metrics_row1 = st.columns(4)
    metrics_row1[0].metric("Optimal score", result["score"])
    metrics_row1[1].metric("Identity", f'{result["identity_percent"]:.2f}%')
    metrics_row1[2].metric(
        "Engine runtime", f'{result["computation_time_ms"]:.6f} ms'
    )
    metrics_row1[3].metric("Alignment length", alignment_stats["alignment_length"])

    metrics_row2 = st.columns(3)
    metrics_row2[0].metric("Matches", alignment_stats["matches"])
    metrics_row2[1].metric("Mismatches", alignment_stats["mismatches"])
    metrics_row2[2].metric("Gap columns", alignment_stats["gaps"])

    st.caption(
        "Coordinates use zero-based, half-open ranges: the start is included "
        "and the end is excluded."
    )
    st.caption(
        f"Reference [{result['start1']}, {result['end1']}) · "
        f"Query [{result['start2']}, {result['end2']})"
    )

    st.markdown("**Color-coded alignment**")
    st.markdown(
        '<div class="legend-row">'
        '<span class="legend-match">Match</span>'
        '<span class="legend-mismatch">Mismatch</span>'
        '<span class="legend-gap">Gap</span>'
        "</div>",
        unsafe_allow_html=True,
    )
    st.markdown(
        color_alignment_html(
            result["aligned_sequence1"], result["aligned_sequence2"]
        ),
        unsafe_allow_html=True,
    )
    if alignment_stats["alignment_length"] > 10_000:
        st.caption(
            "The on-screen alignment is shortened for readability; downloads "
            "contain the complete alignment."
        )

    reference_gc = gc_content_percent(inputs["reference"])
    query_gc = gc_content_percent(inputs["query"])
    gc_columns = st.columns(2)
    gc_columns[0].metric(
        "Reference GC content",
        "N/A" if reference_gc is None else f"{reference_gc:.2f}%",
    )
    gc_columns[1].metric(
        "Query GC content",
        "N/A" if query_gc is None else f"{query_gc:.2f}%",
    )
    st.caption(
        "GC content is calculated from A/C/G/T bases only; ambiguous N bases "
        "are excluded from the denominator."
    )
    st.plotly_chart(
        base_composition_figure(inputs["reference"], inputs["query"]),
        use_container_width=True,
        config={"displaylogo": False, "responsive": True},
    )
    st.info(
        "The engine treats N as a literal symbol: N aligned with N receives "
        "the match score and counts as identical; N aligned with A, C, G, or T "
        "receives the mismatch score."
    )

    json_column, text_column = st.columns(2)
    with json_column:
        st.download_button(
            "Download JSON result",
            data=json.dumps(result, indent=2),
            file_name="genomealign-result.json",
            mime="application/json",
            use_container_width=True,
            key="download_json_result",
        )
    with text_column:
        st.download_button(
            "Download plain-text alignment",
            data=format_plain_text_result(result, inputs, alignment_stats),
            file_name="genomealign-alignment.txt",
            mime="text/plain",
            use_container_width=True,
            key="download_text_result",
        )


def render_matrix_explorer(result, is_current):
    st.header("Scoring matrix explorer")
    if not is_current:
        st.info("Run the current inputs to see their scoring matrix.")
        return
    if "scoring_matrix" not in result:
        st.info(
            "Matrix export was not requested or this input exceeds the "
            f"{MAX_MATRIX_EXPORT_CELLS:,}-cell visualization limit."
        )
        return

    cell_count = len(result["scoring_matrix"]) * len(result["scoring_matrix"][0])
    st.caption(
        f"Showing {cell_count:,} scoring cells exported by the C++ engine. "
        "The highlighted route is its recorded optimal traceback."
    )
    st.plotly_chart(
        scoring_matrix_figure(result),
        use_container_width=True,
        config={"displaylogo": False, "responsive": True},
    )


def render_performance_lab(history):
    st.header("Performance laboratory")
    latest_runtime = history[0]["Runtime (ms)"] if history else None
    if latest_runtime is not None:
        st.metric(
            "Most recent measured sequential runtime",
            f"{latest_runtime:.6f} ms",
        )
    else:
        st.info("Run a valid alignment to record an actual sequential runtime.")

    st.table(
        [
            {
                "Mode": "Sequential",
                "Runtime (ms)": latest_runtime,
                "Availability": "Implemented",
            },
            {"Mode": "OpenMP", "Runtime (ms)": None, "Availability": "Not implemented"},
            {"Mode": "MPI", "Runtime (ms)": None, "Availability": "Not implemented"},
            {"Mode": "Hybrid", "Runtime (ms)": None, "Availability": "Not implemented"},
        ]
    )
    st.caption(
        "Unavailable modes have no measurements. Speedup and efficiency are "
        "not reported until parallel engines and repeatable benchmarks exist."
    )

    st.subheader("Successful runs in this session")
    if not history:
        st.info("No completed runs have been recorded in this session.")
        return
    st.dataframe(history, hide_index=True, use_container_width=True)
    st.plotly_chart(
        runtime_history_figure(history),
        use_container_width=True,
        config={"displaylogo": False, "responsive": True},
    )
    st.caption(
        "Each plotted point is an actual C++ runtime from this browser session; "
        "the chart does not calculate speedup."
    )


def render_architecture():
    st.header("Architecture and learning")
    st.markdown(
        """
        **Data flow:** sequence editor or FASTA upload → Python input validation
        → safe argument-list subprocess call → C++17 engine → JSON result →
        dashboard metrics, plots, and downloads.

        The Python layer validates and presents data; it does not calculate
        Smith–Waterman scores. The C++ engine remains the source of alignment,
        traceback, matrix, and runtime results.
        """
    )
    st.subheader("How the execution modes differ")
    st.markdown(
        """
        - **Sequential:** one CPU thread fills cells in dependency order. This
          is the implemented correctness and timing baseline.
        - **OpenMP:** threads on one machine can calculate independent cells
          from the same anti-diagonal at once, then synchronize before the next
          wavefront.
        - **MPI:** separate processes use private memory and exchange the
          boundary values needed by dependent matrix tiles.
        - **Hybrid:** MPI distributes work among processes while OpenMP threads
          cooperate inside each process.
        """
    )

    st.subheader("Anti-diagonal wavefront concept")
    st.info(
        "Conceptual simulation only. It illustrates the dependency pattern; "
        "it does not launch OpenMP threads or execute a parallel alignment."
    )
    grid_size = st.slider("Cells per dimension", 3, 10, 6, key="wavefront_grid_size")
    current_diagonal = st.slider(
        "Current anti-diagonal",
        min_value=2,
        max_value=2 * grid_size,
        value=2,
        key=f"wavefront_diagonal_{grid_size}",
    )
    st.plotly_chart(
        wavefront_figure(grid_size, current_diagonal),
        use_container_width=True,
        config={"displaylogo": False, "responsive": True},
    )
    st.caption(
        "For cell H(i,j), its upper and left neighbors lie on the previous "
        "anti-diagonal and its upper-left neighbor lies two anti-diagonals back. "
        "Cells on one anti-diagonal can therefore be evaluated independently."
    )


def render_user_guide():
    st.header("User guide")
    st.subheader("DNA alphabet")
    st.markdown(
        """
        Use **A**, **C**, **G**, and **T** for the four standard DNA bases.
        **N** represents an unknown or ambiguous base. Input is case-insensitive
        and whitespace is ignored. In this engine, N is compared literally:
        N–N is a match; N against a canonical base is a mismatch. GC content
        excludes N from its denominator.
        """
    )
    st.subheader("Scoring parameters")
    st.markdown(
        """
        - **Match score:** positive reward when two aligned symbols are equal.
        - **Mismatch penalty:** non-positive score when the symbols differ.
        - **Gap penalty:** non-positive score for an insertion or deletion.

        Smith–Waterman finds the best local region, not necessarily an alignment
        spanning both complete sequences. A zero in the scoring recurrence
        allows a local alignment to restart.
        """
    )
    st.subheader("FASTA format")
    st.code(">sample_reference\nTTACGTAA\n", language="text")
    st.markdown(
        "Each upload must contain one FASTA record: a header beginning with "
        "`>` followed by one or more sequence lines. The bundled sample files "
        "are loaded by **Load sample sequences** in the Workspace."
    )
    st.subheader("Current limits")
    st.markdown(
        f"""
        - Dashboard: at most {MAX_SEQUENCE_LENGTH:,} bases per sequence and
          {MAX_MATRIX_CELLS:,} scoring-matrix cells.
        - FASTA upload: at most {MAX_FASTA_FILE_BYTES:,} bytes per file.
        - Engine timeout: {ENGINE_TIMEOUT_SECONDS} seconds per run.
        - Matrix heatmap: optional C++ export capped at
          {MAX_MATRIX_EXPORT_CELLS:,} cells.
        - OpenMP, MPI, and Hybrid execution are not implemented yet.
        """
    )


def render_pairwise_alignment_page():

    with st.sidebar:
        st.markdown("## Run configuration")
        engine_ready = ENGINE_PATH.is_file()
        if engine_ready:
            st.markdown(
                '<span class="status-pill">Sequential engine ready</span>',
                unsafe_allow_html=True,
            )
        else:
            st.error("C++ executable not found. Build it from the repository root with `make`.")

        execution_mode = st.selectbox(
            "Execution mode",
            options=EXECUTION_MODES,
            index=0,
            format_func=format_execution_mode,
            key="execution_mode",
            help="Parallel choices remain unavailable until their engines are implemented.",
        )
        if execution_mode != "Sequential":
            st.warning(
                f"{execution_mode} is not implemented. Choose Sequential to run an alignment."
            )

        st.markdown("### Scoring")
        match_score = st.number_input(
            "Match score",
            min_value=1,
            max_value=100,
            key="match_score_input",
        )
        mismatch_penalty = st.number_input(
            "Mismatch penalty",
            min_value=-100,
            max_value=0,
            key="mismatch_penalty_input",
        )
        gap_penalty = st.number_input(
            "Gap penalty",
            min_value=-100,
            max_value=0,
            key="gap_penalty_input",
        )

    workspace_tab, explorer_tab, matrix_tab, performance_tab, architecture_tab, guide_tab = (
        st.tabs(
            [
                "Workspace",
                "Alignment explorer",
                "Scoring matrix",
                "Performance lab",
                "Architecture & learning",
                "User guide",
            ]
        )
    )

    with workspace_tab:
        st.header("Workspace")
        st.markdown(
            "Prepare a reference and query sequence, choose scoring, then execute "
            "the available sequential engine."
        )

        reference_column, query_column = st.columns(2)
        with reference_column:
            if st.button("Load sample sequences", use_container_width=True):
                try:
                    st.session_state["reference_sequence_input"] = load_fasta_file(
                        SAMPLE_REFERENCE
                    )
                    st.session_state["query_sequence_input"] = load_fasta_file(
                        SAMPLE_QUERY
                    )
                    st.session_state["saved_reference_sequence"] = st.session_state[
                        "reference_sequence_input"
                    ]
                    st.session_state["saved_query_sequence"] = st.session_state[
                        "query_sequence_input"
                    ]
                    st.session_state["reference_input_source"] = "Manual"
                    st.session_state["query_input_source"] = "Manual"
                    st.session_state["saved_reference_source"] = "Manual"
                    st.session_state["saved_query_source"] = "Manual"
                except InputError as error:
                    st.error(str(error))

        with st.expander("Generate reproducible synthetic DNA"):
            synthetic_length = st.number_input(
                "Length of each sequence",
                min_value=1,
                max_value=MAX_SYNTHETIC_SEQUENCE_LENGTH,
                value=250,
                step=1,
                key="synthetic_length",
            )
            synthetic_seed = st.number_input(
                "Random seed",
                min_value=0,
                max_value=2_147_483_647,
                value=42,
                step=1,
                key="synthetic_seed",
            )
            if st.button("Generate sequences", use_container_width=True):
                try:
                    reference, query = generate_synthetic_sequences(
                        synthetic_length, synthetic_seed
                    )
                    st.session_state["reference_sequence_input"] = reference
                    st.session_state["query_sequence_input"] = query
                    st.session_state["saved_reference_sequence"] = reference
                    st.session_state["saved_query_sequence"] = query
                    st.session_state["reference_input_source"] = "Manual"
                    st.session_state["query_input_source"] = "Manual"
                    st.session_state["saved_reference_source"] = "Manual"
                    st.session_state["saved_query_source"] = "Manual"
                except InputError as error:
                    st.error(str(error))

        reference_column, query_column = st.columns(2)
        with reference_column:
            st.markdown("#### Reference sequence")
            reference_source = st.radio(
                "Reference input source",
                ("Manual", "FASTA upload"),
                horizontal=True,
                key="reference_input_source",
                label_visibility="collapsed",
            )
            reference_upload = None
            if reference_source == "Manual":
                reference_manual = st.text_area(
                    "Reference DNA sequence",
                    key="reference_sequence_input",
                    height=150,
                    help="Enter A, C, G, T, or N. Whitespace is ignored.",
                )
            else:
                reference_upload = st.file_uploader(
                    "Reference FASTA file",
                    type=["fa", "fasta", "fna", "txt"],
                    key="reference_fasta_upload",
                )
                reference_manual = ""

        with query_column:
            st.markdown("#### Query sequence")
            query_source = st.radio(
                "Query input source",
                ("Manual", "FASTA upload"),
                horizontal=True,
                key="query_input_source",
                label_visibility="collapsed",
            )
            query_upload = None
            if query_source == "Manual":
                query_manual = st.text_area(
                    "Query DNA sequence",
                    key="query_sequence_input",
                    height=150,
                    help="Enter A, C, G, T, or N. Whitespace is ignored.",
                )
            else:
                query_upload = st.file_uploader(
                    "Query FASTA file",
                    type=["fa", "fasta", "fna", "txt"],
                    key="query_fasta_upload",
                )
                query_manual = ""

        reference = None
        query = None
        reference_error = None
        query_error = None
        try:
            reference = get_sequence(
                reference_manual, reference_upload, "Reference sequence"
            )
        except InputError as error:
            reference_error = str(error)
        try:
            query = get_sequence(query_manual, query_upload, "Query sequence")
        except InputError as error:
            query_error = str(error)

        input_errors = []
        if reference_error:
            st.error(reference_error)
            input_errors.append(reference_error)
        elif reference is not None:
            counts = nucleotide_counts(reference)
            st.caption(
                "Reference counts · "
                + " · ".join(f"{base}: {counts[base]}" for base in "ACGTN")
            )

        if query_error:
            st.error(query_error)
            input_errors.append(query_error)
        elif query is not None:
            counts = nucleotide_counts(query)
            st.caption(
                "Query counts · "
                + " · ".join(f"{base}: {counts[base]}" for base in "ACGTN")
            )

        matrix_cells = None
        if reference is not None and query is not None:
            try:
                matrix_cells = validate_matrix_size(reference, query)
            except InputError as error:
                st.error(str(error))
                input_errors.append(str(error))

        matrix_export_allowed = (
            matrix_cells is not None and matrix_cells <= MAX_MATRIX_EXPORT_CELLS
        )
        matrix_checkbox = st.checkbox(
            f"Export C++ scoring matrix for heatmap (maximum "
            f"{MAX_MATRIX_EXPORT_CELLS:,} cells)",
            disabled=not matrix_export_allowed,
            key="include_scoring_matrix",
        )
        include_matrix = matrix_checkbox and matrix_export_allowed
        if matrix_cells is not None and not matrix_export_allowed:
            st.caption(
                f"This input uses {matrix_cells:,} cells. The alignment can run, "
                "but matrix export is disabled above the visualization limit."
            )

        valid_inputs = (
            reference is not None
            and query is not None
            and not input_errors
            and matrix_cells is not None
        )
        scoring = {
            "match": match_score,
            "mismatch": mismatch_penalty,
            "gap": gap_penalty,
        }
        signature = (
            input_signature(
                reference, query, scoring, execution_mode, include_matrix
            )
            if valid_inputs
            else None
        )

        run_disabled = (
            not valid_inputs
            or not engine_ready
            or execution_mode != "Sequential"
        )
        run_clicked = st.button(
            "Run Alignment",
            type="primary",
            use_container_width=True,
            disabled=run_disabled,
        )

        if run_clicked and signature is not None:
            st.session_state.pop("alignment_result", None)
            st.session_state.pop("alignment_inputs", None)
            st.session_state.pop("alignment_signature", None)
            st.session_state.pop("alignment_error", None)
            st.session_state.pop("alignment_error_signature", None)
            try:
                with st.spinner("Running the sequential C++ engine…"):
                    result = run_cpp_alignment(
                        reference,
                        query,
                        match_score,
                        mismatch_penalty,
                        gap_penalty,
                        include_matrix=include_matrix,
                    )
                inputs = {
                    "reference": reference,
                    "query": query,
                    "scoring": scoring,
                    "mode": execution_mode,
                    "include_matrix": include_matrix,
                }
                st.session_state["alignment_result"] = result
                st.session_state["alignment_inputs"] = inputs
                st.session_state["alignment_signature"] = signature
                record_successful_run(result, inputs)
                st.success("Alignment completed by the C++ sequential engine.")
            except (EngineError, InputError) as error:
                st.session_state["alignment_error"] = str(error)
                st.session_state["alignment_error_signature"] = signature

        if (
            "alignment_error" in st.session_state
            and st.session_state.get("alignment_error_signature") == signature
        ):
            st.error(st.session_state["alignment_error"])
        st.caption(
            f"Limits: {MAX_SEQUENCE_LENGTH:,} bases per sequence, "
            f"{MAX_MATRIX_CELLS:,} scoring-matrix cells, "
            f"{MAX_FASTA_FILE_BYTES:,} bytes per upload, "
            f"{ENGINE_TIMEOUT_SECONDS} seconds per execution."
        )

    result = st.session_state.get("alignment_result")
    result_inputs = st.session_state.get("alignment_inputs")
    result_signature = st.session_state.get("alignment_signature")
    result_is_current = (
        result is not None
        and signature is not None
        and result_signature == signature
    )

    with explorer_tab:
        st.header("Alignment explorer")
        if result_is_current:
            show_current_result(result, result_inputs)
        elif result is not None:
            st.warning(
                "Inputs or settings changed after this result. The old result is "
                "hidden; execute the current alignment to refresh it."
            )
        elif (
            "alignment_error" in st.session_state
            and st.session_state.get("alignment_error_signature") == signature
        ):
            st.error(st.session_state["alignment_error"])
        else:
            st.info("Run an alignment from the Workspace to explore its results.")

    with matrix_tab:
        render_matrix_explorer(result, result_is_current)

    with performance_tab:
        render_performance_lab(st.session_state.get("run_history", []))

    with architecture_tab:
        render_architecture()

    with guide_tab:
        render_user_guide()


def main():
    st.set_page_config(
        page_title="GenomeAlign Studio",
        page_icon="🧬",
        layout="wide",
        initial_sidebar_state="expanded",
    )
    st.markdown(f"<style>{read_stylesheet()}</style>", unsafe_allow_html=True)
    initialize_page_state()
    active_page = render_navigation()
    previous_page = st.session_state.get("last_rendered_page")
    if active_page == "Pairwise Alignment" and previous_page != active_page:
        restore_page_widget_values()
    st.session_state["last_rendered_page"] = active_page

    if active_page == "Home":
        render_landing_page()
    elif active_page == "Reference Search":
        render_stage_placeholder(
            "Reference Search",
            "Find the closest biological references to an unknown DNA query.",
            "B",
        )
    elif active_page == "Pairwise Alignment":
        render_pairwise_alignment_page()
    elif active_page == "Dataset Library":
        render_stage_placeholder(
            "Dataset Library",
            "Browse and manage real biological reference records.",
            "B",
        )
    elif active_page == "Performance Lab":
        render_performance_lab(st.session_state.get("run_history", []))
    else:
        render_architecture()
        render_user_guide()


if __name__ == "__main__":
    main()
