import json
import subprocess
from pathlib import Path

import streamlit as st


PROJECT_ROOT = Path(__file__).resolve().parents[1]
ENGINE_PATH = PROJECT_ROOT / "build" / "genome_align"
MAX_SEQUENCE_LENGTH = 100_000
MAX_MATRIX_CELLS = 2_000_000
MAX_FASTA_FILE_BYTES = 1_000_000
ENGINE_TIMEOUT_SECONDS = 30


class InputError(ValueError):
    """Raised when a sequence or FASTA upload is invalid."""


class EngineError(RuntimeError):
    """Raised when the C++ executable cannot return a valid alignment."""


def normalize_sequence(sequence, label="DNA sequence"):
    if not isinstance(sequence, str):
        raise InputError(f"{label} must be text.")
    if len(sequence) > MAX_SEQUENCE_LENGTH * 2:
        raise InputError(
            f"{label} is too large. The input limit is "
            f"{MAX_SEQUENCE_LENGTH:,} bases."
        )

    normalized = "".join(sequence.split()).upper()
    if not normalized:
        raise InputError(f"{label} must not be empty.")
    if len(normalized) > MAX_SEQUENCE_LENGTH:
        raise InputError(
            f"{label} is too long. The input limit is "
            f"{MAX_SEQUENCE_LENGTH:,} bases."
        )

    invalid_bases = sorted(set(normalized) - set("ACGTN"))
    if invalid_bases:
        invalid_text = ", ".join(repr(base) for base in invalid_bases)
        raise InputError(
            f"{label} contains invalid character(s): {invalid_text}. "
            "Use only A, C, G, T, or N."
        )
    return normalized


def parse_fasta_bytes(contents, filename="FASTA file"):
    if len(contents) > MAX_FASTA_FILE_BYTES:
        raise InputError(
            f"{filename} exceeds the {MAX_FASTA_FILE_BYTES:,}-byte upload limit."
        )

    try:
        text = contents.decode("utf-8-sig")
    except UnicodeDecodeError as error:
        raise InputError(f"{filename} must be a UTF-8 FASTA file.") from error

    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">"):
        raise InputError(f"{filename} must start with a FASTA header beginning with '>'.")
    if not lines[0][1:].strip():
        raise InputError(f"{filename} has an empty FASTA header.")
    if any(line.startswith(">") for line in lines[1:]):
        raise InputError(
            f"{filename} must contain exactly one FASTA record per sequence upload."
        )
    if len(lines) == 1:
        raise InputError(f"{filename} contains a header but no sequence.")

    return normalize_sequence("".join(lines[1:]), filename)


def get_sequence(manual_sequence, uploaded_file, label):
    if uploaded_file is None:
        return normalize_sequence(manual_sequence, label)

    if uploaded_file.size > MAX_FASTA_FILE_BYTES:
        raise InputError(
            f"{uploaded_file.name} exceeds the "
            f"{MAX_FASTA_FILE_BYTES:,}-byte upload limit."
        )
    return parse_fasta_bytes(uploaded_file.getvalue(), uploaded_file.name)


def validate_matrix_size(sequence1, sequence2):
    cell_count = (len(sequence1) + 1) * (len(sequence2) + 1)
    if cell_count > MAX_MATRIX_CELLS:
        raise InputError(
            "These sequences would require "
            f"{cell_count:,} scoring-matrix cells. The dashboard limit is "
            f"{MAX_MATRIX_CELLS:,}; use shorter sequences."
        )


def run_cpp_alignment(sequence1, sequence2, match_score, mismatch_penalty,
                      gap_penalty, executable=ENGINE_PATH):
    if not executable.is_file():
        raise EngineError(
            f"C++ engine not found at {executable}. From the repository root, "
            "build it with: make"
        )

    command = [
        str(executable),
        "--seq1",
        sequence1,
        "--seq2",
        sequence2,
        "--match",
        str(match_score),
        "--mismatch",
        str(mismatch_penalty),
        "--gap",
        str(gap_penalty),
    ]

    try:
        completed = subprocess.run(
            command,
            cwd=PROJECT_ROOT,
            capture_output=True,
            text=True,
            check=True,
            timeout=ENGINE_TIMEOUT_SECONDS,
        )
    except subprocess.TimeoutExpired as error:
        raise EngineError(
            f"Alignment exceeded the {ENGINE_TIMEOUT_SECONDS}-second time limit. "
            "Try shorter sequences."
        ) from error
    except subprocess.CalledProcessError as error:
        details = (error.stderr or "").strip()
        if details:
            raise EngineError(f"The C++ engine rejected the request: {details}") from error
        raise EngineError(
            f"The C++ engine exited with status {error.returncode}."
        ) from error
    except OSError as error:
        raise EngineError(f"Could not start the C++ engine: {error}") from error

    try:
        result = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        raise EngineError("The C++ engine returned invalid JSON.") from error

    required_fields = {
        "score",
        "aligned_sequence1",
        "aligned_sequence2",
        "identity_percent",
        "computation_time_ms",
    }
    if not isinstance(result, dict) or not required_fields.issubset(result):
        raise EngineError("The C++ engine JSON is missing required result fields.")
    if (
        not isinstance(result["aligned_sequence1"], str)
        or not isinstance(result["aligned_sequence2"], str)
        or len(result["aligned_sequence1"]) != len(result["aligned_sequence2"])
    ):
        raise EngineError("The C++ engine returned an invalid alignment.")
    if (
        not isinstance(result["score"], int)
        or not isinstance(result["identity_percent"], (int, float))
        or not isinstance(result["computation_time_ms"], (int, float))
    ):
        raise EngineError("The C++ engine returned invalid numeric result fields.")
    return result


def render_execution_mode():
    st.markdown("**Execution mode**")
    st.markdown(
        """
        <select class="genomealign-mode" aria-label="Execution mode">
          <option selected>Sequential</option>
          <option disabled>OpenMP — not implemented</option>
          <option disabled>MPI — not implemented</option>
          <option disabled>Hybrid — not implemented</option>
        </select>
        """,
        unsafe_allow_html=True,
    )
    st.caption("Parallel modes will be enabled in later project phases.")


def render_styles():
    st.markdown(
        """
        <style>
        :root {
            --ga-navy: #14283f;
            --ga-teal: #0b817a;
            --ga-teal-light: #dff3ef;
            --ga-ink: #203247;
            --ga-muted: #607184;
            --ga-canvas: #f3f6f8;
        }
        .stApp { background: var(--ga-canvas); color: var(--ga-ink); }
        [data-testid="stSidebar"] { background: var(--ga-navy); }
        [data-testid="stSidebar"] * { color: #eef5f7; }
        [data-testid="stSidebar"] [data-testid="stNumberInput"] input {
            color: var(--ga-ink) !important;
            background: #ffffff !important;
        }
        h1, h2, h3 { color: var(--ga-navy); }
        .genomealign-mode {
            box-sizing: border-box;
            width: 100%;
            padding: 0.65rem 0.75rem;
            border: 1px solid #b8c5ce;
            border-radius: 0.5rem;
            background: #ffffff;
            color: var(--ga-ink);
            font-size: 1rem;
        }
        .stButton > button[kind="primary"] {
            background: var(--ga-teal);
            border-color: var(--ga-teal);
        }
        [data-testid="stMetric"] {
            padding: 1rem;
            border: 1px solid #dce4e9;
            border-radius: 0.75rem;
            background: #ffffff;
        }
        </style>
        """,
        unsafe_allow_html=True,
    )


def render_results(result):
    st.subheader("Alignment results")
    score_column, identity_column, time_column = st.columns(3)
    score_column.metric("Optimal local score", result["score"])
    identity_column.metric("Percentage identity", f'{result["identity_percent"]:.2f}%')
    time_column.metric("Engine computation time", f'{result["computation_time_ms"]:.6f} ms')

    st.markdown("**Aligned sequences**")
    st.code(
        f'Sequence 1  {result["aligned_sequence1"]}\n'
        f'Sequence 2  {result["aligned_sequence2"]}',
        language=None,
    )

    st.download_button(
        "Download alignment JSON",
        data=json.dumps(result, indent=2),
        file_name="genomealign-alignment.json",
        mime="application/json",
        use_container_width=True,
    )

    st.subheader("Scoring matrix")
    st.info(
        "The current C++ JSON output does not include the dynamic-programming "
        "matrix. A genuine heatmap is not available yet; the dashboard does "
        "not reconstruct or estimate matrix values in Python."
    )

    st.subheader("Performance comparison")
    st.caption(
        "Sequential time is from this run only. Speedup and efficiency require "
        "implemented parallel modes and repeatable benchmark measurements."
    )
    st.table(
        [
            {
                "Mode": "Sequential",
                "Runtime (ms)": result["computation_time_ms"],
                "Status": "Measured for this run",
            },
            {"Mode": "OpenMP", "Runtime (ms)": None, "Status": "Not implemented"},
            {"Mode": "MPI", "Runtime (ms)": None, "Status": "Not implemented"},
            {"Mode": "Hybrid", "Runtime (ms)": None, "Status": "Not implemented"},
        ]
    )


def main():
    st.set_page_config(
        page_title="GenomeAlign",
        page_icon="🧬",
        layout="wide",
        initial_sidebar_state="expanded",
    )
    render_styles()

    st.title("GenomeAlign")
    st.markdown(
        "### Local DNA sequence alignment\n"
        "Compare two DNA sequences with the C++17 Smith–Waterman engine."
    )

    with st.sidebar:
        st.header("Run configuration")
        render_execution_mode()
        st.divider()
        st.markdown("**Scoring parameters**")
        match_score = st.number_input(
            "Match score",
            min_value=1,
            max_value=100,
            value=2,
            step=1,
            help="Positive reward for matching bases.",
        )
        mismatch_penalty = st.number_input(
            "Mismatch penalty",
            min_value=-100,
            max_value=0,
            value=-1,
            step=1,
            help="Non-positive score applied when bases differ.",
        )
        gap_penalty = st.number_input(
            "Gap penalty",
            min_value=-100,
            max_value=0,
            value=-2,
            step=1,
            help="Non-positive score applied for an insertion or deletion.",
        )

    st.subheader("Input sequences")
    st.caption(
        "Enter A, C, G, T, or N. FASTA uploads must contain exactly one record "
        "per sequence. Uploads take precedence over manual text."
    )
    sequence_column1, sequence_column2 = st.columns(2)
    with sequence_column1:
        manual_sequence1 = st.text_area(
            "Sequence 1",
            value="TTACGTAA",
            height=150,
            key="manual_sequence1",
        )
        upload1 = st.file_uploader(
            "Upload FASTA for sequence 1",
            type=["fa", "fasta", "fna", "txt"],
            key="fasta_sequence1",
        )
    with sequence_column2:
        manual_sequence2 = st.text_area(
            "Sequence 2",
            value="GGACGTCC",
            height=150,
            key="manual_sequence2",
        )
        upload2 = st.file_uploader(
            "Upload FASTA for sequence 2",
            type=["fa", "fasta", "fna", "txt"],
            key="fasta_sequence2",
        )

    st.caption(
        f"Limits: {MAX_SEQUENCE_LENGTH:,} bases per sequence, "
        f"{MAX_MATRIX_CELLS:,} scoring-matrix cells, "
        f"{MAX_FASTA_FILE_BYTES:,} bytes per FASTA upload, "
        f"{ENGINE_TIMEOUT_SECONDS} seconds per run."
    )
    run_clicked = st.button(
        "Run Alignment",
        type="primary",
        icon="🧬",
        use_container_width=True,
    )

    if run_clicked:
        st.session_state.pop("alignment_result", None)
        st.session_state.pop("alignment_error", None)
        try:
            sequence1 = get_sequence(manual_sequence1, upload1, "Sequence 1")
            sequence2 = get_sequence(manual_sequence2, upload2, "Sequence 2")
            validate_matrix_size(sequence1, sequence2)
            st.session_state["alignment_result"] = run_cpp_alignment(
                sequence1,
                sequence2,
                match_score,
                mismatch_penalty,
                gap_penalty,
            )
        except (InputError, EngineError) as error:
            st.session_state["alignment_error"] = str(error)

    if "alignment_error" in st.session_state:
        st.error(st.session_state["alignment_error"])
    if "alignment_result" in st.session_state:
        render_results(st.session_state["alignment_result"])


if __name__ == "__main__":
    main()
