import html

import plotly.graph_objects as go

from backend.validation import MAX_MATRIX_EXPORT_CELLS


BASE_COLORS = {
    "A": "#5eead4",
    "C": "#818cf8",
    "G": "#67e8f9",
    "T": "#fbbf24",
    "N": "#a7b3c5",
}
MAX_ALIGNMENT_DISPLAY_COLUMNS = 10_000


def nucleotide_counts(sequence):
    return {base: sequence.count(base) for base in "ACGTN"}


def gc_content_percent(sequence):
    canonical_count = sum(sequence.count(base) for base in "ACGT")
    if canonical_count == 0:
        return None
    gc_count = sequence.count("G") + sequence.count("C")
    return 100.0 * gc_count / canonical_count


def summarize_alignment(aligned_sequence1, aligned_sequence2):
    if len(aligned_sequence1) != len(aligned_sequence2):
        raise ValueError("Aligned sequences must have the same number of columns.")

    matches = 0
    mismatches = 0
    gaps = 0
    for base1, base2 in zip(aligned_sequence1, aligned_sequence2):
        if base1 == "-" or base2 == "-":
            gaps += 1
        elif base1 == base2:
            matches += 1
        else:
            mismatches += 1
    return {
        "alignment_length": len(aligned_sequence1),
        "matches": matches,
        "mismatches": mismatches,
        "gaps": gaps,
    }


def color_alignment_html(aligned_sequence1, aligned_sequence2):
    displayed_length = min(
        len(aligned_sequence1), MAX_ALIGNMENT_DISPLAY_COLUMNS
    )
    rows = []
    for label, sequence in (
        ("Reference", aligned_sequence1),
        ("Query", aligned_sequence2),
    ):
        bases = []
        for base1, base2 in zip(
            aligned_sequence1[:displayed_length],
            aligned_sequence2[:displayed_length],
        ):
            if base1 == "-" or base2 == "-":
                css_class = "alignment-gap"
            elif base1 == base2:
                css_class = "alignment-match"
            else:
                css_class = "alignment-mismatch"
            base = base1 if label == "Reference" else base2
            bases.append(
                f'<span class="{css_class}">{html.escape(base)}</span>'
            )
        rows.append(
            '<div class="alignment-row">'
            f'<span class="alignment-label">{label}</span>'
            f'<code>{"".join(bases)}</code>'
            "</div>"
        )
    return '<div class="alignment-view">' + "".join(rows) + "</div>"


def base_composition_figure(reference, query):
    bases = list("ACGTN")
    reference_counts = nucleotide_counts(reference)
    query_counts = nucleotide_counts(query)
    figure = go.Figure()
    figure.add_trace(
        go.Bar(
            name="Reference",
            x=bases,
            y=[reference_counts[base] for base in bases],
            marker_color="#5eead4",
        )
    )
    figure.add_trace(
        go.Bar(
            name="Query",
            x=bases,
            y=[query_counts[base] for base in bases],
            marker_color="#818cf8",
        )
    )
    figure.update_layout(
        barmode="group",
        title="Nucleotide composition",
        xaxis_title="Nucleotide",
        yaxis_title="Count",
        height=330,
        margin=dict(l=20, r=20, t=55, b=35),
        legend=dict(orientation="h", y=1.12),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(color="#dce7f3"),
    )
    return figure


def scoring_matrix_figure(result):
    matrix = result.get("scoring_matrix")
    if not isinstance(matrix, list) or not matrix:
        raise ValueError("The engine did not return a scoring matrix.")
    rows = len(matrix)
    columns = len(matrix[0])
    if rows * columns > MAX_MATRIX_EXPORT_CELLS:
        raise ValueError("The scoring matrix exceeds the visualization limit.")
    if any(len(row) != columns for row in matrix):
        raise ValueError("The scoring matrix is not rectangular.")

    figure = go.Figure(
        go.Heatmap(
            z=matrix,
            x=list(range(columns)),
            y=list(range(rows)),
            colorscale=[
                [0.0, "#10223a"],
                [0.45, "#155e75"],
                [1.0, "#5eead4"],
            ],
            colorbar=dict(title="Score"),
            hovertemplate="H(%{y}, %{x}) = %{z}<extra></extra>",
        )
    )
    path = result.get("traceback_path", [])
    if path:
        figure.add_trace(
            go.Scatter(
                x=[cell[1] for cell in path],
                y=[cell[0] for cell in path],
                mode="lines+markers",
                name="Optimal traceback",
                line=dict(color="#fbbf24", width=3),
                marker=dict(size=7, color="#fbbf24"),
                hovertemplate="Traceback H(%{y}, %{x})<extra></extra>",
            )
        )
    figure.update_layout(
        title="C++ Smith–Waterman scoring matrix",
        xaxis_title="Query prefix index (0-based)",
        yaxis_title="Reference prefix index (0-based)",
        yaxis=dict(autorange="reversed"),
        height=620,
        margin=dict(l=30, r=30, t=60, b=45),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(color="#dce7f3"),
    )
    return figure


def runtime_history_figure(history):
    ordered_history = list(reversed(history))
    figure = go.Figure(
        go.Scatter(
            x=[f"Run {index}" for index in range(1, len(ordered_history) + 1)],
            y=[run["Runtime (ms)"] for run in ordered_history],
            mode="lines+markers",
            marker=dict(color="#5eead4", size=9),
            line=dict(color="#5eead4", width=2),
            hovertemplate="%{x}: %{y:.6f} ms<extra></extra>",
            name="Sequential runtime",
        )
    )
    figure.update_layout(
        title="Actual sequential runtime per session run",
        xaxis_title="Successful run",
        yaxis_title="Engine runtime (ms)",
        height=330,
        margin=dict(l=25, r=20, t=55, b=40),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(color="#dce7f3"),
    )
    return figure


def wavefront_figure(size, current_diagonal):
    states = []
    labels = []
    for row in range(1, size + 1):
        state_row = []
        label_row = []
        for column in range(1, size + 1):
            diagonal = row + column
            if diagonal < current_diagonal:
                state_row.append(0)
            elif diagonal == current_diagonal:
                state_row.append(1)
            else:
                state_row.append(2)
            label_row.append(f"H({row},{column})")
        states.append(state_row)
        labels.append(label_row)

    figure = go.Figure(
        go.Heatmap(
            z=states,
            x=list(range(1, size + 1)),
            y=list(range(1, size + 1)),
            text=labels,
            texttemplate="%{text}",
            colorscale=[
                [0.0, "#1a2a40"],
                [0.333, "#1a2a40"],
                [0.334, "#0b756f"],
                [0.666, "#0b756f"],
                [0.667, "#30405a"],
                [1.0, "#30405a"],
            ],
            zmin=0,
            zmax=2,
            showscale=False,
            hovertemplate="%{text}<extra></extra>",
        )
    )
    figure.update_layout(
        title=f"Conceptual wavefront — anti-diagonal {current_diagonal}",
        xaxis_title="Column j",
        yaxis_title="Row i",
        yaxis=dict(autorange="reversed"),
        height=470,
        margin=dict(l=20, r=20, t=55, b=40),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(color="#dce7f3"),
    )
    return figure
