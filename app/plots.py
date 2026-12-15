"""Plotly figures in the GenomeAlign visual language."""

from __future__ import annotations

import pandas as pd
import plotly.graph_objects as go

FOREST, MOSS, SAGE, IVORY, GOLD = "#142820", "#304B3C", "#C4E6AD", "#F5F3E9", "#B99762"
MODE_NAMES = {"serial": "Sequential", "openmp": "OpenMP", "mpi": "MPI", "hybrid": "Hybrid"}

_PALETTES = {
    "light": dict(
        ink=FOREST, soft="#3D5246", grid="#E4E0D0", plot="#FFFEF8", axis="#CFC9B4", ideal="#9A9580",
        bar=MOSS, hover_bg=FOREST, hover_ink=IVORY, edge=FOREST, gold=GOLD,
        modes={"serial": "#23352B", "openmp": "#3E7C59", "mpi": "#A27C3F", "hybrid": "#A0553F"},
        bases={"A": "#3E7C59", "C": "#A27C3F", "G": "#23352B", "T": "#8DB57A", "N": "#B9B39A"},
        heat=[[0, "#FFFEF8"], [0.25, "#E4F1D6"], [0.5, SAGE], [0.75, "#5E8B6E"], [1, FOREST]]),
    "dark": dict(
        ink=IVORY, soft="#A8BEB0", grid="#243B2F", plot="#122219", axis="#35543F", ideal="#7F9487",
        bar="#8DB57A", hover_bg=SAGE, hover_ink="#0D1713", edge="#0D1713", gold="#CFAE72",
        modes={"serial": "#DCE7D3", "openmp": "#6FBF8C", "mpi": "#D4AE6E", "hybrid": "#E08A6E"},
        bases={"A": "#4E9A6A", "C": "#D4AE6E", "G": "#E6E1CF", "T": "#A9D98C", "N": "#7F9487"},
        heat=[[0, "#122219"], [0.25, "#1F3A2A"], [0.5, "#3E7C59"], [0.75, "#8DB57A"], [1, "#D6EFC4"]]),
}


class _Palette:
    """Colour lookup that follows the theme of the current session."""

    def __getitem__(self, key: str):
        import streamlit as st
        try:
            theme = "dark" if st.session_state.get("ga_theme") == "dark" else "light"
        except Exception:  # outside a Streamlit session (e.g. unit tests)
            theme = "light"
        return _PALETTES[theme][key]


C = _Palette()
FONT = "Manrope, Inter, Segoe UI, sans-serif"


def _layout(fig: go.Figure, height: int = 380, **kwargs) -> go.Figure:
    title = kwargs.pop("title", None)
    layout = dict(
        height=height, paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor=C["plot"],
        font=dict(family=FONT, color=C["ink"], size=13),
        margin=dict(l=12, r=12, t=48, b=12),
        hoverlabel=dict(bgcolor=C["hover_bg"], font=dict(color=C["hover_ink"], family=FONT)),
        legend=dict(orientation="h", yanchor="top", y=-0.2, xanchor="left", x=0,
                    bgcolor="rgba(0,0,0,0)"),
        title=dict(text=title or "", font=dict(size=16, family=FONT, color=C["ink"]), x=0, xanchor="left"),
    )
    layout.update(kwargs)
    if any(getattr(t, "showlegend", None) is not False for t in fig.data) and len(fig.data) > 1:
        layout["margin"] = dict(layout["margin"], b=max(layout["margin"].get("b", 12), 90))
    fig.update_layout(**layout)
    # Streamlit's chart template uses the light theme; set every text colour explicitly.
    fig.update_layout(legend_font_color=C["ink"])
    fig.update_xaxes(title_font_color=C["soft"])
    fig.update_yaxes(title_font_color=C["soft"])
    fig.update_xaxes(gridcolor=C["grid"], zerolinecolor=C["grid"], linecolor=C["axis"],
                     tickfont=dict(color=C["soft"]))
    fig.update_yaxes(gridcolor=C["grid"], zerolinecolor=C["grid"], linecolor=C["axis"],
                     tickfont=dict(color=C["soft"]))
    return fig


def search_scores(results: list[dict]) -> go.Figure:
    labels = [f"#{r['rank']} {r.get('organism') or r['reference_id']}"[:48] for r in results][::-1]
    scores = [r["score"] for r in results][::-1]
    identity = [r["identity_percent"] for r in results][::-1]
    fig = go.Figure(go.Bar(
        x=scores, y=labels, orientation="h", marker=dict(color=C["bar"], line=dict(width=0)),
        customdata=identity,
        hovertemplate="%{y}<br>Score %{x}<br>Identity %{customdata:.1f}%<extra></extra>"))
    fig.update_traces(marker_color=[C["gold"] if i == len(scores) - 1 else C["bar"] for i in range(len(scores))])
    return _layout(fig, height=max(260, 34 * len(results) + 80), title="Alignment score by reference",
                   xaxis_title="Smith–Waterman score")


def rank_load(rank_load_rows: list[dict]) -> go.Figure:
    frame = pd.DataFrame(rank_load_rows)
    fig = go.Figure()
    fig.add_bar(x=[f"Rank {r}" for r in frame["rank"]], y=frame["cells"] / 1e6, name="Cells (millions)",
                marker_color=C["bar"], hovertemplate="%{x}: %{y:.2f} M cells<extra></extra>")
    fig.add_scatter(x=[f"Rank {r}" for r in frame["rank"]], y=frame["compute_ms"], name="Compute time (ms)",
                    yaxis="y2", mode="lines+markers", line=dict(color=C["gold"], width=3),
                    marker=dict(size=9), hovertemplate="%{x}: %{y:.1f} ms<extra></extra>")
    return _layout(fig, height=320, title="Work distribution across MPI ranks",
                   yaxis=dict(title="Cells (millions)"),
                   yaxis2=dict(title="ms", overlaying="y", side="right", showgrid=False))


def composition(compositions: dict[str, dict]) -> go.Figure:
    fig = go.Figure()
    names = list(compositions)
    for base in "ACGTN":
        values = [compositions[n]["counts"][base] / max(1, compositions[n]["length"]) * 100 for n in names]
        if base == "N" and not any(values):
            continue
        fig.add_bar(y=names, x=values, name=base, orientation="h", marker_color=C["bases"][base],
                    hovertemplate=f"{base}: %{{x:.1f}}%<extra></extra>")
    annotations = [dict(x=101, y=n, text=f"GC {compositions[n]['gc_percent']:.1f}%", showarrow=False,
                        xanchor="left", font=dict(color=C["ink"], size=12.5)) for n in names]
    return _layout(fig, height=150 + 56 * len(names), barmode="stack",
                   legend=dict(orientation="h", yanchor="top", y=-0.32, x=0, bgcolor="rgba(0,0,0,0)"),
                   title="Nucleotide composition", annotations=annotations,
                   xaxis=dict(range=[0, 118], ticksuffix="%"),
                   margin=dict(l=12, r=12, t=56, b=12))


def scoring_matrix(matrix: dict, sequence1: str, sequence2: str) -> go.Figure:
    values = matrix["values"]
    path = matrix["traceback_path"]
    x_labels = ["·"] + [f"{b}{i + 1}" for i, b in enumerate(sequence2)]
    y_labels = ["·"] + [f"{b}{i + 1}" for i, b in enumerate(sequence1)]
    fig = go.Figure(go.Heatmap(
        z=values, x=x_labels, y=y_labels,
        colorscale=C["heat"],
        colorbar=dict(title=dict(text="H(i,j)", font=dict(family=FONT)), thickness=12),
        hovertemplate="Seq 1 %{y} × Seq 2 %{x}<br>H = %{z}<extra></extra>", xgap=1, ygap=1))
    if path:
        fig.add_scatter(x=[x_labels[j] for _, j in path], y=[y_labels[i] for i, _ in path],
                        mode="lines+markers", name="Traceback",
                        line=dict(color=C["gold"], width=3), marker=dict(size=9, color=C["gold"],
                                                                     line=dict(color=C["edge"], width=1.5)),
                        hovertemplate="Traceback %{y} × %{x}<extra></extra>")
    small = len(x_labels) <= 40 and len(y_labels) <= 40
    if small:
        fig.update_traces(selector=dict(type="heatmap"), texttemplate="%{z}",
                          textfont=dict(size=10, family="JetBrains Mono"))
    height = min(760, max(380, 18 * len(y_labels) + 140))
    fig = _layout(fig, height=height, title="Scoring matrix with traceback (values computed by the C++ engine)")
    fig.update_yaxes(autorange="reversed", title="Sequence 1", tickfont=dict(family="JetBrains Mono", size=10),
                     showgrid=False)
    fig.update_xaxes(side="top", title=dict(text="Sequence 2", standoff=6), tickfont=dict(family="JetBrains Mono", size=10),
                     showgrid=False)
    fig.update_layout(margin=dict(l=12, r=12, t=130, b=56), legend=dict(y=-0.04),
                      title=dict(y=0.99, yanchor="top", yref="container"))
    return fig


def runtime_bars(summary: pd.DataFrame) -> go.Figure:
    fig = go.Figure()
    for mode, group in summary.groupby("mode", sort=False):
        fig.add_bar(
            x=group["configuration"], y=group["median_ms"], name=MODE_NAMES.get(mode, mode),
            marker_color=C["modes"].get(mode, C["bar"]),
            error_y=dict(type="data", symmetric=False, array=group["max_ms"] - group["median_ms"],
                         arrayminus=group["median_ms"] - group["min_ms"], color=C["soft"], thickness=1.4),
            hovertemplate="%{x}<br>median %{y:,.1f} ms<extra></extra>")
    fig = _layout(fig, height=430, title="Measured runtime (median, whiskers = min–max)",
                  yaxis_title="Engine time (ms)", bargap=0.28, showlegend=False)
    fig.update_layout(margin=dict(l=12, r=12, t=48, b=12))
    fig.update_xaxes(tickangle=-35, automargin=True)
    return fig


def speedup_lines(summary: pd.DataFrame, metric: str = "speedup") -> go.Figure:
    fig = go.Figure()
    max_workers = int(summary["workers"].max())
    if metric == "speedup":
        fig.add_scatter(x=[1, max_workers], y=[1, max_workers], mode="lines", name="Ideal (linear)",
                        line=dict(color=C["ideal"], dash="dot", width=2), hoverinfo="skip")
    else:
        fig.add_scatter(x=[1, max_workers], y=[100, 100], mode="lines", name="Ideal (100%)",
                        line=dict(color=C["ideal"], dash="dot", width=2), hoverinfo="skip")
    for mode, group in summary[summary["mode"] != "serial"].groupby("mode", sort=False):
        group = group.sort_values(["workers", "processes"])
        # Hybrid layouts share worker counts (2x4 and 4x2), so a connecting line would mislead.
        fig.add_scatter(
            x=group["workers"], y=group[metric], mode="markers" if mode == "hybrid" else "lines+markers",
            name=MODE_NAMES.get(mode, mode),
            line=dict(color=C["modes"].get(mode, C["bar"]), width=3), marker=dict(size=10),
            text=group["configuration"],
            hovertemplate="%{text}<br>" + ("speedup %{y:.2f}×" if metric == "speedup"
                                           else "efficiency %{y:.0f}%") + "<extra></extra>")
    title = "Strong scaling: speedup vs workers" if metric == "speedup" else "Parallel efficiency"
    fig = _layout(fig, height=400, title=title, xaxis_title="Workers (processes × threads)",
                  yaxis_title="Speedup (×)" if metric == "speedup" else "Efficiency (%)")
    fig.update_xaxes(tickvals=sorted(summary["workers"].unique()))
    return fig
