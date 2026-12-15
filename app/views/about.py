import streamlit as st

import ui
from assets import architecture_diagram, helix_svg, mpi_blocks_diagram, wavefront_diagram

ui.page_header(
    "About · Method and architecture", "How GenomeAlign works",
    "A university Parallel and Distributed Computing project: one exact alignment algorithm, implemented "
    "four ways, applied to genuine biological sequences.")


def block(title: str, body: str) -> None:
    st.markdown(f'<div class="ga-card" style="margin-bottom:1rem"><h3>{title}</h3><p>{body}</p></div>',
                unsafe_allow_html=True)


left, right = st.columns([1.25, 1], gap="large", vertical_alignment="center")
with left:
    block("Project purpose",
          "GenomeAlign Studio finds where DNA sequences resemble each other — between two sequences, or "
          "between one query and a library of reference genes — and measures how much faster that work "
          "becomes when it is spread across threads, processes, or both.")
    block("DNA bases",
          "DNA is written with four bases: <b>A</b>denine, <b>C</b>ytosine, <b>G</b>uanine and <b>T</b>hymine. "
          "A pairs with T and C with G across the two strands, so every sequence has a <b>reverse "
          "complement</b> read from the opposite strand. <b>N</b> marks an unknown base; GenomeAlign "
          "always scores N as a mismatch so an unknown base is never counted as a confirmed match.")
with right:
    st.markdown(f'<div class="ga-hero-art" style="max-width:340px;margin:auto">{helix_svg()}</div>',
                unsafe_allow_html=True)

ui.section("Smith–Waterman local alignment",
           "Smith–Waterman (1981) finds the highest-scoring <i>local</i> alignment: the best-matching region "
           "shared by two sequences, ignoring unrelated flanks. It is exact — it always finds the optimum.")
c1, c2 = st.columns([1, 1], gap="large")
with c1:
    st.markdown("**Dynamic programming.** A matrix *H* is filled cell by cell; each cell holds the best "
                "score of any alignment ending at that pair of positions:")
    st.latex(r"H_{i,j} = \max\begin{cases}0\\ H_{i-1,j-1} + s(a_i, b_j)\\ H_{i-1,j} + g\\ H_{i,j-1} + g\end{cases}")
    st.markdown("Here *s* is +match for identical bases and the mismatch penalty otherwise, and *g* is the "
                "gap penalty. The zero lets an alignment start anywhere. The highest cell is the optimal "
                "score; following the recorded choices back to a zero (the **traceback**) recovers the "
                "alignment itself. Time and memory grow with *n × m*.")
with c2:
    block("Reference searching",
          "A query is aligned against every reference record on both strands (forward and reverse "
          "complement). Each comparison first computes its score with a memory-light single-row pass; "
          "the reported top matches are then recomputed with full traceback, which must reproduce the "
          "same score. Ties are ranked by library order, so results are deterministic.")
    block("What a match means",
          "Results are limited to the local library. A high score shows resemblance to a reference — not a "
          "species identification. Identity is measured inside the aligned region only and is not a "
          "confidence value.")

ui.section("Parallel and distributed engines",
           "Every engine uses the same cell kernel and the same tie-breaking rule, so all four return "
           "identical alignments — verified by the automated test suite.")
c1, c2 = st.columns([1, 1.05], gap="large")
with c1:
    block("OpenMP — shared memory",
          "Cell (i, j) needs its upper, left and upper-left neighbours, so all cells on the same "
          "<b>anti-diagonal</b> are independent. The matrix is cut into tiles and each anti-diagonal of tiles "
          "is shared among threads; a barrier separates diagonals. For reference search, whole comparisons "
          "are handed to threads dynamically, largest first, each writing to its own result slot.")
with c2:
    st.markdown(f'<div class="ga-card" style="text-align:center">{wavefront_diagram()}</div>',
                unsafe_allow_html=True)

c1, c2 = st.columns([1.05, 1], gap="large")
with c1:
    st.markdown(f'<div class="ga-card" style="text-align:center">{mpi_blocks_diagram()}</div>',
                unsafe_allow_html=True)
with c2:
    block("MPI — distributed memory",
          "Processes share no memory and communicate by messages. <b>Search:</b> rank 0 broadcasts the "
          "query, assigns references with a longest-first balancing rule, sends each rank only its "
          "sequences and gathers the scores. <b>Pairwise:</b> each rank owns a block of matrix columns; it "
          "receives its left boundary from the previous rank chunk by chunk, and the traceback is passed "
          "back across ranks.")
    block("Hybrid — MPI + OpenMP",
          "Each MPI process runs its own OpenMP thread team: processes divide the work, threads divide "
          "each process's share. Only the main thread communicates (MPI_THREAD_FUNNELED), and "
          "processes × threads is never allowed to exceed the available CPUs.")

ui.section("System architecture")
st.markdown(f'<div class="ga-card">{architecture_diagram()}</div>', unsafe_allow_html=True)
st.markdown(
    '<div class="ga-band"><h2>Honest by design</h2><p>Only engines that are built and tested on this '
    'machine are offered. Biological records come from NCBI with their accessions and retrieval dates; '
    'synthetic benchmark data is always labelled; every runtime shown is an actual measurement, including '
    'cases where parallel execution is slower.</p></div>', unsafe_allow_html=True)
