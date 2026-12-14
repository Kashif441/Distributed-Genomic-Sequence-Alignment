# GenomeAlign Studio — Final Implementation Plan

## 1. Project Information

Project Name: Distributed Genomic Sequence Alignment Engine

Product Name: GenomeAlign Studio

Repository:
https://github.com/Kashif441/Distributed-Genomic-Sequence-Alignment

Project Type: University Parallel and Distributed Computing semester project.

Deadline: Today.

The objective is to complete a genuinely functional, professional and demonstrable application. Prioritize computational correctness and essential functionality over unnecessary enhancements.

## 2. Current Project Status

The following components have already been implemented:

- Problem statement and initial project scope.
- System design.
- GitHub repository and folder structure.
- Ubuntu WSL2 development environment.
- C++17 sequential Smith–Waterman algorithm.
- Basic Streamlit frontend.
- Python-to-C++ integration.
- Manual DNA sequence input.
- FASTA upload support.
- Configurable alignment scoring.
- JSON result output.
- Existing automated tests.

The repository has not been modified since the previous implementation review.

Preserve existing working functionality. Run existing tests before making changes, but do not waste time rebuilding completed features unnecessarily.

OpenMP, MPI and Hybrid implementation files were empty at the previous inspection.

## 3. Final Technology Stack

- C++17: Core computational engine.
- Smith–Waterman: Local sequence alignment algorithm.
- OpenMP: Shared-memory parallel computing.
- MPI: Distributed-memory parallel computing.
- MPI + OpenMP: Hybrid computing.
- Python: Execution orchestration and dataset management.
- Streamlit: Web application.
- Plotly: Scientific visualizations and performance charts.
- Custom CSS and SVG: Frontend design.
- FASTA: Biological sequence storage.
- JSON: Reference metadata and computational results.
- Makefile: Build and testing automation.
- Ubuntu WSL2: Development environment.
- GitHub: Version control.

Preferred Python virtual environment:

~/venvs/genomealign

Do not introduce React, Flask, Node.js, Django or unnecessary database systems.

## 4. Final Project Objectives

The completed application must support:

### A. Reference Search

A user enters or uploads one unknown DNA sequence.

The system searches a genuine local biological reference library using our own Smith–Waterman computational engine.

It returns ranked reference matches with associated organism and gene information.

### B. Pairwise Alignment

A user enters or uploads two DNA sequences.

The system identifies their optimal local alignment, similarities, mismatches, gaps and alignment score.

### C. Performance Laboratory

Users can compare Sequential, OpenMP, MPI and Hybrid execution using identical supported computational workloads.

Display actual measured runtime, speedup, efficiency and scalability.

The primary academic objective is to demonstrate parallel and distributed computing.

## 5. Phase One — Verify Existing Sequential Engine

Inspect the existing repository and run the current automated tests.

Preserve the existing sequential Smith–Waterman implementation.

Verify:

- Correct dynamic programming recurrence.
- Local alignment score.
- Traceback.
- Match, mismatch and gap scoring.
- Alignment coordinates.
- Percentage identity.
- Runtime measurements.
- JSON output.
- Input validation.

Add missing result fields where necessary:

- Alignment length.
- Match count.
- Mismatch count.
- Gap count.
- Query coverage.

Accept A, C, G and T, plus N for unknown DNA bases.

Normalize lowercase input.

Document N-base scoring consistently. Do not treat an unknown base as a confirmed biological match.

Preserve backward compatibility where possible.

Apply reasonable memory, sequence-size and execution-time limits.

## 6. Phase Two — Genuine Biological Dataset Integration

Create and populate the following dataset directories:

data/
- real/
- synthetic/
- test_cases/
- metadata.json
- README.md

Create a reusable Python download script:

scripts/download_dataset.py

Use genuine public nucleotide sequences from NCBI GenBank or RefSeq.

Start with approximately 40–100 manageable biological reference records across these categories:

- Bacterial 16S rRNA gene DNA sequences.
- Animal mitochondrial COI sequences.
- Plant rbcL sequences.
- Selected human gene sequences.

Prefer curated, annotated records of manageable length rather than entire genomes.

For every biological reference, preserve:

- Actual DNA sequence.
- Accession number and version.
- Organism scientific name.
- Gene or region name, where annotated.
- Sequence length.
- Dataset category.
- Original NCBI source URL.
- Retrieval date.
- Fragment coordinates, if only part of a record is downloaded.

Store sequences in FASTA files and associated metadata in JSON.

Requirements:

- Automatically download actual datasets using supported NCBI APIs.
- Respect NCBI API usage requirements and rate limits.
- Implement basic retry handling and duplicate detection.
- Support additional imports by accession number.
- Support custom multi-record FASTA uploads.
- Keep downloaded records available for offline searches.
- Load datasets dynamically.
- Never hardcode biological sequences or identification rules into application logic.
- Never fabricate accession numbers, biological data or metadata.

If internet access is unavailable, create the working download script and provide the exact command required to populate the dataset.

Do not silently substitute synthetic data for biological records.

## 7. Phase Three — Synthetic Dataset Generator

Create:

scripts/generate_dataset.py

Generate reproducible DNA datasets using configurable:

- Sequence length.
- Random seed.
- Substitution rate.
- Insertion rate.
- Deletion rate.
- Number of reference sequences.

Generate related query and reference sequences from a common sequence.

Use representative sequence lengths such as:

- 100 bases.
- 500 bases.
- 1,000 bases.
- 2,000 bases.
- Larger sequences only when hardware limits permit.

Synthetic datasets will be used for controlled benchmarking and algorithm testing.

Clearly distinguish synthetic data from genuine biological data.

Create known-answer test fixtures for exact matches, mismatches, gaps, local matches, zero-score alignments and invalid inputs.

## 8. Phase Four — Functional Reference Search

Implement a native C++ reference-search interface.

The user supplies one DNA query.

The application must:

1. Validate and normalize the sequence.
2. Load the selected reference dataset.
3. Compare the query against eligible reference sequences.
4. Use our own Smith–Waterman algorithm.
5. Compare forward and reverse-complement orientations.
6. Collect and rank alignment results.
7. Associate results with genuine biological metadata.

Avoid launching a separate subprocess for every reference record. Prefer one native C++ search invocation per submitted workload.

Return ranked results containing:

- Organism name.
- Gene annotation where available.
- Accession number.
- Alignment score.
- Percentage identity.
- Query coverage.
- Alignment length.
- Matches, mismatches and gaps.
- Alignment coordinates.
- Matched orientation.
- Source record URL.

Display total search runtime.

Allow the user to inspect detailed alignments for top matches.

Use deterministic ranking and handle tied results.

Handle short sequences, ambiguous bases, zero-score results and missing reference records appropriately.

Clearly explain that the search is limited to the available reference library.

Do not claim definitive species identification. Percentage identity must not be presented as identification confidence.

Do not outsource computation to BLAST or another external alignment service.

Initially implement sequential reference search, then extend it to parallel execution.

## 9. Phase Five — OpenMP

Implement genuine shared-memory parallel computing.

### A. Pairwise Alignment

Implement anti-diagonal wavefront Smith–Waterman computation.

Cells on the same anti-diagonal may be processed concurrently after their dependencies have been calculated.

Requirements:

- Configurable thread counts.
- Correct synchronization.
- Prevention of race conditions.
- Deterministic maximum-score selection.
- Correct traceback.
- Safe memory usage.

### B. Reference Search

Distribute independent query-to-reference comparisons among OpenMP threads.

Requirements:

- Thread-local computation where appropriate.
- Safe collection of results.
- Deterministic ranking.
- Workload balancing.
- Avoid nested parallelism and oversubscription.

Use the existing OpenMP source file and add modules only when needed.

Update the Makefile with -fopenmp.

Verify equivalent alignment scores and valid results against sequential computation.

Integrate OpenMP into the frontend after successful tests.

## 10. Phase Six — MPI

Implement genuine distributed-memory computing using Open MPI.

Prioritize MPI reference search first.

### MPI Reference Search

- Initialize MPI.
- Assign process ranks.
- Broadcast the query and scoring parameters.
- Distribute reference workloads among processes.
- Execute independent comparisons.
- Gather results.
- Merge and rank results deterministically.
- Handle uneven workload sizes.
- Prevent deadlocks.
- Finalize MPI correctly.

Use mpic++ for compilation and mpirun for execution.

Support configurable process counts.

Ensure only the root process produces the final JSON output.

Verify that MPI and sequential reference search return equivalent results.

### MPI Pairwise Alignment

Inspect the approved project scope and architecture.

If distributed scoring-matrix computation is required, implement dependency-aware matrix partitioning, boundary communication and global maximum reduction.

Preserve correct scoring and traceback.

Do not falsely label a sequential pairwise implementation as MPI execution.

If this feature cannot be completed before the deadline, explicitly document it as remaining work rather than simulating it.

Test MPI using multiple processes under Ubuntu WSL2.

Multi-machine deployment is not mandatory for the initial demonstration unless explicitly required by the instructor.

## 11. Phase Seven — Hybrid MPI + OpenMP

Implement genuine hybrid reference search.

Use MPI processes to distribute reference comparisons and OpenMP threads to perform computations within each process.

Support configurable:

- MPI process count.
- OpenMP thread count per process.

Requirements:

- Correct MPI thread support.
- Safe communication.
- Prevention of oversubscription.
- Thread-aware memory management.
- Deterministic result aggregation.
- Equivalent results to sequential, OpenMP and MPI engines.

Implement hybrid pairwise matrix computation if required by the approved architecture.

Prioritize a working hybrid reference-search implementation before attempting more complex distributed matrix processing.

Expose only genuinely supported and tested execution modes in the frontend.

## 12. Phase Eight — Premium Functional Frontend

Redesign GenomeAlign Studio using Streamlit, custom CSS, Plotly and lightweight SVG assets.

Use the attached website screenshot as design inspiration.

Adapt its elegant typography, organic background shapes, attractive imagery arrangement, visual hierarchy and spacing to biotechnology and genomic computing.

Do not copy its environmental theme, branding, images or exact layout.

### Design System

- Deep forest green: #142820.
- Muted forest green: #304B3C.
- Sage green accent: #C4E6AD.
- Warm ivory: #F5F3E9.
- Muted gold: #B99762.
- Manrope or Inter typography with suitable fallback fonts.
- Large and highly readable headings.
- High-contrast text.
- Generous whitespace.
- Rounded buttons.
- Subtle organic DNA-inspired SVG patterns.
- Professional scientific imagery.
- Consistent spacing.
- Responsive layouts.

The landing page should be visually impressive. The computational workspaces should be clean, readable and scientifically practical.

Avoid excessive animations, low-contrast text, unnecessary decorations and default-looking Streamlit layouts.

Use local or appropriately licensed visual assets. Do not rely on unreliable external image links.

### Page 1 — Home

Create a premium biotechnology landing page.

Headline:

Decode DNA. Discover connections.

Supporting text:

Explore biological similarities through high-performance parallel and distributed computing.

Include:

- GenomeAlign branding.
- Elegant navigation.
- Start Exploring button.
- Explore Datasets button.
- DNA and biotechnology imagery.
- Brief project introduction.
- Computational engine availability.
- Links to the functional analysis workspaces.

All navigation and call-to-action buttons must work.

### Page 2 — Reference Search

Include:

- Single DNA query editor.
- FASTA upload.
- Reference dataset selector.
- Available reference count.
- Configurable scoring parameters.
- Sequential, OpenMP, MPI and Hybrid selectors where supported.
- Thread and process controls.
- Search button.
- Clear loading and error states.
- Ranked biological matches.
- Detailed alignment inspection.
- Actual runtime.
- JSON or CSV download.

### Page 3 — Pairwise Alignment

Include:

- Two DNA sequence editors.
- FASTA uploads.
- Built-in reference selection.
- Sequence lengths.
- Scoring parameters.
- Supported execution modes.
- Alignment score.
- Percentage identity.
- Query coverage.
- Runtime.
- Match, mismatch and gap statistics.
- Alignment coordinates.
- Color-coded alignment visualization.
- Nucleotide composition and GC content.
- Result downloads.
- Scoring matrix visualization for small inputs.

### Page 4 — Dataset Library

Include:

- Actual biological records.
- Dataset category filtering.
- Organism names.
- Gene annotations.
- Accession numbers.
- Sequence lengths.
- Source links.
- Sequence previews.
- Import by NCBI accession number.
- Custom FASTA library upload.
- Synthetic dataset generation.
- Ability to load a reference into analysis workspaces.

Calculate all displayed statistics from actual dataset contents.

### Page 5 — Performance Laboratory

Include:

- Configurable benchmarking workloads.
- Computational engine selection.
- Thread and process controls.
- Actual measured runtime.
- Runtime comparison charts.
- Speedup.
- Parallel efficiency.
- Strong scalability charts.
- CSV export.

### Page 6 — About and Architecture

Provide concise explanations of:

- Project purpose.
- DNA bases.
- Smith–Waterman alignment.
- Reference searching.
- Dynamic programming.
- OpenMP.
- MPI.
- Hybrid computation.
- System architecture.

Use clear static diagrams rather than spending time on advanced educational animations.

## 13. Phase Nine — Scoring Matrix Visualization

Extend the existing C++ engine to optionally export genuine scoring matrix values and traceback coordinates for small inputs.

Render a Plotly heatmap.

Requirements:

- Actual C++ matrix values.
- Clearly labelled sequence axes.
- Actual traceback highlighting.
- Safe matrix export limits.
- Backward-compatible JSON output.

Do not recompute the algorithm in Python merely to create a heatmap.

If matrix export is unavailable for an execution mode, state the limitation clearly.

## 14. Phase Ten — Actual Performance Benchmarking

Benchmark all four computational approaches on workloads that they genuinely support:

- Sequential.
- OpenMP.
- MPI.
- Hybrid MPI + OpenMP.

Use identical reference libraries, query sequences, scoring parameters and orientation settings for fair comparisons.

Use reproducible synthetic workloads.

Test representative thread and process configurations, subject to available hardware:

- 1 worker.
- 2 workers.
- 4 workers.
- 8 workers where supported.

Run multiple repetitions and report median runtime and variability.

Measure:

- Computational execution time.
- End-to-end runtime.
- Speedup.
- Parallel efficiency.
- Strong scalability.

Use:

Speedup = Sequential runtime / Parallel runtime

Efficiency = Speedup / Actual worker count × 100

For MPI, measure distributed elapsed time appropriately across participating ranks.

For Hybrid, report the actual process count and threads per process.

Record hardware information and compiler settings.

Export actual benchmark results to CSV.

Never fabricate results.

Do not conceal cases where parallel execution is slower due to synchronization or communication overhead.

Do not compare different algorithms or workloads as though they were equivalent.

## 15. Phase Eleven — Integration and Safety

Organize the application into maintainable modules where necessary.

Preserve the existing repository structure wherever practical.

Separate computational execution, dataset handling, validation, visualization and benchmarking.

Use safe subprocess argument lists rather than shell=True.

Apply:

- Sequence-size limits.
- Matrix-size limits.
- Total search workload limits.
- Memory limits.
- Thread and process limits.
- Execution timeouts.
- Subprocess cleanup.
- Safe FASTA parsing.
- Clear error messages.
- Session-state management.
- Prevention of stale results.

Do not enable unimplemented functionality.

Ensure all enabled frontend controls perform genuine operations.

## 16. Phase Twelve — Testing

Expand the existing automated tests.

Verify:

- Sequential alignment correctness.
- OpenMP alignment and reference search.
- MPI reference search.
- Hybrid reference search.
- Equivalent cross-engine results.
- Distributed pairwise implementations where supported.
- FASTA parsing.
- Dataset loading.
- Reference ranking.
- Reverse-complement handling.
- Ambiguous bases.
- Invalid inputs.
- Synthetic dataset reproducibility.
- Memory and workload limits.
- Missing executables.
- Timeout handling.
- Benchmark calculations.
- Frontend integration.

Ensure make test includes all implemented computational engines.

Execute the actual tests.

Use this known-answer case:

Sequence 1: ACGTACGT
Sequence 2: ACGTCGT

Match: +2
Mismatch: -1
Gap: -2

Expected optimal score: 12.

Expected alignment: ACGTACGT against ACGT-CGT.

Expected identity: 87.5%.

For reference search, test an exact query copied from a genuine biological record. Its original reference should be among the highest-scoring results with full query coverage and 100% identity when the sequence is unambiguous.

Test all supported execution modes on identical workloads.

Launch the Streamlit application and verify actual functionality.

Inspect browser rendering if browser tools are available.

Check readable text, functional navigation and result downloads.

Never report tests as passed unless executed successfully.

## 17. Phase Thirteen — Documentation and Demonstration

Update:

- README.md
- data/README.md
- docs/IMPLEMENTATION_STATUS.md
- Existing scope and architecture documentation.

Document:

- Actual completed features.
- Dataset sources.
- Build commands.
- Dataset download commands.
- Application launch commands.
- Test commands.
- Algorithm explanations.
- OpenMP architecture.
- MPI architecture.
- Hybrid architecture.
- Actual benchmark results.
- Known limitations.
- Remaining work.

Create a short instructor demonstration guide:

1. Open the premium landing page.
2. Browse genuine biological references.
3. Submit one DNA query.
4. Run reference search.
5. Inspect ranked matches and alignment details.
6. Perform pairwise alignment.
7. Inspect the scoring matrix.
8. Compare supported computational engines.
9. Present actual performance charts.
10. Explain the PDC concepts.

## 18. Explicitly Excluded Features

Do not implement:

- Login and registration.
- Authentication or user accounts.
- Separate database servers.
- Machine learning.
- Disease diagnosis.
- Definitive species identification.
- Whole-genome searching.
- External BLAST computation.
- Separate batch-analysis pages.
- Advanced live dataset search filters.
- Excessive frontend animations.
- Persistent user histories.
- Cloud deployment.
- Separate mobile applications.
- Unnecessary web frameworks.

These features do not provide sufficient value for the current deadline.

## 19. Implementation Priorities

Priority 1:
Working biological datasets, sequential reference search and existing pairwise alignment.

Priority 2:
Working OpenMP, MPI and Hybrid reference-search computation.

Priority 3:
Professional frontend integrated with actual computational engines.

Priority 4:
Actual benchmarking, automated testing and documentation.

Priority 5:
Additional visualizations and distributed pairwise implementations, except where explicitly required by the approved project scope.

Preserve all instructor-approved mandatory requirements.

## 20. Execution Rules

Implement directly in the local repository.

Do not merely provide explanations, sample code or implementation plans.

Complete and test each phase before proceeding.

After every phase:

- Compile affected components.
- Run relevant tests.
- Fix errors.
- Update docs/IMPLEMENTATION_STATUS.md.
- Record actual test results.
- Record remaining blockers.
- Continue to the next phase without waiting for unnecessary confirmation.

Maintain a working version throughout development.

Create local Git commits at meaningful successful milestones if possible.

Do not push or merge changes without approval.

If permissions or internet access prevent an operation, report the blocker and provide the exact command required.

Do not fabricate datasets, outputs, benchmarks or test results.

Prioritize completing the core application today.

The final deliverable must be a genuinely functional website supported by actual parallel and distributed computation, not a visual prototype.