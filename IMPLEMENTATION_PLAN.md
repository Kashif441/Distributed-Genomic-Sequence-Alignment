# PHASE 5 — PREMIUM BIOTECHNOLOGY FRONTEND

Redesign GenomeAlign Studio into a premium, elegant and distinctive biotechnology web application.

Use the attached website screenshot as visual inspiration for its typography, spacing, organic background shapes, imagery arrangement, visual hierarchy and elegant navigation.

Do not copy its environmental theme, branding, text, images or exact layout. Adapt the design specifically to genomic research and parallel distributed computing.

## DESIGN SYSTEM

Use the following visual direction:

- Primary background: deep forest green (#142820).
- Secondary background: muted forest green (#304B3C).
- Primary accent: soft sage green (#C4E6AD).
- Secondary accent: muted gold (#B99762).
- Light workspace background: warm ivory (#F5F3E9).
- High-contrast white and charcoal typography.
- Use Manrope or Inter, with suitable local fallback fonts.
- Large, bold, highly readable headings.
- Generous whitespace and consistent spacing.
- Elegant rounded buttons.
- Subtle organic curves inspired by DNA structures.
- Premium scientific imagery.
- Custom DNA double-helix SVG branding.
- Restrained micro-interactions.
- Accessible color contrast.
- Responsive desktop and mobile layouts.

Text readability is a mandatory requirement.

Do not use low-contrast gray text on dark backgrounds, tiny fonts, excessive gradients, neon colors, glassmorphism everywhere or unnecessary animations.

The application must not look like an unmodified default Streamlit dashboard.

## PAGE 1 — LANDING PAGE

Create a visually impressive landing page inspired by the attached reference.

Navigation:
- GenomeAlign logo.
- Home.
- Reference Search.
- Pairwise Alignment.
- Dataset Library.
- Performance Lab.
- About.

Hero section:

Main headline:
"Decode DNA. Discover connections."

Supporting description:
"Explore genetic similarities through high-performance parallel and distributed computing."

Primary call to action:
"Start Exploring"

Secondary call to action:
"Explore Datasets"

Use a split hero layout:
- Left side: large headline, readable description and call-to-action buttons.
- Right side: creatively arranged biotechnology imagery, DNA structures, microscopy and computational science imagery.

Use original, appropriately licensed or locally generated scientific visual assets.

Store assets locally in an organized directory. Do not depend on unreliable external image hotlinks.

Add subtle organic SVG background patterns inspired by DNA curves.

Below the hero, include sections explaining:
- What GenomeAlign does.
- Reference-based DNA similarity searching.
- Pairwise alignment.
- Parallel and distributed computing.
- Real biological datasets.
- Available computational engines.

All navigation and call-to-action buttons must lead to actual working application sections.

Do not display fictional usage statistics, fake testimonials or unimplemented capabilities.

## PAGE 2 — REFERENCE SEARCH WORKSPACE

Create a polished scientific workspace.

Features:
- One unknown DNA query input.
- FASTA file upload.
- Real reference dataset category selector.
- Number of available reference records.
- Configurable scoring parameters.
- Sequential and OpenMP execution selectors when implemented.
- Thread count selector.
- Search progress indicator.
- Clear execution status.
- Ranked similarity results.
- Organism names.
- Gene annotations.
- Accession numbers.
- Percentage identity.
- Query coverage.
- Alignment score.
- Matched orientation.
- Measured computation time.
- Links to genuine NCBI records.
- Individual alignment inspection.
- Results download.

Use real data from the reference library and actual C++ engine results.

Clearly distinguish biological similarity from definitive species identification.

Provide helpful empty states, loading states and error messages.

## PAGE 3 — PAIRWISE ALIGNMENT WORKSPACE

Create an elegant two-column DNA analysis workspace.

Features:
- Reference and query sequence editors.
- FASTA uploads.
- Built-in dataset selection.
- Live nucleotide counts.
- Sequence validation.
- Match, mismatch and gap scoring.
- Execution engine selector.
- Actual alignment score.
- Percentage identity.
- Query coverage.
- Matches, mismatches and gaps.
- Alignment coordinates.
- Color-coded nucleotide alignment.
- Base composition charts.
- GC content.
- Genuine scoring matrix heatmap.
- Actual traceback path.
- Result downloads.

Maintain the existing C++ integration and do not replace it with a Python implementation.

## PAGE 4 — DATASET LIBRARY

Create a modern biological dataset browser.

Features:
- Genuine NCBI biological reference records.
- Search and filtering.
- Organism names.
- Gene names where available.
- Accession numbers.
- Sequence lengths.
- Dataset categories.
- Source information.
- Sequence previews.
- Import additional NCBI records.
- Upload custom FASTA reference libraries.
- Generate reproducible synthetic datasets.
- Load a selected sequence into the alignment or reference search workspace.

Clearly distinguish real biological data from synthetic benchmarking data.

All dataset statistics must be calculated from actual stored records.

## PAGE 5 — PERFORMANCE LABORATORY

Create a professional analytical dashboard.

Features:
- Sequential and OpenMP benchmark execution.
- Configurable sequence lengths.
- Configurable reference-library sizes.
- Thread count selection.
- Runtime comparison charts.
- Speedup charts.
- Parallel efficiency charts.
- Scalability analysis.
- Actual run history.
- CSV export.

Use Plotly visualizations styled consistently with the GenomeAlign design system.

Do not fabricate benchmark measurements.

Clearly mark MPI and Hybrid as unavailable until their implementations are complete.

## PAGE 6 — ABOUT AND ARCHITECTURE

Create an educational section explaining:
- The real-world problem addressed by GenomeAlign.
- DNA bases A, C, G, T and N.
- Smith-Waterman local alignment.
- Biological reference searching.
- Dynamic programming.
- Anti-diagonal wavefront parallelization.
- OpenMP shared-memory computation.
- MPI distributed-memory computation.
- Hybrid computing.
- The project architecture.

Include an interactive conceptual wavefront visualization where feasible. Label it as educational rather than live computational telemetry.

## TECHNICAL REQUIREMENTS

Continue using Streamlit, Python, Plotly and the existing C++ engine.

Use custom CSS, native Streamlit components and lightweight SVG assets.

Do not introduce React, Next.js, Flask, Node.js, authentication, user accounts or unnecessary databases.

Organize frontend styling and assets into separate maintainable files, such as:

backend/
- app.py
- styles.css
- components.py
- visualizations.py
- pages/

assets/
- images/
- icons/
- branding/

.streamlit/
- config.toml

Adapt this structure to existing repository conventions rather than unnecessarily duplicating files.

All interactive controls must be connected to genuine application functionality.

Preserve session state when navigating between pages where appropriate.

Avoid brittle CSS overrides where possible and ensure native widgets remain readable.

## DESIGN AND FUNCTIONAL ACCEPTANCE CRITERIA

- The website looks like a professionally designed biotechnology product.
- Headings and body text are clearly visible.
- The landing page reflects the visual quality of the supplied reference without copying it.
- Scientific workspaces prioritize usability.
- Every enabled navigation item and button works.
- Actual datasets can be browsed and selected.
- Actual C++ computations can be executed.
- Real results are displayed.
- Existing functionalities are preserved.
- No fake data or fake performance results are displayed.
- The application works at common desktop and mobile screen sizes.

Launch the application after implementation.

Inspect actual browser screenshots if browser access is available, especially checking text contrast, spacing, responsive layout and navigation.

Run the complete automated test suite.

Fix functional and visual defects before reporting the frontend as complete.