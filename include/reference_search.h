#ifndef REFERENCE_SEARCH_H
#define REFERENCE_SEARCH_H

#include "smith_waterman.h"

#include <cstdint>
#include <iosfwd>
#include <string>
#include <vector>

struct ReferenceRecord {
    std::string id;           // first word of the FASTA header (accession.version)
    std::string description;  // remainder of the header
    std::string sequence;     // normalized A/C/G/T/N
};

// One independent comparison: the query (or its reverse complement) against
// one reference record. Orientation 0 = forward, 1 = reverse complement.
struct SearchUnit {
    std::int32_t record_index = 0;
    std::int32_t orientation = 0;
};

// Plain-old-data so MPI can transfer it as bytes.
struct UnitScore {
    std::int32_t record_index = 0;
    std::int32_t orientation = 0;
    std::int64_t score = 0;
    std::int64_t end_query = 0;
    std::int64_t end_reference = 0;
    std::uint64_t cells = 0;
};

struct SearchHit {
    int rank = 0;
    std::int32_t record_index = 0;
    std::int32_t orientation = 0;
    bool tied = false;
    std::size_t query_start = 0;  // forward-strand query coordinates
    std::size_t query_end = 0;
    AlignmentResult alignment;    // sequence1 = oriented query, sequence2 = reference
};

struct SearchSummary {
    std::string mode;
    int threads = 1;
    int processes = 1;
    std::size_t query_length = 0;
    std::size_t references = 0;
    std::size_t units = 0;
    unsigned long long cells = 0;
    bool both_strands = true;
    int top = 10;
    double scoring_ms = 0.0;      // parallel scoring phase (all units)
    double refinement_ms = 0.0;   // full traceback for the reported hits
    double total_ms = 0.0;        // scoring + ranking + refinement
    std::vector<std::string> library_paths;
    // Per-worker load figures (MPI ranks); empty for shared-memory modes.
    std::vector<unsigned long long> rank_cells;
    std::vector<std::size_t> rank_units;
    std::vector<double> rank_compute_ms;
};

std::vector<ReferenceRecord> read_fasta_library(const std::vector<std::string>& paths);

// Reads a query from a FASTA file (first record) or a plain sequence file.
std::string read_sequence_file(const std::string& path);

void check_search_limits(const std::string& query,
                         const std::vector<ReferenceRecord>& references,
                         bool both_strands);

// Units sorted by decreasing cost (reference length), ties by index, so that
// dynamic scheduling starts with the largest comparisons.
std::vector<SearchUnit> make_search_units(const std::vector<ReferenceRecord>& references,
                                          const std::vector<std::int32_t>& record_indices,
                                          bool both_strands);

UnitScore score_unit(const std::string& query, const std::string& query_rc,
                     const std::vector<ReferenceRecord>& references,
                     const SearchUnit& unit, const ScoringParameters& scoring);

std::vector<UnitScore> score_units_serial(const std::string& query,
                                          const std::string& query_rc,
                                          const std::vector<ReferenceRecord>& references,
                                          const std::vector<SearchUnit>& units,
                                          const ScoringParameters& scoring);

std::vector<UnitScore> score_units_openmp(const std::string& query,
                                          const std::string& query_rc,
                                          const std::vector<ReferenceRecord>& references,
                                          const std::vector<SearchUnit>& units,
                                          const ScoringParameters& scoring,
                                          int threads);

// Keeps the best orientation per reference, ranks deterministically
// (score desc, record index asc, forward before reverse), and recomputes the
// full alignment of the top hits with the serial traceback engine.
std::vector<SearchHit> rank_and_refine(const std::string& query,
                                       const std::string& query_rc,
                                       const std::vector<ReferenceRecord>& references,
                                       const std::vector<UnitScore>& scores,
                                       const ScoringParameters& scoring, int top);

void write_search_json(std::ostream& output, const ScoringParameters& scoring,
                       const SearchSummary& summary,
                       const std::vector<ReferenceRecord>& references,
                       const std::vector<SearchHit>& hits);

#endif
