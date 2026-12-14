#ifndef SMITH_WATERMAN_H
#define SMITH_WATERMAN_H

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

// Resource limits shared by every engine. They keep a single request within
// the memory and time budget of a laptop-class WSL2 environment.
namespace genome_limits {
constexpr std::size_t kMaxSequenceLength = 100000;     // per pairwise sequence
constexpr std::size_t kMaxPairwiseCells = 36000000;    // (n+1)*(m+1) with traceback
constexpr std::size_t kMaxMatrixExportCells = 40000;   // heatmap export
constexpr std::size_t kMaxMatrixExportSide = 300;
constexpr std::size_t kMaxSearchQueryLength = 5000;
constexpr std::size_t kMaxReferenceLength = 7000;
constexpr std::size_t kMaxReferenceRecords = 20000;
constexpr unsigned long long kMaxSearchCells = 20000000000ULL;  // query x library x strands
constexpr long long kMaxAbsScore = 100;
constexpr int kMaxThreads = 64;
constexpr int kMaxTopHits = 100;
}  // namespace genome_limits

struct ScoringParameters {
    long long match = 2;
    long long mismatch = -1;
    long long gap = -2;
};

struct AlignmentResult {
    long long score = 0;
    std::string aligned_sequence1;
    std::string aligned_sequence2;
    std::size_t start1 = 0;
    std::size_t end1 = 0;
    std::size_t start2 = 0;
    std::size_t end2 = 0;
    double identity_percent = 0.0;
    double computation_time_ms = 0.0;

    // Statistics derived from the traceback.
    std::size_t sequence1_length = 0;
    std::size_t sequence2_length = 0;
    std::size_t alignment_length = 0;
    std::size_t matches = 0;     // identical, unambiguous base pairs
    std::size_t mismatches = 0;  // substitutions, including any pair involving N
    std::size_t gaps = 0;        // gap columns
    double query_coverage_percent = 0.0;      // share of sequence 1 inside the alignment
    double reference_coverage_percent = 0.0;  // share of sequence 2 inside the alignment

    // Optional export of the genuine scoring matrix for small inputs.
    bool has_matrix = false;
    std::size_t matrix_rows = 0;     // sequence1.size() + 1
    std::size_t matrix_columns = 0;  // sequence2.size() + 1
    std::vector<std::int32_t> matrix;  // row-major, includes the zero row/column
    std::vector<std::pair<std::size_t, std::size_t>> traceback_path;  // start -> end
};

struct AlignmentOptions {
    bool export_matrix = false;
    int threads = 1;
    std::size_t tile_size = 256;  // OpenMP wavefront block edge
};

// Validates and converts a DNA sequence to uppercase A, C, G, T, and N.
std::string normalize_dna_sequence(const std::string& sequence);

// Rejects scoring schemes outside the supported, overflow-safe range.
void validate_scoring(const ScoringParameters& scoring);

// Reverse complement of a normalized sequence (N stays N).
std::string reverse_complement(const std::string& sequence);

// Computes the best local alignment using the serial Smith-Waterman algorithm.
// Scoring rule: identical A/C/G/T earn `match`; any pair involving N, or any
// differing pair, earns `mismatch`. N is never counted as a confirmed match.
AlignmentResult smith_waterman(const std::string& sequence1,
                               const std::string& sequence2,
                               const ScoringParameters& scoring = ScoringParameters());

AlignmentResult smith_waterman_serial(const std::string& sequence1,
                                      const std::string& sequence2,
                                      const ScoringParameters& scoring,
                                      const AlignmentOptions& options);

// OpenMP anti-diagonal (blocked wavefront) Smith-Waterman with full traceback.
// Produces results identical to the serial engine.
AlignmentResult smith_waterman_openmp(const std::string& sequence1,
                                      const std::string& sequence2,
                                      const ScoringParameters& scoring,
                                      const AlignmentOptions& options);

// Linear-memory score pass used by reference search. Returns the optimal
// local score and the end cell selected by the same tie rule as the full
// engines (highest score, then smallest row, then smallest column).
struct LocalScore {
    long long score = 0;
    std::size_t end1 = 0;
    std::size_t end2 = 0;
    unsigned long long cells = 0;
};
LocalScore smith_waterman_score_only(const std::string& sequence1,
                                     const std::string& sequence2,
                                     const ScoringParameters& scoring);

// Throws if (n+1)*(m+1) exceeds the full-traceback budget.
void check_pairwise_limits(std::size_t length1, std::size_t length2);

// Fills alignment_length, matches, mismatches, gaps, identity and coverage.
void finalize_alignment_statistics(AlignmentResult& result);

#endif
