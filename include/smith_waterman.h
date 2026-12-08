#ifndef SMITH_WATERMAN_H
#define SMITH_WATERMAN_H

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

inline constexpr std::size_t kMaxSequenceLength = 100'000;
inline constexpr std::size_t kMaxScoringMatrixCells = 4'000'000;
inline constexpr std::size_t kMaxMatrixExportCells = 40'000;

struct ScoringParameters {
    long long match = 2;
    long long mismatch = -1;
    long long gap = -2;
};

struct SmithWatermanOptions {
    bool include_matrix = false;
    std::size_t max_matrix_cells = kMaxMatrixExportCells;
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
    std::size_t matrix_rows = 0;
    std::size_t matrix_columns = 0;
    std::vector<long long> scoring_matrix;
    std::vector<std::pair<std::size_t, std::size_t>> traceback_path;
};

// Validates and converts a DNA sequence to uppercase A, C, G, T, and N.
std::string normalize_dna_sequence(const std::string& sequence);

// Computes the best local alignment using the serial Smith-Waterman algorithm.
AlignmentResult smith_waterman(const std::string& sequence1,
                               const std::string& sequence2,
                               const ScoringParameters& scoring = ScoringParameters(),
                               const SmithWatermanOptions& options =
                                   SmithWatermanOptions());

#endif