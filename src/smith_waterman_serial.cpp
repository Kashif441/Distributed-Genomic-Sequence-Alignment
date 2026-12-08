#include "smith_waterman.h"

#include <algorithm>
#include <chrono>
#include <cctype>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

enum class TraceDirection {
    Stop,
    Diagonal,
    Up,
    Left
};

}  // namespace

std::string normalize_dna_sequence(const std::string& sequence) {
    if (sequence.empty()) {
        throw std::invalid_argument("DNA sequences must not be empty");
    }

    std::string normalized;
    normalized.reserve(sequence.size());
    for (unsigned char character : sequence) {
        const char base = static_cast<char>(std::toupper(character));
        if (base != 'A' && base != 'C' && base != 'G' && base != 'T' && base != 'N') {
            throw std::invalid_argument(
                "DNA sequences may contain only A, C, G, T, and N");
        }
        normalized.push_back(base);
    }
    return normalized;
}

AlignmentResult smith_waterman(const std::string& input_sequence1,
                               const std::string& input_sequence2,
                               const ScoringParameters& scoring,
                               const SmithWatermanOptions& options) {
    if (scoring.match <= 0) {
        throw std::invalid_argument("Match score must be greater than zero");
    }
    if (scoring.mismatch > 0 || scoring.gap > 0) {
        throw std::invalid_argument("Mismatch and gap penalties must not be positive");
    }

    const std::string sequence1 = normalize_dna_sequence(input_sequence1);
    const std::string sequence2 = normalize_dna_sequence(input_sequence2);
    if (sequence1.size() > kMaxSequenceLength ||
        sequence2.size() > kMaxSequenceLength) {
        throw std::length_error("DNA sequences exceed the 100,000-base engine limit");
    }

    const std::size_t rows = sequence1.size() + 1;
    const std::size_t columns = sequence2.size() + 1;
    const std::size_t maximum_matches = std::min(sequence1.size(), sequence2.size());
    if (maximum_matches != 0 &&
        static_cast<unsigned long long>(scoring.match) >
            static_cast<unsigned long long>(
                std::numeric_limits<long long>::max()) / maximum_matches) {
        throw std::overflow_error("Match score is too large for these sequences");
    }

    if (columns != 0 && rows > kMaxScoringMatrixCells / columns) {
        throw std::length_error(
            "Scoring matrix exceeds the 4,000,000-cell engine limit");
    }
    const std::size_t cell_count = rows * columns;
    if (cell_count > std::vector<long long>().max_size()) {
        throw std::length_error("Sequences are too large for the scoring matrix");
    }
    if (options.include_matrix &&
        (options.max_matrix_cells == 0 ||
         options.max_matrix_cells > kMaxMatrixExportCells ||
         cell_count > options.max_matrix_cells)) {
        throw std::length_error(
            "Scoring matrix export is limited to 40,000 cells");
    }

    const auto start_time = std::chrono::steady_clock::now();
    std::vector<long long> scores(cell_count, 0);
    std::vector<TraceDirection> traceback(cell_count, TraceDirection::Stop);

    const auto index = [columns](std::size_t row, std::size_t column) {
        return row * columns + column;
    };

    AlignmentResult result;
    std::size_t best_row = 0;
    std::size_t best_column = 0;

    // Each cell depends on its upper, left, and upper-left neighbors.
    // The zero in the maximum allows an alignment to start anywhere locally.
    for (std::size_t row = 1; row < rows; ++row) {
        for (std::size_t column = 1; column < columns; ++column) {
            const long long substitution =
                sequence1[row - 1] == sequence2[column - 1]
                    ? scoring.match
                    : scoring.mismatch;
            const long long diagonal =
                scores[index(row - 1, column - 1)] + substitution;
            const long long up = scores[index(row - 1, column)] + scoring.gap;
            const long long left = scores[index(row, column - 1)] + scoring.gap;
            const long long cell_score = std::max(
                0LL, std::max(diagonal, std::max(up, left)));

            scores[index(row, column)] = cell_score;
            if (cell_score == 0) {
                traceback[index(row, column)] = TraceDirection::Stop;
            } else if (cell_score == diagonal) {
                traceback[index(row, column)] = TraceDirection::Diagonal;
            } else if (cell_score == up) {
                traceback[index(row, column)] = TraceDirection::Up;
            } else {
                traceback[index(row, column)] = TraceDirection::Left;
            }

            if (cell_score > result.score) {
                result.score = cell_score;
                best_row = row;
                best_column = column;
            }
        }
    }

    std::size_t row = best_row;
    std::size_t column = best_column;
    result.end1 = best_row;
    result.end2 = best_column;

    // Follow the stored best-choice directions until the local score reaches zero.
    while (row > 0 && column > 0 && scores[index(row, column)] > 0) {
        if (options.include_matrix) {
            result.traceback_path.emplace_back(row, column);
        }
        const TraceDirection direction = traceback[index(row, column)];
        if (direction == TraceDirection::Diagonal) {
            result.aligned_sequence1.push_back(sequence1[row - 1]);
            result.aligned_sequence2.push_back(sequence2[column - 1]);
            --row;
            --column;
        } else if (direction == TraceDirection::Up) {
            result.aligned_sequence1.push_back(sequence1[row - 1]);
            result.aligned_sequence2.push_back('-');
            --row;
        } else if (direction == TraceDirection::Left) {
            result.aligned_sequence1.push_back('-');
            result.aligned_sequence2.push_back(sequence2[column - 1]);
            --column;
        } else {
            break;
        }
    }
    result.start1 = row;
    result.start2 = column;
    std::reverse(result.aligned_sequence1.begin(), result.aligned_sequence1.end());
    std::reverse(result.aligned_sequence2.begin(), result.aligned_sequence2.end());

    std::size_t identical_bases = 0;
    for (std::size_t i = 0; i < result.aligned_sequence1.size(); ++i) {
        if (result.aligned_sequence1[i] != '-' &&
            result.aligned_sequence1[i] == result.aligned_sequence2[i]) {
            ++identical_bases;
        }
    }
    if (!result.aligned_sequence1.empty()) {
        result.identity_percent =
            100.0 * static_cast<double>(identical_bases) /
            static_cast<double>(result.aligned_sequence1.size());
    }

    if (options.include_matrix) {
        std::reverse(result.traceback_path.begin(), result.traceback_path.end());
    }
    const auto end_time = std::chrono::steady_clock::now();
    result.computation_time_ms =
        std::chrono::duration<double, std::milli>(end_time - start_time).count();

    if (options.include_matrix) {
        result.matrix_rows = rows;
        result.matrix_columns = columns;
        result.scoring_matrix = scores;
    }
    return result;
}