#include "smith_waterman.h"
#include "sw_kernels.h"

#include <algorithm>
#include <chrono>
#include <cctype>
#include <stdexcept>
#include <string>
#include <vector>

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

void validate_scoring(const ScoringParameters& scoring) {
    if (scoring.match <= 0) {
        throw std::invalid_argument("Match score must be greater than zero");
    }
    if (scoring.mismatch > 0 || scoring.gap > 0) {
        throw std::invalid_argument("Mismatch and gap penalties must not be positive");
    }
    const long long limit = genome_limits::kMaxAbsScore;
    if (scoring.match > limit || scoring.mismatch < -limit || scoring.gap < -limit) {
        throw std::invalid_argument(
            "Scores must lie between -" + std::to_string(limit) + " and " +
            std::to_string(limit));
    }
}

std::string reverse_complement(const std::string& sequence) {
    std::string result(sequence.rbegin(), sequence.rend());
    for (char& base : result) {
        switch (base) {
            case 'A': base = 'T'; break;
            case 'T': base = 'A'; break;
            case 'C': base = 'G'; break;
            case 'G': base = 'C'; break;
            default: base = 'N'; break;
        }
    }
    return result;
}

void check_pairwise_limits(std::size_t length1, std::size_t length2) {
    if (length1 > genome_limits::kMaxSequenceLength ||
        length2 > genome_limits::kMaxSequenceLength) {
        throw std::length_error(
            "Each sequence is limited to " +
            std::to_string(genome_limits::kMaxSequenceLength) + " bases");
    }
    const unsigned long long cells =
        static_cast<unsigned long long>(length1 + 1) * (length2 + 1);
    if (cells > genome_limits::kMaxPairwiseCells) {
        throw std::length_error(
            "Pairwise alignment needs " + std::to_string(cells) +
            " matrix cells; the limit is " +
            std::to_string(genome_limits::kMaxPairwiseCells));
    }
}

void finalize_alignment_statistics(AlignmentResult& result) {
    result.alignment_length = result.aligned_sequence1.size();
    result.matches = 0;
    result.mismatches = 0;
    result.gaps = 0;
    for (std::size_t i = 0; i < result.aligned_sequence1.size(); ++i) {
        const char a = result.aligned_sequence1[i];
        const char b = result.aligned_sequence2[i];
        if (a == '-' || b == '-') {
            ++result.gaps;
        } else if (a == b && a != 'N') {
            ++result.matches;
        } else {
            ++result.mismatches;
        }
    }
    result.identity_percent =
        result.alignment_length == 0
            ? 0.0
            : 100.0 * static_cast<double>(result.matches) /
                  static_cast<double>(result.alignment_length);
    result.query_coverage_percent =
        result.sequence1_length == 0
            ? 0.0
            : 100.0 * static_cast<double>(result.end1 - result.start1) /
                  static_cast<double>(result.sequence1_length);
    result.reference_coverage_percent =
        result.sequence2_length == 0
            ? 0.0
            : 100.0 * static_cast<double>(result.end2 - result.start2) /
                  static_cast<double>(result.sequence2_length);
}

namespace sw {

void traceback(const std::int32_t* H, const std::uint8_t* D, std::size_t ld,
               const std::string& sequence1, const std::string& sequence2,
               const BestCell& best, bool record_path, AlignmentResult& result) {
    std::size_t row = best.row;
    std::size_t column = best.column;
    result.score = best.score;
    result.end1 = best.row;
    result.end2 = best.column;
    result.aligned_sequence1.clear();
    result.aligned_sequence2.clear();
    result.traceback_path.clear();

    // Follow the stored best-choice directions until the local score reaches zero.
    while (row > 0 && column > 0 && H[row * ld + column] > 0) {
        if (record_path) {
            result.traceback_path.emplace_back(row, column);
        }
        const std::uint8_t direction = D[row * ld + column];
        if (direction == kDiagonal) {
            result.aligned_sequence1.push_back(sequence1[row - 1]);
            result.aligned_sequence2.push_back(sequence2[column - 1]);
            --row;
            --column;
        } else if (direction == kUp) {
            result.aligned_sequence1.push_back(sequence1[row - 1]);
            result.aligned_sequence2.push_back('-');
            --row;
        } else if (direction == kLeft) {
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
    std::reverse(result.traceback_path.begin(), result.traceback_path.end());
}

void check_matrix_export_limits(std::size_t rows, std::size_t columns) {
    if (rows > genome_limits::kMaxMatrixExportSide ||
        columns > genome_limits::kMaxMatrixExportSide ||
        rows * columns > genome_limits::kMaxMatrixExportCells) {
        throw std::length_error(
            "Matrix export is limited to " +
            std::to_string(genome_limits::kMaxMatrixExportCells) +
            " cells and " + std::to_string(genome_limits::kMaxMatrixExportSide) +
            " rows or columns");
    }
}

void export_matrix_if_requested(const std::int32_t* H, std::size_t rows,
                                std::size_t columns, bool requested,
                                AlignmentResult& result) {
    if (!requested) {
        return;
    }
    result.has_matrix = true;
    result.matrix_rows = rows;
    result.matrix_columns = columns;
    result.matrix.assign(H, H + rows * columns);
}

}  // namespace sw

namespace {

void prepare(const std::string& input1, const std::string& input2,
             const ScoringParameters& scoring, const AlignmentOptions& options,
             std::string& sequence1, std::string& sequence2) {
    validate_scoring(scoring);
    sequence1 = normalize_dna_sequence(input1);
    sequence2 = normalize_dna_sequence(input2);
    check_pairwise_limits(sequence1.size(), sequence2.size());
    if (options.export_matrix) {
        sw::check_matrix_export_limits(sequence1.size() + 1, sequence2.size() + 1);
    }
}

}  // namespace

AlignmentResult smith_waterman_serial(const std::string& input_sequence1,
                                      const std::string& input_sequence2,
                                      const ScoringParameters& scoring,
                                      const AlignmentOptions& options) {
    std::string sequence1;
    std::string sequence2;
    prepare(input_sequence1, input_sequence2, scoring, options, sequence1, sequence2);

    const auto start_time = std::chrono::steady_clock::now();
    const std::size_t rows = sequence1.size() + 1;
    const std::size_t columns = sequence2.size() + 1;
    std::vector<std::int32_t> H(rows * columns, 0);
    std::vector<std::uint8_t> D(rows * columns, sw::kStop);

    // Each cell depends on its upper, left, and upper-left neighbors.
    // The zero in the maximum allows an alignment to start anywhere locally.
    sw::BestCell best;
    sw::compute_block(H.data(), D.data(), columns, sequence1.data(), sequence2.data(),
                      1, rows, 1, columns, sw::to_int_scoring(scoring), best);

    AlignmentResult result;
    result.sequence1_length = sequence1.size();
    result.sequence2_length = sequence2.size();
    sw::traceback(H.data(), D.data(), columns, sequence1, sequence2, best,
                  options.export_matrix, result);
    finalize_alignment_statistics(result);
    sw::export_matrix_if_requested(H.data(), rows, columns, options.export_matrix, result);

    const auto end_time = std::chrono::steady_clock::now();
    result.computation_time_ms =
        std::chrono::duration<double, std::milli>(end_time - start_time).count();
    return result;
}

AlignmentResult smith_waterman(const std::string& sequence1,
                               const std::string& sequence2,
                               const ScoringParameters& scoring) {
    return smith_waterman_serial(sequence1, sequence2, scoring, AlignmentOptions());
}

LocalScore smith_waterman_score_only(const std::string& sequence1,
                                     const std::string& sequence2,
                                     const ScoringParameters& scoring) {
    const sw::IntScoring s = sw::to_int_scoring(scoring);
    const std::size_t n = sequence1.size();
    const std::size_t m = sequence2.size();
    std::vector<std::int32_t> H(m + 1, 0);
    LocalScore best;
    std::int32_t best_score = 0;

    // One row of the matrix is kept; `diagonal` carries H[i-1][j-1].
    for (std::size_t i = 1; i <= n; ++i) {
        const char base1 = sequence1[i - 1];
        std::int32_t diagonal = 0;
        std::int32_t left = 0;
        for (std::size_t j = 1; j <= m; ++j) {
            const std::int32_t up = H[j];
            const std::int32_t value = std::max<std::int32_t>(
                0, std::max(diagonal + sw::substitution(base1, sequence2[j - 1], s),
                            std::max(up + s.gap, left + s.gap)));
            diagonal = up;
            H[j] = value;
            left = value;
            if (value > best_score) {
                best_score = value;
                best.end1 = i;
                best.end2 = j;
            }
        }
    }
    best.score = best_score;
    best.cells = static_cast<unsigned long long>(n) * m;
    return best;
}
