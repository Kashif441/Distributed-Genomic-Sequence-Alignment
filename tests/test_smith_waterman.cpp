#include "smith_waterman.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

void check(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void test_exact_match() {
    const AlignmentResult result = smith_waterman("ACGT", "ACGT");
    check(result.score == 8, "Exact match should score 8");
    check(result.aligned_sequence1 == "ACGT", "Unexpected exact-match alignment 1");
    check(result.aligned_sequence2 == "ACGT", "Unexpected exact-match alignment 2");
    check(std::fabs(result.identity_percent - 100.0) < 0.000001,
          "Exact match identity should be 100 percent");
    check(result.start1 == 0 && result.end1 == 4 &&
              result.start2 == 0 && result.end2 == 4,
          "Unexpected exact-match coordinates");
    check(result.computation_time_ms >= 0.0, "Computation time must be non-negative");
}

void test_local_region() {
    const AlignmentResult result = smith_waterman("TTACGTAA", "GGACGTCC");
    check(result.score == 8, "Local matching region should score 8");
    check(result.aligned_sequence1 == "ACGT", "Unexpected local alignment 1");
    check(result.aligned_sequence2 == "ACGT", "Unexpected local alignment 2");
    check(result.start1 == 2 && result.end1 == 6 &&
              result.start2 == 2 && result.end2 == 6,
          "Unexpected local-alignment coordinates");
}

void test_gap_alignment() {
    const ScoringParameters scoring{2, -1, -1};
    const AlignmentResult result = smith_waterman("ACGT", "AGT", scoring);
    check(result.score == 5, "Gapped alignment should score 5");
    check(result.aligned_sequence1 == "ACGT", "Unexpected gapped alignment 1");
    check(result.aligned_sequence2 == "A-GT", "Unexpected gapped alignment 2");
    check(std::fabs(result.identity_percent - 75.0) < 0.000001,
          "Gapped alignment identity should be 75 percent");
}

void test_mismatch_scoring() {
    const ScoringParameters scoring{3, -1, -5};
    const AlignmentResult result = smith_waterman("ACGT", "AGGT", scoring);
    check(result.score == 8, "Alignment containing one mismatch should score 8");
    check(result.aligned_sequence1 == "ACGT", "Unexpected mismatch alignment 1");
    check(result.aligned_sequence2 == "AGGT", "Unexpected mismatch alignment 2");
    check(std::fabs(result.identity_percent - 75.0) < 0.000001,
          "Mismatch alignment identity should be 75 percent");
}

void test_no_positive_match() {
    const AlignmentResult result = smith_waterman("AAAA", "TTTT");
    check(result.score == 0, "All-mismatch sequences should have score zero");
    check(result.aligned_sequence1.empty() && result.aligned_sequence2.empty(),
          "Zero-score alignment should be empty");
    check(result.identity_percent == 0.0, "Empty alignment identity should be zero");
}

void test_unknown_base_behavior() {
    const AlignmentResult result = smith_waterman("NN", "NN");
    check(result.score == 4, "Matching N bases should use the match score");
    check(std::fabs(result.identity_percent - 100.0) < 0.000001,
          "N-to-N columns should count as identical in engine output");
}

void test_optional_scoring_matrix_and_traceback() {
    const ScoringParameters scoring{2, -1, -1};
    const SmithWatermanOptions options{true, kMaxMatrixExportCells};
    const AlignmentResult result = smith_waterman("ACGT", "AGT", scoring, options);

    check(result.matrix_rows == 5 && result.matrix_columns == 4,
          "Unexpected exported scoring-matrix dimensions");
    check(result.scoring_matrix.size() == 20,
          "Exported matrix should contain every dynamic-programming cell");
    check(result.scoring_matrix[2 * result.matrix_columns + 2] == 1,
          "Unexpected known scoring-matrix cell");
    check(result.scoring_matrix[4 * result.matrix_columns + 3] == 5,
          "The matrix maximum should equal the optimal alignment score");
    const std::vector<std::pair<std::size_t, std::size_t>> expected_path{
        {1, 1}, {2, 1}, {3, 2}, {4, 3}};
    check(result.traceback_path == expected_path,
          "Traceback path should identify the actual DP cells");
}

void test_resource_and_export_limits() {
    bool rejected_large_matrix = false;
    try {
        smith_waterman(std::string(2000, 'A'), std::string(2000, 'C'));
    } catch (const std::length_error&) {
        rejected_large_matrix = true;
    }
    check(rejected_large_matrix, "Engine should reject matrices above its cell limit");

    bool rejected_large_export = false;
    try {
        const SmithWatermanOptions options{true, kMaxMatrixExportCells};
        smith_waterman(std::string(200, 'A'), std::string(200, 'C'),
                       ScoringParameters(), options);
    } catch (const std::length_error&) {
        rejected_large_export = true;
    }
    check(rejected_large_export, "Engine should reject oversized matrix exports");
}

void test_validation_and_case_normalization() {
    check(normalize_dna_sequence("acgtn") == "ACGTN",
          "Lowercase DNA should normalize to uppercase");

    bool rejected_invalid_base = false;
    try {
        normalize_dna_sequence("ACGX");
    } catch (const std::invalid_argument&) {
        rejected_invalid_base = true;
    }
    check(rejected_invalid_base, "Invalid DNA base should be rejected");

    bool rejected_empty_sequence = false;
    try {
        normalize_dna_sequence("");
    } catch (const std::invalid_argument&) {
        rejected_empty_sequence = true;
    }
    check(rejected_empty_sequence, "Empty DNA sequence should be rejected");

    bool rejected_scoring = false;
    try {
        const ScoringParameters invalid{0, -1, -1};
        smith_waterman("A", "A", invalid);
    } catch (const std::invalid_argument&) {
        rejected_scoring = true;
    }
    check(rejected_scoring, "Non-positive match score should be rejected");
}

}  // namespace

int main() {
    try {
        test_exact_match();
        test_local_region();
        test_gap_alignment();
        test_mismatch_scoring();
        test_no_positive_match();
        test_unknown_base_behavior();
        test_optional_scoring_matrix_and_traceback();
        test_resource_and_export_limits();
        test_validation_and_case_normalization();
    } catch (const std::exception& error) {
        std::cerr << "Test failed: " << error.what() << '\n';
        return 1;
    }

    std::cout << "All Smith-Waterman tests passed.\n";
    return 0;
}
