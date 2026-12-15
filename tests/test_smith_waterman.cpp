#include "reference_search.h"
#include "smith_waterman.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int checks_run = 0;

void check(bool condition, const std::string& message) {
    ++checks_run;
    if (!condition) {
        throw std::runtime_error(message);
    }
}

template <typename Exception, typename Function>
void check_throws(Function function, const std::string& message) {
    bool thrown = false;
    try {
        function();
    } catch (const Exception&) {
        thrown = true;
    }
    check(thrown, message);
}

bool same_alignment(const AlignmentResult& a, const AlignmentResult& b) {
    return a.score == b.score && a.aligned_sequence1 == b.aligned_sequence1 &&
           a.aligned_sequence2 == b.aligned_sequence2 && a.start1 == b.start1 &&
           a.end1 == b.end1 && a.start2 == b.start2 && a.end2 == b.end2 &&
           a.matches == b.matches && a.mismatches == b.mismatches && a.gaps == b.gaps;
}

std::string random_dna(std::mt19937& rng, std::size_t length, const std::string& alphabet) {
    std::uniform_int_distribution<std::size_t> pick(0, alphabet.size() - 1);
    std::string sequence(length, 'A');
    for (char& base : sequence) {
        base = alphabet[pick(rng)];
    }
    return sequence;
}

// ---------------------------------------------------------------- Phase 1

void test_exact_match() {
    const AlignmentResult result = smith_waterman("ACGT", "ACGT");
    check(result.score == 8, "Exact match should score 8");
    check(result.aligned_sequence1 == "ACGT", "Unexpected exact-match alignment 1");
    check(result.aligned_sequence2 == "ACGT", "Unexpected exact-match alignment 2");
    check(std::fabs(result.identity_percent - 100.0) < 0.000001,
          "Exact match identity should be 100 percent");
    check(result.start1 == 0 && result.end1 == 4 && result.start2 == 0 && result.end2 == 4,
          "Unexpected exact-match coordinates");
    check(result.computation_time_ms >= 0.0, "Computation time must be non-negative");
}

void test_local_region() {
    const AlignmentResult result = smith_waterman("TTACGTAA", "GGACGTCC");
    check(result.score == 8, "Local matching region should score 8");
    check(result.aligned_sequence1 == "ACGT", "Unexpected local alignment 1");
    check(result.aligned_sequence2 == "ACGT", "Unexpected local alignment 2");
    check(result.start1 == 2 && result.end1 == 6 && result.start2 == 2 && result.end2 == 6,
          "Unexpected local-alignment coordinates");
    check(std::fabs(result.query_coverage_percent - 50.0) < 1e-9,
          "Local region should cover 50 percent of sequence 1");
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

void test_plan_known_answer() {
    const ScoringParameters scoring{2, -1, -2};
    const AlignmentResult result = smith_waterman("ACGTACGT", "ACGTCGT", scoring);
    check(result.score == 12, "Known-answer case should score 12");
    check(result.aligned_sequence1 == "ACGTACGT", "Known-answer alignment 1");
    check(result.aligned_sequence2 == "ACGT-CGT", "Known-answer alignment 2");
    check(std::fabs(result.identity_percent - 87.5) < 1e-9, "Known-answer identity 87.5");
    check(result.alignment_length == 8 && result.matches == 7 && result.mismatches == 0 &&
              result.gaps == 1,
          "Known-answer statistics");
    check(std::fabs(result.query_coverage_percent - 100.0) < 1e-9, "Known-answer coverage");
}

void test_no_positive_match() {
    const AlignmentResult result = smith_waterman("AAAA", "TTTT");
    check(result.score == 0, "All-mismatch sequences should have score zero");
    check(result.aligned_sequence1.empty() && result.aligned_sequence2.empty(),
          "Zero-score alignment should be empty");
    check(result.identity_percent == 0.0, "Empty alignment identity should be zero");
    check(result.alignment_length == 0 && result.query_coverage_percent == 0.0,
          "Zero-score statistics");
}

void test_unknown_bases() {
    check(smith_waterman("NNNN", "NNNN").score == 0, "N must never score as a match");
    const AlignmentResult result = smith_waterman("ACNGT", "ACAGT");
    // AC (4) + N/A mismatch (-1) + GT (4) = 7
    check(result.score == 7, "N against A should score as a mismatch");
    check(result.matches == 4 && result.mismatches == 1, "N counted as mismatch");
    check(std::fabs(result.identity_percent - 80.0) < 1e-9, "N excluded from identity");
}

void test_validation_and_case_normalization() {
    check(normalize_dna_sequence("acgtn") == "ACGTN",
          "Lowercase DNA should normalize to uppercase");
    check_throws<std::invalid_argument>([] { normalize_dna_sequence("ACGX"); },
                                        "Invalid DNA base should be rejected");
    check_throws<std::invalid_argument>([] { normalize_dna_sequence(""); },
                                        "Empty DNA sequence should be rejected");
    check_throws<std::invalid_argument>(
        [] { smith_waterman("A", "A", ScoringParameters{0, -1, -1}); },
        "Non-positive match score should be rejected");
    check_throws<std::invalid_argument>(
        [] { smith_waterman("A", "A", ScoringParameters{2, 1, -1}); },
        "Positive mismatch should be rejected");
    check_throws<std::invalid_argument>(
        [] { smith_waterman("A", "A", ScoringParameters{101, -1, -1}); },
        "Out-of-range match should be rejected");
}

void test_limits() {
    check_throws<std::length_error>(
        [] { check_pairwise_limits(10000, 10000); },
        "Matrices above the cell limit should be rejected");
    check_throws<std::length_error>(
        [] {
            AlignmentOptions options;
            options.export_matrix = true;
            smith_waterman_serial(std::string(400, 'A'), "ACGT", ScoringParameters(), options);
        },
        "Large matrix export should be rejected");
}

void test_reverse_complement() {
    check(reverse_complement("AACGTN") == "NACGTT", "Reverse complement");
}

void test_matrix_export() {
    AlignmentOptions options;
    options.export_matrix = true;
    const AlignmentResult result =
        smith_waterman_serial("ACGTACGT", "ACGTCGT", ScoringParameters{2, -1, -2}, options);
    check(result.has_matrix && result.matrix_rows == 9 && result.matrix_columns == 8,
          "Matrix dimensions");
    const std::int32_t at_end =
        result.matrix[result.end1 * result.matrix_columns + result.end2];
    check(at_end == result.score, "Matrix value at the end cell equals the score");
    check(result.traceback_path.size() == result.alignment_length, "Path length");
    check(result.traceback_path.back().first == result.end1 &&
              result.traceback_path.back().second == result.end2,
          "Path ends at the best cell");
}

// ---------------------------------------------------------- Phase 4 / 5

void test_score_only_matches_full() {
    std::mt19937 rng(7);
    for (int trial = 0; trial < 200; ++trial) {
        const std::string alphabet = trial % 2 == 0 ? "ACGT" : "AC";
        const std::string a = random_dna(rng, 1 + rng() % 60, alphabet);
        const std::string b = random_dna(rng, 1 + rng() % 60, alphabet);
        const AlignmentResult full = smith_waterman(a, b);
        const LocalScore local = smith_waterman_score_only(a, b, ScoringParameters());
        check(full.score == local.score && full.end1 == local.end1 && full.end2 == local.end2,
              "Score-only pass must match the full engine (trial " + std::to_string(trial) + ")");
    }
}

void test_openmp_equivalence() {
    std::mt19937 rng(11);
    const int thread_counts[] = {1, 2, 4};
    const std::size_t tiles[] = {1, 3, 16, 256};
    for (int trial = 0; trial < 120; ++trial) {
        // Two-letter alphabets create many tied maxima, stressing tie-breaking.
        const std::string alphabet = trial % 3 == 0 ? "AC" : "ACGT";
        const std::string a = random_dna(rng, 1 + rng() % 90, alphabet);
        const std::string b = random_dna(rng, 1 + rng() % 90, alphabet);
        const ScoringParameters scoring{1 + static_cast<long long>(rng() % 3),
                                        -static_cast<long long>(rng() % 3),
                                        -1 - static_cast<long long>(rng() % 3)};
        const AlignmentResult serial =
            smith_waterman_serial(a, b, scoring, AlignmentOptions());
        AlignmentOptions options;
        options.threads = thread_counts[trial % 3];
        options.tile_size = tiles[trial % 4];
        const AlignmentResult parallel = smith_waterman_openmp(a, b, scoring, options);
        check(same_alignment(serial, parallel),
              "OpenMP wavefront must equal serial (trial " + std::to_string(trial) + ")");
    }
    // A larger case spanning many tiles.
    const std::string a = random_dna(rng, 1500, "ACGT");
    const std::string b = random_dna(rng, 1300, "ACGT");
    AlignmentOptions options;
    options.threads = 4;
    options.tile_size = 64;
    check(same_alignment(smith_waterman(a, b), smith_waterman_openmp(a, b, ScoringParameters(), options)),
          "OpenMP wavefront must equal serial on a 1500x1300 matrix");
}

std::vector<ReferenceRecord> make_library(std::mt19937& rng) {
    std::vector<ReferenceRecord> references;
    for (int i = 0; i < 12; ++i) {
        ReferenceRecord record;
        record.id = "REF" + std::to_string(i);
        record.sequence = random_dna(rng, 150 + rng() % 300, "ACGT");
        references.push_back(record);
    }
    return references;
}

void test_reference_search() {
    std::mt19937 rng(23);
    std::vector<ReferenceRecord> references = make_library(rng);
    // Duplicate of REF3 at index 12 creates an exact tie that must rank by index.
    references.push_back(ReferenceRecord{"REF12", "copy of REF3", references[3].sequence});
    const std::string query = references[3].sequence.substr(40, 80);
    const std::string query_rc = reverse_complement(query);
    std::vector<std::int32_t> indices;
    for (std::size_t i = 0; i < references.size(); ++i) {
        indices.push_back(static_cast<std::int32_t>(i));
    }
    const auto units = make_search_units(references, indices, true);
    check(units.size() == references.size() * 2, "Two orientations per reference");
    const auto serial = score_units_serial(query, query_rc, references, units, ScoringParameters());
    const auto parallel =
        score_units_openmp(query, query_rc, references, units, ScoringParameters(), 4);
    for (std::size_t i = 0; i < serial.size(); ++i) {
        check(serial[i].score == parallel[i].score && serial[i].end_query == parallel[i].end_query &&
                  serial[i].end_reference == parallel[i].end_reference,
              "OpenMP search scores must equal serial");
    }
    const auto hits = rank_and_refine(query, query_rc, references, serial, ScoringParameters(), 5);
    check(!hits.empty() && hits[0].record_index == 3, "Exact source ranks first");
    check(hits[1].record_index == 12, "Exact tie ranks by record index");
    check(hits[0].tied && hits[1].tied, "Tied hits are flagged");
    check(hits[0].alignment.score == 160 && hits[0].orientation == 0, "Exact query score");
    check(std::fabs(hits[0].alignment.identity_percent - 100.0) < 1e-9 &&
              std::fabs(hits[0].alignment.query_coverage_percent - 100.0) < 1e-9,
          "Exact query identity and coverage");
    check(hits[0].alignment.start2 == 40 && hits[0].alignment.end2 == 120,
          "Exact query reference coordinates");

    // Reverse-complement query must be found on the reverse orientation.
    const std::string reverse_query = reverse_complement(query);
    const auto reverse_scores = score_units_serial(reverse_query, reverse_complement(reverse_query),
                                                   references, units, ScoringParameters());
    const auto reverse_hits = rank_and_refine(reverse_query, reverse_complement(reverse_query),
                                              references, reverse_scores, ScoringParameters(), 3);
    check(reverse_hits[0].record_index == 3 && reverse_hits[0].orientation == 1,
          "Reverse-complement query matches in reverse orientation");
    check(reverse_hits[0].query_start == 0 && reverse_hits[0].query_end == 80,
          "Reverse-orientation query coordinates are reported on the forward strand");
}

void test_fasta_library() {
    const std::string path = "build/test_library.fasta";
    {
        std::ofstream output(path);
        output << ">ACC1.1 Example organism gene A\nacgtac\nGTNN\n\n>ACC2.1\nTTTT\n";
    }
    const auto records = read_fasta_library({path});
    check(records.size() == 2, "Two FASTA records");
    check(records[0].id == "ACC1.1" && records[0].description == "Example organism gene A",
          "FASTA header split");
    check(records[0].sequence == "ACGTACGTNN", "Multi-line, lowercase sequence normalized");
    {
        std::ofstream output(path);
        output << ">A\nACGT\n>A\nACGT\n";
    }
    check_throws<std::invalid_argument>([&] { read_fasta_library({path}); },
                                        "Duplicate identifiers rejected");
    {
        std::ofstream output(path);
        output << ">A\nACGU\n";
    }
    check_throws<std::invalid_argument>([&] { read_fasta_library({path}); },
                                        "Invalid library characters rejected");
    std::remove(path.c_str());

    ReferenceRecord big{"BIG", "", std::string(5000, 'A')};
    check_throws<std::length_error>(
        [&] { check_search_limits(std::string(6000, 'A'), {big}, true); },
        "Search query length limit");
}

}  // namespace

int main() {
    try {
        test_exact_match();
        test_local_region();
        test_gap_alignment();
        test_plan_known_answer();
        test_no_positive_match();
        test_unknown_bases();
        test_validation_and_case_normalization();
        test_limits();
        test_reverse_complement();
        test_matrix_export();
        test_score_only_matches_full();
        test_openmp_equivalence();
        test_reference_search();
        test_fasta_library();
    } catch (const std::exception& error) {
        std::cerr << "Test failed: " << error.what() << '\n';
        return 1;
    }

    std::cout << "All Smith-Waterman tests passed (" << checks_run << " checks).\n";
    return 0;
}
