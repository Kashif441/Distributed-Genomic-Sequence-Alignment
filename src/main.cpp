#include "smith_waterman.h"

#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

void print_usage(std::ostream& output) {
    output << "Usage: genome_align --seq1 DNA --seq2 DNA "
              "[--match N] [--mismatch N] [--gap N] [--include-matrix]\n"
              "Defaults: --match 2 --mismatch -1 --gap -2\n"
              "DNA alphabet: A, C, G, T, N (case-insensitive)\n"
              "Limits: 100,000 bases per sequence, 4,000,000 matrix cells; "
              "optional matrix export is limited to 40,000 cells.\n";
}

long long parse_score(const std::string& value, const std::string& option) {
    std::size_t parsed_characters = 0;
    long long score = 0;
    try {
        score = std::stoll(value, &parsed_characters);
    } catch (const std::exception&) {
        throw std::invalid_argument("Invalid integer for " + option + ": " + value);
    }
    if (parsed_characters != value.size()) {
        throw std::invalid_argument("Invalid integer for " + option + ": " + value);
    }
    return score;
}

void write_json_string(std::ostream& output, const std::string& value) {
    output << '"';
    for (char character : value) {
        if (character == '"' || character == '\\') {
            output << '\\';
        }
        output << character;
    }
    output << '"';
}

}  // namespace

int main(int argc, char* argv[]) {
    std::string sequence1;
    std::string sequence2;
    bool has_sequence1 = false;
    bool has_sequence2 = false;
    bool include_matrix = false;
    ScoringParameters scoring;

    try {
        for (int i = 1; i < argc; ++i) {
            const std::string option = argv[i];
            if (option == "--help" || option == "-h") {
                print_usage(std::cout);
                return 0;
            }
            if (option == "--include-matrix") {
                include_matrix = true;
                continue;
            }
            if (i + 1 >= argc) {
                throw std::invalid_argument("Missing value for " + option);
            }

            const std::string value = argv[++i];
            if (option == "--seq1") {
                sequence1 = value;
                has_sequence1 = true;
            } else if (option == "--seq2") {
                sequence2 = value;
                has_sequence2 = true;
            } else if (option == "--match") {
                scoring.match = parse_score(value, option);
            } else if (option == "--mismatch") {
                scoring.mismatch = parse_score(value, option);
            } else if (option == "--gap") {
                scoring.gap = parse_score(value, option);
            } else {
                throw std::invalid_argument("Unknown option: " + option);
            }
        }

        if (!has_sequence1 || !has_sequence2) {
            throw std::invalid_argument("Both --seq1 and --seq2 are required");
        }

        const std::string normalized_sequence1 = normalize_dna_sequence(sequence1);
        const std::string normalized_sequence2 = normalize_dna_sequence(sequence2);
        SmithWatermanOptions options;
        options.include_matrix = include_matrix;
        const AlignmentResult result =
            smith_waterman(normalized_sequence1, normalized_sequence2, scoring, options);

        std::cout << std::fixed << std::setprecision(6);
        std::cout << "{\n  \"sequence1\": ";
        write_json_string(std::cout, normalized_sequence1);
        std::cout << ",\n  \"sequence2\": ";
        write_json_string(std::cout, normalized_sequence2);
        std::cout << ",\n  \"scoring\": {\"match\": " << scoring.match
                  << ", \"mismatch\": " << scoring.mismatch
                  << ", \"gap\": " << scoring.gap << "},\n"
                  << "  \"score\": " << result.score << ",\n"
                  << "  \"aligned_sequence1\": ";
        write_json_string(std::cout, result.aligned_sequence1);
        std::cout << ",\n  \"aligned_sequence2\": ";
        write_json_string(std::cout, result.aligned_sequence2);
        std::cout << ",\n  \"start1\": " << result.start1
                  << ",\n  \"end1\": " << result.end1
                  << ",\n  \"start2\": " << result.start2
                  << ",\n  \"end2\": " << result.end2
                  << ",\n  \"identity_percent\": " << result.identity_percent
                  << ",\n  \"computation_time_ms\": "
                  << result.computation_time_ms;

        if (include_matrix) {
            std::cout << ",\n  \"scoring_matrix\": [";
            for (std::size_t row = 0; row < result.matrix_rows; ++row) {
                if (row != 0) {
                    std::cout << ", ";
                }
                std::cout << '[';
                for (std::size_t column = 0; column < result.matrix_columns; ++column) {
                    if (column != 0) {
                        std::cout << ", ";
                    }
                    std::cout << result.scoring_matrix[
                        row * result.matrix_columns + column];
                }
                std::cout << ']';
            }
            std::cout << "],\n  \"traceback_path\": [";
            for (std::size_t i = 0; i < result.traceback_path.size(); ++i) {
                if (i != 0) {
                    std::cout << ", ";
                }
                std::cout << '[' << result.traceback_path[i].first << ", "
                          << result.traceback_path[i].second << ']';
            }
            std::cout << ']';
        }
        std::cout << "\n}\n";
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        print_usage(std::cerr);
        return 1;
    }

    return 0;
}