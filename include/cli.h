#ifndef CLI_H
#define CLI_H

#include "smith_waterman.h"

#include <iosfwd>
#include <string>
#include <vector>

struct CliOptions {
    std::string task = "align";  // align | search
    std::string mode;            // defaulted per executable
    bool help = false;

    // Pairwise alignment
    std::string sequence1;
    std::string sequence2;
    bool has_sequence1 = false;
    bool has_sequence2 = false;
    bool export_matrix = false;
    std::size_t tile_size = 256;

    // Reference search
    std::string query;
    bool has_query = false;
    std::vector<std::string> libraries;
    int top = 10;
    bool both_strands = true;

    ScoringParameters scoring;
    int threads = 1;
};

// Parses argv. Sequence files (--seq1-file, --seq2-file, --query-file) are
// read immediately. Throws std::invalid_argument on malformed input.
CliOptions parse_cli(int argc, char* argv[]);

void print_usage(std::ostream& output, const std::string& program,
                 const std::string& modes);

#endif
