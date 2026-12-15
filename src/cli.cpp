#include "cli.h"
#include "reference_search.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace {

long long parse_integer(const std::string& value, const std::string& option) {
    std::size_t parsed_characters = 0;
    long long number = 0;
    try {
        number = std::stoll(value, &parsed_characters);
    } catch (const std::exception&) {
        throw std::invalid_argument("Invalid integer for " + option + ": " + value);
    }
    if (parsed_characters != value.size()) {
        throw std::invalid_argument("Invalid integer for " + option + ": " + value);
    }
    return number;
}

}  // namespace

void print_usage(std::ostream& output, const std::string& program,
                 const std::string& modes) {
    output << "Usage:\n"
           << "  " << program << " [align] --seq1 DNA --seq2 DNA [options]\n"
           << "  " << program << " search --query DNA --library FASTA [--library FASTA ...] [options]\n"
           << "\nScoring:   --match N (2)  --mismatch N (-1)  --gap N (-2)\n"
           << "Engine:    --mode " << modes << "  --threads N (1)\n"
           << "Align:     --seq1-file F  --seq2-file F  --export-matrix  --tile N (256)\n"
           << "Search:    --query-file F  --top N (10)  --strand both|forward (both)\n"
           << "DNA alphabet: A, C, G, T, N (case-insensitive). N never scores as a match.\n";
}

CliOptions parse_cli(int argc, char* argv[]) {
    CliOptions options;
    int first = 1;
    if (argc > 1) {
        const std::string task = argv[1];
        if (task == "align" || task == "search") {
            options.task = task;
            first = 2;
        }
    }

    for (int i = first; i < argc; ++i) {
        const std::string option = argv[i];
        if (option == "--help" || option == "-h") {
            options.help = true;
            return options;
        }
        if (option == "--export-matrix") {
            options.export_matrix = true;
            continue;
        }
        if (i + 1 >= argc) {
            throw std::invalid_argument("Missing value for " + option);
        }

        const std::string value = argv[++i];
        if (option == "--seq1") {
            options.sequence1 = value;
            options.has_sequence1 = true;
        } else if (option == "--seq2") {
            options.sequence2 = value;
            options.has_sequence2 = true;
        } else if (option == "--seq1-file") {
            options.sequence1 = read_sequence_file(value);
            options.has_sequence1 = true;
        } else if (option == "--seq2-file") {
            options.sequence2 = read_sequence_file(value);
            options.has_sequence2 = true;
        } else if (option == "--query") {
            options.query = value;
            options.has_query = true;
        } else if (option == "--query-file") {
            options.query = read_sequence_file(value);
            options.has_query = true;
        } else if (option == "--library") {
            options.libraries.push_back(value);
        } else if (option == "--match") {
            options.scoring.match = parse_integer(value, option);
        } else if (option == "--mismatch") {
            options.scoring.mismatch = parse_integer(value, option);
        } else if (option == "--gap") {
            options.scoring.gap = parse_integer(value, option);
        } else if (option == "--mode") {
            options.mode = value;
        } else if (option == "--threads") {
            const long long threads = parse_integer(value, option);
            if (threads < 1 || threads > genome_limits::kMaxThreads) {
                throw std::invalid_argument("--threads must be between 1 and " +
                                            std::to_string(genome_limits::kMaxThreads));
            }
            options.threads = static_cast<int>(threads);
        } else if (option == "--tile") {
            const long long tile = parse_integer(value, option);
            if (tile < 1 || tile > 4096) {
                throw std::invalid_argument("--tile must be between 1 and 4096");
            }
            options.tile_size = static_cast<std::size_t>(tile);
        } else if (option == "--top") {
            const long long top = parse_integer(value, option);
            if (top < 1 || top > genome_limits::kMaxTopHits) {
                throw std::invalid_argument("--top must be between 1 and " +
                                            std::to_string(genome_limits::kMaxTopHits));
            }
            options.top = static_cast<int>(top);
        } else if (option == "--strand") {
            if (value != "both" && value != "forward") {
                throw std::invalid_argument("--strand must be both or forward");
            }
            options.both_strands = value == "both";
        } else {
            throw std::invalid_argument("Unknown option: " + option);
        }
    }

    if (options.task == "align" && (!options.has_sequence1 || !options.has_sequence2)) {
        throw std::invalid_argument("Both --seq1 and --seq2 are required");
    }
    if (options.task == "search") {
        if (!options.has_query) {
            throw std::invalid_argument("search requires --query or --query-file");
        }
        if (options.libraries.empty()) {
            throw std::invalid_argument("search requires at least one --library FASTA file");
        }
    }
    return options;
}
