// genome_align: shared-memory executable (serial and OpenMP engines).

#include "cli.h"
#include "json_output.h"
#include "reference_search.h"
#include "smith_waterman.h"

#include <chrono>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

const char* const kModes = "serial|openmp";

int run_align(const CliOptions& options) {
    AlignmentOptions alignment_options;
    alignment_options.export_matrix = options.export_matrix;
    alignment_options.threads = options.threads;
    alignment_options.tile_size = options.tile_size;

    EngineInfo engine;
    engine.mode = options.mode;
    engine.threads = options.mode == "openmp" ? options.threads : 1;

    const AlignmentResult result =
        options.mode == "openmp"
            ? smith_waterman_openmp(options.sequence1, options.sequence2,
                                    options.scoring, alignment_options)
            : smith_waterman_serial(options.sequence1, options.sequence2,
                                    options.scoring, alignment_options);
    write_alignment_json(std::cout, normalize_dna_sequence(options.sequence1),
                         normalize_dna_sequence(options.sequence2), options.scoring,
                         result, engine);
    return 0;
}

int run_search(const CliOptions& options) {
    validate_scoring(options.scoring);
    const std::string query = normalize_dna_sequence(options.query);
    const std::string query_rc = reverse_complement(query);
    const std::vector<ReferenceRecord> references = read_fasta_library(options.libraries);
    check_search_limits(query, references, options.both_strands);

    std::vector<std::int32_t> indices(references.size());
    for (std::size_t i = 0; i < references.size(); ++i) {
        indices[i] = static_cast<std::int32_t>(i);
    }
    const std::vector<SearchUnit> units =
        make_search_units(references, indices, options.both_strands);

    const auto start = std::chrono::steady_clock::now();
    const std::vector<UnitScore> scores =
        options.mode == "openmp"
            ? score_units_openmp(query, query_rc, references, units, options.scoring,
                                 options.threads)
            : score_units_serial(query, query_rc, references, units, options.scoring);
    const auto scored = std::chrono::steady_clock::now();
    const std::vector<SearchHit> hits =
        rank_and_refine(query, query_rc, references, scores, options.scoring, options.top);
    const auto finished = std::chrono::steady_clock::now();

    SearchSummary summary;
    summary.mode = options.mode;
    summary.threads = options.mode == "openmp" ? options.threads : 1;
    summary.processes = 1;
    summary.query_length = query.size();
    summary.references = references.size();
    summary.units = units.size();
    for (const UnitScore& score : scores) {
        summary.cells += score.cells;
    }
    summary.both_strands = options.both_strands;
    summary.top = options.top;
    summary.library_paths = options.libraries;
    summary.scoring_ms = std::chrono::duration<double, std::milli>(scored - start).count();
    summary.refinement_ms =
        std::chrono::duration<double, std::milli>(finished - scored).count();
    summary.total_ms = std::chrono::duration<double, std::milli>(finished - start).count();
    write_search_json(std::cout, options.scoring, summary, references, hits);
    return 0;
}

}  // namespace

int main(int argc, char* argv[]) {
    try {
        CliOptions options = parse_cli(argc, argv);
        if (options.help) {
            print_usage(std::cout, "genome_align", kModes);
            return 0;
        }
        if (options.mode.empty()) {
            options.mode = "serial";
        }
        if (options.mode != "serial" && options.mode != "openmp") {
            throw std::invalid_argument(
                "genome_align supports --mode serial or openmp; use genome_align_mpi "
                "for mpi and hybrid");
        }
        if (options.mode == "serial" && options.threads != 1) {
            throw std::invalid_argument("--threads requires --mode openmp");
        }
        return options.task == "search" ? run_search(options) : run_align(options);
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        print_usage(std::cerr, "genome_align", kModes);
        return 1;
    }
}
