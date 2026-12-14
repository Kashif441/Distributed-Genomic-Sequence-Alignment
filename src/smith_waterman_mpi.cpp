// genome_align_mpi: distributed-memory engines (MPI and hybrid MPI + OpenMP).
//
// Reference search
//   1. Rank 0 parses the request and the FASTA library.
//   2. The query and scoring parameters are broadcast.
//   3. Rank 0 assigns whole references to ranks with a longest-processing-
//      time-first heuristic (cost = reference length), which balances uneven
//      record sizes, and sends each rank only its own sequences.
//   4. Every rank scores its comparisons (forward and reverse complement);
//      in hybrid mode with OpenMP threads.
//   5. Scores are gathered with MPI_Gatherv; rank 0 merges, ranks
//      deterministically, refines the top hits and writes the only JSON.
//
// Pairwise alignment (distributed wavefront)
//   Columns of the scoring matrix are split into contiguous blocks, one per
//   rank. Rows are processed in chunks: rank r receives the last column of
//   rank r-1 for a chunk, computes its own block for that chunk and sends its
//   own last column to rank r+1. This pipelines the anti-diagonal dependency
//   across processes. The global maximum is reduced deterministically and the
//   traceback is passed leftwards from rank to rank until it reaches zero.

#include "cli.h"
#include "distributed.h"
#include "json_output.h"
#include "reference_search.h"
#include "smith_waterman.h"

#include <mpi.h>

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

const char* const kModes = "mpi|hybrid";
const int kRoot = 0;
const int kTagReferences = 10;
const int kTagBoundary = 20;
const int kTagTraceback = 30;

struct Config {
    int task = 0;  // 0 align, 1 search
    int hybrid = 0;
    int threads = 1;
    int both_strands = 1;
    int top = 10;
    long long match = 2;
    long long mismatch = -1;
    long long gap = -2;
    long long tile = 256;
};

void broadcast_string(std::string& value) {
    long long length = static_cast<long long>(value.size());
    MPI_Bcast(&length, 1, MPI_LONG_LONG, kRoot, MPI_COMM_WORLD);
    value.resize(static_cast<std::size_t>(length));
    if (length > 0) {
        MPI_Bcast(&value[0], static_cast<int>(length), MPI_CHAR, kRoot, MPI_COMM_WORLD);
    }
}

// Broadcasts rank 0's validation status; returns false everywhere on failure.
bool broadcast_status(bool ok) {
    int flag = ok ? 1 : 0;
    MPI_Bcast(&flag, 1, MPI_INT, kRoot, MPI_COMM_WORLD);
    return flag == 1;
}

ScoringParameters scoring_of(const Config& config) {
    ScoringParameters scoring;
    scoring.match = config.match;
    scoring.mismatch = config.mismatch;
    scoring.gap = config.gap;
    return scoring;
}

// ------------------------------------------------------------- search ----

int run_search(const Config& config, const CliOptions* options, int rank, int size) {
    const ScoringParameters scoring = scoring_of(config);
    const bool both = config.both_strands == 1;
    std::string query;
    std::vector<ReferenceRecord> references;

    bool ok = true;
    if (rank == kRoot) {
        try {
            query = normalize_dna_sequence(options->query);
            references = read_fasta_library(options->libraries);
            check_search_limits(query, references, both);
        } catch (const std::exception& error) {
            std::cerr << "Error: " << error.what() << '\n';
            ok = false;
        }
    }
    if (!broadcast_status(ok)) {
        return 1;
    }
    broadcast_string(query);
    const std::string query_rc = reverse_complement(query);

    MPI_Barrier(MPI_COMM_WORLD);
    const double start = MPI_Wtime();

    // --- distribute references (rank 0 -> every rank) ---
    std::vector<ReferenceRecord> local;
    std::vector<std::int32_t> local_to_global;
    if (rank == kRoot) {
        std::vector<std::int32_t> order(references.size());
        for (std::size_t i = 0; i < order.size(); ++i) {
            order[i] = static_cast<std::int32_t>(i);
        }
        std::stable_sort(order.begin(), order.end(), [&](std::int32_t a, std::int32_t b) {
            return references[a].sequence.size() > references[b].sequence.size();
        });
        std::vector<unsigned long long> load(static_cast<std::size_t>(size), 0);
        std::vector<std::vector<std::int32_t>> assigned(static_cast<std::size_t>(size));
        for (std::int32_t index : order) {
            const auto target = static_cast<std::size_t>(
                std::min_element(load.begin(), load.end()) - load.begin());
            assigned[target].push_back(index);
            load[target] += references[index].sequence.size();
        }
        for (int target = 1; target < size; ++target) {
            const std::vector<std::int32_t>& indices = assigned[static_cast<std::size_t>(target)];
            int count = static_cast<int>(indices.size());
            std::vector<long long> lengths;
            std::string packed;
            for (std::int32_t index : indices) {
                lengths.push_back(static_cast<long long>(references[index].sequence.size()));
                packed += references[index].sequence;
            }
            MPI_Send(&count, 1, MPI_INT, target, kTagReferences, MPI_COMM_WORLD);
            if (count > 0) {
                long long packed_size = static_cast<long long>(packed.size());
                MPI_Send(indices.data(), count, MPI_INT32_T, target, kTagReferences,
                         MPI_COMM_WORLD);
                MPI_Send(lengths.data(), count, MPI_LONG_LONG, target, kTagReferences,
                         MPI_COMM_WORLD);
                MPI_Send(&packed_size, 1, MPI_LONG_LONG, target, kTagReferences,
                         MPI_COMM_WORLD);
                MPI_Send(packed.data(), static_cast<int>(packed.size()), MPI_CHAR, target,
                         kTagReferences, MPI_COMM_WORLD);
            }
        }
        for (std::int32_t index : assigned[0]) {
            local.push_back(references[index]);
            local_to_global.push_back(index);
        }
    } else {
        int count = 0;
        MPI_Recv(&count, 1, MPI_INT, kRoot, kTagReferences, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        if (count > 0) {
            local_to_global.resize(static_cast<std::size_t>(count));
            std::vector<long long> lengths(static_cast<std::size_t>(count));
            long long packed_size = 0;
            MPI_Recv(local_to_global.data(), count, MPI_INT32_T, kRoot, kTagReferences,
                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Recv(lengths.data(), count, MPI_LONG_LONG, kRoot, kTagReferences,
                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Recv(&packed_size, 1, MPI_LONG_LONG, kRoot, kTagReferences, MPI_COMM_WORLD,
                     MPI_STATUS_IGNORE);
            std::string packed(static_cast<std::size_t>(packed_size), '\0');
            MPI_Recv(&packed[0], static_cast<int>(packed_size), MPI_CHAR, kRoot,
                     kTagReferences, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            std::size_t offset = 0;
            for (long long length : lengths) {
                ReferenceRecord record;
                record.sequence = packed.substr(offset, static_cast<std::size_t>(length));
                offset += static_cast<std::size_t>(length);
                local.push_back(std::move(record));
            }
        }
    }

    // --- rank-local computation ---
    std::vector<std::int32_t> local_indices(local.size());
    for (std::size_t i = 0; i < local.size(); ++i) {
        local_indices[i] = static_cast<std::int32_t>(i);
    }
    const double compute_start = MPI_Wtime();
    const std::vector<SearchUnit> units = make_search_units(local, local_indices, both);
    std::vector<UnitScore> scores =
        rank_local_score(query, query_rc, local, units, scoring, config.threads);
    unsigned long long cells = 0;
    for (UnitScore& score : scores) {
        score.record_index = local_to_global[static_cast<std::size_t>(score.record_index)];
        cells += score.cells;
    }
    const double compute_ms = (MPI_Wtime() - compute_start) * 1000.0;

    // --- gather scores and per-rank load ---
    const int byte_count = static_cast<int>(scores.size() * sizeof(UnitScore));
    std::vector<int> byte_counts(static_cast<std::size_t>(size), 0);
    MPI_Gather(&byte_count, 1, MPI_INT, byte_counts.data(), 1, MPI_INT, kRoot,
               MPI_COMM_WORLD);
    std::vector<int> displacements(static_cast<std::size_t>(size), 0);
    std::vector<UnitScore> all_scores;
    if (rank == kRoot) {
        int total = 0;
        for (int r = 0; r < size; ++r) {
            displacements[static_cast<std::size_t>(r)] = total;
            total += byte_counts[static_cast<std::size_t>(r)];
        }
        all_scores.resize(static_cast<std::size_t>(total) / sizeof(UnitScore));
    }
    MPI_Gatherv(scores.data(), byte_count, MPI_BYTE, all_scores.data(), byte_counts.data(),
                displacements.data(), MPI_BYTE, kRoot, MPI_COMM_WORLD);

    std::vector<double> rank_ms(static_cast<std::size_t>(size), 0.0);
    std::vector<unsigned long long> rank_cells(static_cast<std::size_t>(size), 0);
    std::vector<unsigned long long> rank_units(static_cast<std::size_t>(size), 0);
    unsigned long long unit_count = units.size();
    MPI_Gather(&compute_ms, 1, MPI_DOUBLE, rank_ms.data(), 1, MPI_DOUBLE, kRoot,
               MPI_COMM_WORLD);
    MPI_Gather(&cells, 1, MPI_UNSIGNED_LONG_LONG, rank_cells.data(), 1,
               MPI_UNSIGNED_LONG_LONG, kRoot, MPI_COMM_WORLD);
    MPI_Gather(&unit_count, 1, MPI_UNSIGNED_LONG_LONG, rank_units.data(), 1,
               MPI_UNSIGNED_LONG_LONG, kRoot, MPI_COMM_WORLD);
    const double scored = MPI_Wtime();

    if (rank != kRoot) {
        return 0;
    }

    // Merge in a fixed order so ranking never depends on arrival order.
    std::sort(all_scores.begin(), all_scores.end(), [](const UnitScore& a, const UnitScore& b) {
        if (a.record_index != b.record_index) {
            return a.record_index < b.record_index;
        }
        return a.orientation < b.orientation;
    });
    const std::vector<SearchHit> hits =
        rank_and_refine(query, query_rc, references, all_scores, scoring, config.top);
    const double finished = MPI_Wtime();

    SearchSummary summary;
    summary.mode = config.hybrid ? "hybrid" : "mpi";
    summary.threads = config.threads;
    summary.processes = size;
    summary.query_length = query.size();
    summary.references = references.size();
    summary.units = all_scores.size();
    for (const UnitScore& score : all_scores) {
        summary.cells += score.cells;
    }
    summary.both_strands = both;
    summary.top = config.top;
    summary.library_paths = options->libraries;
    summary.scoring_ms = (scored - start) * 1000.0;
    summary.refinement_ms = (finished - scored) * 1000.0;
    summary.total_ms = (finished - start) * 1000.0;
    summary.rank_compute_ms = rank_ms;
    summary.rank_cells = rank_cells;
    for (unsigned long long count : rank_units) {
        summary.rank_units.push_back(static_cast<std::size_t>(count));
    }
    write_search_json(std::cout, scoring, summary, references, hits);
    return 0;
}

// ----------------------------------------------------------- pairwise ----

struct TracebackMessage {
    long long type = 0;  // 0 = stopped (final), 1 = continue on the left
    long long row = 0;
    long long column = 0;
    long long length = 0;
};

void send_traceback(int target, const TracebackMessage& header, const std::string& a1,
                    const std::string& a2) {
    MPI_Send(&header, 4, MPI_LONG_LONG, target, kTagTraceback, MPI_COMM_WORLD);
    if (header.length > 0) {
        MPI_Send(a1.data(), static_cast<int>(a1.size()), MPI_CHAR, target, kTagTraceback,
                 MPI_COMM_WORLD);
        MPI_Send(a2.data(), static_cast<int>(a2.size()), MPI_CHAR, target, kTagTraceback,
                 MPI_COMM_WORLD);
    }
}

TracebackMessage receive_traceback(int source, std::string& a1, std::string& a2) {
    TracebackMessage header;
    MPI_Recv(&header, 4, MPI_LONG_LONG, source, kTagTraceback, MPI_COMM_WORLD,
             MPI_STATUS_IGNORE);
    a1.assign(static_cast<std::size_t>(header.length), '\0');
    a2.assign(static_cast<std::size_t>(header.length), '\0');
    if (header.length > 0) {
        MPI_Recv(&a1[0], static_cast<int>(header.length), MPI_CHAR, source, kTagTraceback,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        MPI_Recv(&a2[0], static_cast<int>(header.length), MPI_CHAR, source, kTagTraceback,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }
    return header;
}

int run_align(const Config& config, const CliOptions* options, int rank, int size) {
    const ScoringParameters scoring = scoring_of(config);
    std::string sequence1;
    std::string sequence2;
    bool ok = true;
    if (rank == kRoot) {
        try {
            validate_scoring(scoring);
            sequence1 = normalize_dna_sequence(options->sequence1);
            sequence2 = normalize_dna_sequence(options->sequence2);
            check_pairwise_limits(sequence1.size(), sequence2.size());
            if (options->export_matrix) {
                throw std::invalid_argument(
                    "Matrix export is not available for distributed execution because "
                    "the matrix is partitioned across ranks; use --mode serial or openmp");
            }
        } catch (const std::exception& error) {
            std::cerr << "Error: " << error.what() << '\n';
            ok = false;
        }
    }
    if (!broadcast_status(ok)) {
        return 1;
    }
    broadcast_string(sequence1);
    broadcast_string(sequence2);

    const std::size_t n = sequence1.size();
    const std::size_t m = sequence2.size();
    const int active = static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(size), m));
    const std::size_t base = m / static_cast<std::size_t>(active);
    const std::size_t extra = m % static_cast<std::size_t>(active);
    const bool participates = rank < active;
    const std::size_t r = static_cast<std::size_t>(rank);
    const std::size_t width = participates ? base + (r < extra ? 1 : 0) : 0;
    const std::size_t first_column = participates ? 1 + r * base + std::min(r, extra) : 0;
    const std::size_t ld = width + 1;
    const std::size_t chunk = static_cast<std::size_t>(config.tile);
    const sw::IntScoring s = sw::to_int_scoring(scoring);

    MPI_Barrier(MPI_COMM_WORLD);
    const double start = MPI_Wtime();

    std::vector<std::int32_t> H;
    std::vector<std::uint8_t> D;
    sw::BestCell best;
    if (participates) {
        H.assign((n + 1) * ld, 0);
        D.assign((n + 1) * ld, sw::kStop);
        std::vector<std::int32_t> boundary;
        const char* block = sequence2.data() + (first_column - 1);
        for (std::size_t row_begin = 1; row_begin <= n; row_begin += chunk) {
            const std::size_t row_end = std::min(row_begin + chunk, n + 1);
            const int count = static_cast<int>(row_end - row_begin);
            boundary.resize(static_cast<std::size_t>(count));
            if (rank > 0) {
                MPI_Recv(boundary.data(), count, MPI_INT32_T, rank - 1, kTagBoundary,
                         MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                for (int i = 0; i < count; ++i) {
                    H[(row_begin + static_cast<std::size_t>(i)) * ld] = boundary[static_cast<std::size_t>(i)];
                }
            }
            rank_compute_chunk(H.data(), D.data(), ld, sequence1.data(), block, row_begin,
                               row_end, width, s, config.threads, 64, best);
            if (rank + 1 < active) {
                for (int i = 0; i < count; ++i) {
                    boundary[static_cast<std::size_t>(i)] =
                        H[(row_begin + static_cast<std::size_t>(i)) * ld + width];
                }
                MPI_Send(boundary.data(), count, MPI_INT32_T, rank + 1, kTagBoundary,
                         MPI_COMM_WORLD);
            }
        }
    }
    const double compute_ms = (MPI_Wtime() - start) * 1000.0;

    // --- deterministic global maximum ---
    long long mine[3] = {best.score, static_cast<long long>(best.row),
                         static_cast<long long>(best.column == 0 ? 0 : best.column + first_column - 1)};
    std::vector<long long> all(static_cast<std::size_t>(size) * 3, 0);
    MPI_Allgather(mine, 3, MPI_LONG_LONG, all.data(), 3, MPI_LONG_LONG, MPI_COMM_WORLD);
    sw::BestCell global;
    int owner = -1;
    for (int k = 0; k < size; ++k) {
        sw::BestCell candidate;
        candidate.score = static_cast<std::int32_t>(all[static_cast<std::size_t>(k) * 3]);
        candidate.row = static_cast<std::size_t>(all[static_cast<std::size_t>(k) * 3 + 1]);
        candidate.column = static_cast<std::size_t>(all[static_cast<std::size_t>(k) * 3 + 2]);
        if (sw::is_better(candidate, global)) {
            global = candidate;
            owner = k;
        }
    }

    // --- distributed traceback, passed leftwards ---
    std::string a1;
    std::string a2;
    TracebackMessage state;
    state.type = 0;
    state.row = static_cast<long long>(global.row);
    state.column = static_cast<long long>(global.column);
    bool tracing = false;
    if (owner >= 0 && rank <= owner) {
        if (rank == owner) {
            tracing = true;
        } else {
            state = receive_traceback(rank + 1, a1, a2);
            tracing = state.type == 1;
        }
    }
    if (tracing) {
        std::size_t row = static_cast<std::size_t>(state.row);
        std::size_t column = static_cast<std::size_t>(state.column);
        state.type = 0;
        while (row > 0 && column > 0) {
            if (column < first_column) {
                state.type = 1;  // the next cell belongs to rank - 1
                break;
            }
            const std::size_t local_column = column - first_column + 1;
            if (H[row * ld + local_column] <= 0) {
                break;
            }
            const std::uint8_t direction = D[row * ld + local_column];
            if (direction == sw::kDiagonal) {
                a1.push_back(sequence1[row - 1]);
                a2.push_back(sequence2[column - 1]);
                --row;
                --column;
            } else if (direction == sw::kUp) {
                a1.push_back(sequence1[row - 1]);
                a2.push_back('-');
                --row;
            } else if (direction == sw::kLeft) {
                a1.push_back('-');
                a2.push_back(sequence2[column - 1]);
                --column;
            } else {
                break;
            }
        }
        state.row = static_cast<long long>(row);
        state.column = static_cast<long long>(column);
    }
    if (owner >= 0 && rank <= owner && rank > 0) {
        state.length = static_cast<long long>(a1.size());
        send_traceback(rank - 1, state, a1, a2);  // continue, or forward the final result
    }

    std::vector<double> rank_ms(static_cast<std::size_t>(size), 0.0);
    MPI_Gather(&compute_ms, 1, MPI_DOUBLE, rank_ms.data(), 1, MPI_DOUBLE, kRoot,
               MPI_COMM_WORLD);
    const double finished = MPI_Wtime();
    if (rank != kRoot) {
        return 0;
    }

    AlignmentResult result;
    result.sequence1_length = n;
    result.sequence2_length = m;
    result.score = global.score;
    result.end1 = global.row;
    result.end2 = global.column;
    if (owner >= 0) {
        result.start1 = static_cast<std::size_t>(state.row);
        result.start2 = static_cast<std::size_t>(state.column);
        result.aligned_sequence1.assign(a1.rbegin(), a1.rend());
        result.aligned_sequence2.assign(a2.rbegin(), a2.rend());
    } else {
        result.end1 = 0;
        result.end2 = 0;
    }
    finalize_alignment_statistics(result);
    result.computation_time_ms = (finished - start) * 1000.0;

    EngineInfo engine;
    engine.mode = config.hybrid ? "hybrid" : "mpi";
    engine.threads = config.threads;
    engine.processes = size;
    write_alignment_json(std::cout, sequence1, sequence2, scoring, result, engine);
    return 0;
}

}  // namespace

int main(int argc, char* argv[]) {
    int provided = 0;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    int rank = 0;
    int size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    Config config;
    CliOptions options;
    bool ok = true;
    bool help = false;
    if (rank == kRoot) {
        try {
            options = parse_cli(argc, argv);
            help = options.help;
            if (!help) {
                if (options.mode.empty()) {
                    options.mode = "mpi";
                }
                if (options.mode != "mpi" && options.mode != "hybrid") {
                    throw std::invalid_argument(
                        "genome_align_mpi supports --mode mpi or hybrid");
                }
                if (options.mode == "mpi" && options.threads != 1) {
                    throw std::invalid_argument(
                        "--mode mpi uses one thread per process; use --mode hybrid for "
                        "--threads > 1");
                }
                if (options.mode == "hybrid" && provided < MPI_THREAD_FUNNELED) {
                    throw std::runtime_error(
                        "The MPI library does not provide MPI_THREAD_FUNNELED");
                }
                const unsigned hardware = std::thread::hardware_concurrency();
                if (hardware > 0 &&
                    static_cast<unsigned>(size) * static_cast<unsigned>(options.threads) >
                        hardware) {
                    throw std::invalid_argument(
                        "processes x threads = " + std::to_string(size * options.threads) +
                        " exceeds the " + std::to_string(hardware) +
                        " available CPUs (oversubscription refused)");
                }
                config.task = options.task == "search" ? 1 : 0;
                config.hybrid = options.mode == "hybrid" ? 1 : 0;
                config.threads = options.threads;
                config.both_strands = options.both_strands ? 1 : 0;
                config.top = options.top;
                config.match = options.scoring.match;
                config.mismatch = options.scoring.mismatch;
                config.gap = options.scoring.gap;
                config.tile = static_cast<long long>(options.tile_size);
            }
        } catch (const std::exception& error) {
            std::cerr << "Error: " << error.what() << '\n';
            print_usage(std::cerr, "genome_align_mpi", kModes);
            ok = false;
        }
        if (help) {
            print_usage(std::cout, "genome_align_mpi", kModes);
        }
    }
    int status[2] = {ok ? 1 : 0, help ? 1 : 0};
    MPI_Bcast(status, 2, MPI_INT, kRoot, MPI_COMM_WORLD);
    if (status[0] == 0 || status[1] == 1) {
        MPI_Finalize();
        return status[0] == 0 ? 1 : 0;
    }
    MPI_Bcast(&config, static_cast<int>(sizeof(Config)), MPI_BYTE, kRoot, MPI_COMM_WORLD);

    int exit_code = 0;
    try {
        exit_code = config.task == 1 ? run_search(config, &options, rank, size)
                                     : run_align(config, &options, rank, size);
    } catch (const std::exception& error) {
        // A failure after work has been distributed cannot be negotiated
        // safely, so all ranks are terminated rather than left deadlocked.
        std::cerr << "Error: " << error.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
    return exit_code;
}
