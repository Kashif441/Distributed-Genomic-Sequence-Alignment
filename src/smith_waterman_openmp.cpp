// OpenMP shared-memory engines.
//
// Pairwise alignment: blocked anti-diagonal wavefront. The matrix is split
// into tiles; every tile on the same tile anti-diagonal depends only on tiles
// of earlier anti-diagonals, so they are computed concurrently. The implicit
// barrier of `omp for` separates anti-diagonals. Each tile records its own
// best cell; the global maximum is reduced afterwards in a fixed order, so the
// selected cell (and therefore the traceback) is identical to the serial run.
//
// Reference search: independent query-versus-reference comparisons are
// distributed over threads with dynamic scheduling (largest first). Each
// result is written to its own slot, so no locking is required.

#include "reference_search.h"
#include "smith_waterman.h"
#include "sw_kernels.h"

#include <omp.h>

#include <algorithm>
#include <chrono>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int checked_threads(int threads) {
    if (threads < 1 || threads > genome_limits::kMaxThreads) {
        throw std::invalid_argument("Thread count must be between 1 and " +
                                    std::to_string(genome_limits::kMaxThreads));
    }
    return threads;
}

}  // namespace

AlignmentResult smith_waterman_openmp(const std::string& input_sequence1,
                                      const std::string& input_sequence2,
                                      const ScoringParameters& scoring,
                                      const AlignmentOptions& options) {
    validate_scoring(scoring);
    const int threads = checked_threads(options.threads);
    const std::string sequence1 = normalize_dna_sequence(input_sequence1);
    const std::string sequence2 = normalize_dna_sequence(input_sequence2);
    check_pairwise_limits(sequence1.size(), sequence2.size());
    if (options.export_matrix) {
        sw::check_matrix_export_limits(sequence1.size() + 1, sequence2.size() + 1);
    }
    if (options.tile_size < 1 || options.tile_size > 4096) {
        throw std::invalid_argument("Tile size must be between 1 and 4096");
    }

    const auto start_time = std::chrono::steady_clock::now();
    const std::size_t n = sequence1.size();
    const std::size_t m = sequence2.size();
    const std::size_t rows = n + 1;
    const std::size_t columns = m + 1;
    std::vector<std::int32_t> H(rows * columns, 0);
    std::vector<std::uint8_t> D(rows * columns, sw::kStop);

    const std::size_t tile = options.tile_size;
    const std::size_t tile_rows = (n + tile - 1) / tile;
    const std::size_t tile_columns = (m + tile - 1) / tile;
    std::vector<sw::BestCell> tile_best(tile_rows * tile_columns);
    const sw::IntScoring s = sw::to_int_scoring(scoring);
    const long long diagonals = static_cast<long long>(tile_rows + tile_columns) - 1;

#pragma omp parallel num_threads(threads)
    {
        for (long long d = 0; d < diagonals; ++d) {
            const long long first =
                std::max<long long>(0, d - static_cast<long long>(tile_columns) + 1);
            const long long last =
                std::min<long long>(d, static_cast<long long>(tile_rows) - 1);
            // Tiles on one anti-diagonal are independent; the implicit
            // barrier at the end of this loop orders the anti-diagonals.
#pragma omp for schedule(dynamic, 1)
            for (long long ti = first; ti <= last; ++ti) {
                const std::size_t tj = static_cast<std::size_t>(d - ti);
                const std::size_t r0 = static_cast<std::size_t>(ti) * tile + 1;
                const std::size_t c0 = tj * tile + 1;
                const std::size_t r1 = std::min(r0 + tile, rows);
                const std::size_t c1 = std::min(c0 + tile, columns);
                sw::BestCell local;
                sw::compute_block(H.data(), D.data(), columns, sequence1.data(),
                                  sequence2.data(), r0, r1, c0, c1, s, local);
                tile_best[static_cast<std::size_t>(ti) * tile_columns + tj] = local;
            }
        }
    }

    // Deterministic reduction (independent of thread timing).
    sw::BestCell best;
    for (const sw::BestCell& candidate : tile_best) {
        if (sw::is_better(candidate, best)) {
            best = candidate;
        }
    }

    AlignmentResult result;
    result.sequence1_length = n;
    result.sequence2_length = m;
    sw::traceback(H.data(), D.data(), columns, sequence1, sequence2, best,
                  options.export_matrix, result);
    finalize_alignment_statistics(result);
    sw::export_matrix_if_requested(H.data(), rows, columns, options.export_matrix, result);

    const auto end_time = std::chrono::steady_clock::now();
    result.computation_time_ms =
        std::chrono::duration<double, std::milli>(end_time - start_time).count();
    return result;
}

std::vector<UnitScore> score_units_openmp(const std::string& query,
                                          const std::string& query_rc,
                                          const std::vector<ReferenceRecord>& references,
                                          const std::vector<SearchUnit>& units,
                                          const ScoringParameters& scoring,
                                          int threads) {
    checked_threads(threads);
    std::vector<UnitScore> scores(units.size());
    const long long count = static_cast<long long>(units.size());
    // Units arrive sorted largest-first; dynamic scheduling balances the
    // uneven reference lengths. Every iteration owns scores[i] exclusively.
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (long long i = 0; i < count; ++i) {
        scores[static_cast<std::size_t>(i)] =
            score_unit(query, query_rc, references, units[static_cast<std::size_t>(i)],
                       scoring);
    }
    return scores;
}
