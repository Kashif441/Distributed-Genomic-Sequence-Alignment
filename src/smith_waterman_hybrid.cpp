// Hybrid MPI + OpenMP: the OpenMP layer that runs inside every MPI rank.
//
// MPI is initialised with MPI_THREAD_FUNNELED (see smith_waterman_mpi.cpp):
// only the master thread of each rank communicates, and no MPI call is made
// inside the parallel regions below. Each rank therefore runs
//   processes x threads
// workers, which the launcher keeps at or below the available CPUs.

#include "distributed.h"

#include <omp.h>

#include <algorithm>
#include <vector>

std::vector<UnitScore> rank_local_score(const std::string& query,
                                        const std::string& query_rc,
                                        const std::vector<ReferenceRecord>& references,
                                        const std::vector<SearchUnit>& units,
                                        const ScoringParameters& scoring, int threads) {
    if (threads <= 1) {
        return score_units_serial(query, query_rc, references, units, scoring);
    }
    // Thread-local work: each comparison owns its own DP row buffer and its
    // own output slot; dynamic scheduling balances uneven reference lengths.
    return score_units_openmp(query, query_rc, references, units, scoring, threads);
}

void rank_compute_chunk(std::int32_t* H, std::uint8_t* D, std::size_t ld,
                        const char* sequence1, const char* sequence2_block,
                        std::size_t row_begin, std::size_t row_end, std::size_t width,
                        const sw::IntScoring& scoring, int threads,
                        std::size_t sub_tile, sw::BestCell& best) {
    if (row_begin >= row_end || width == 0) {
        return;
    }
    if (threads <= 1) {
        sw::BestCell local;
        sw::compute_block(H, D, ld, sequence1, sequence2_block, row_begin, row_end, 1,
                          width + 1, scoring, local);
        if (sw::is_better(local, best)) {
            best = local;
        }
        return;
    }

    const std::size_t height = row_end - row_begin;
    const std::size_t tile_h = std::max<std::size_t>(1, std::min(sub_tile, height));
    const std::size_t tile_w = std::max<std::size_t>(1, sub_tile);
    const std::size_t tile_rows = (height + tile_h - 1) / tile_h;
    const std::size_t tile_columns = (width + tile_w - 1) / tile_w;
    std::vector<sw::BestCell> tile_best(tile_rows * tile_columns);
    const long long diagonals = static_cast<long long>(tile_rows + tile_columns) - 1;

#pragma omp parallel num_threads(threads)
    {
        for (long long d = 0; d < diagonals; ++d) {
            const long long first =
                std::max<long long>(0, d - static_cast<long long>(tile_columns) + 1);
            const long long last =
                std::min<long long>(d, static_cast<long long>(tile_rows) - 1);
#pragma omp for schedule(dynamic, 1)
            for (long long ti = first; ti <= last; ++ti) {
                const std::size_t tj = static_cast<std::size_t>(d - ti);
                const std::size_t r0 = row_begin + static_cast<std::size_t>(ti) * tile_h;
                const std::size_t c0 = 1 + tj * tile_w;
                const std::size_t r1 = std::min(r0 + tile_h, row_end);
                const std::size_t c1 = std::min(c0 + tile_w, width + 1);
                sw::BestCell local;
                sw::compute_block(H, D, ld, sequence1, sequence2_block, r0, r1, c0, c1,
                                  scoring, local);
                tile_best[static_cast<std::size_t>(ti) * tile_columns + tj] = local;
            }
        }
    }
    for (const sw::BestCell& candidate : tile_best) {
        if (sw::is_better(candidate, best)) {
            best = candidate;
        }
    }
}
