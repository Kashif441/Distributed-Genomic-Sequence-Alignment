#ifndef DISTRIBUTED_H
#define DISTRIBUTED_H

#include "reference_search.h"
#include "sw_kernels.h"

#include <vector>

// Rank-local computation used by the MPI executable. With threads == 1 these
// are pure MPI (one computing thread per rank); with threads > 1 they are the
// hybrid MPI + OpenMP kernels (smith_waterman_hybrid.cpp).

// Scores the units assigned to this rank.
std::vector<UnitScore> rank_local_score(const std::string& query,
                                        const std::string& query_rc,
                                        const std::vector<ReferenceRecord>& references,
                                        const std::vector<SearchUnit>& units,
                                        const ScoringParameters& scoring, int threads);

// Computes rows [row_begin, row_end) x local columns [1, width] of a rank's
// column block. With threads > 1 the chunk is split into sub-tiles that are
// processed as an OpenMP anti-diagonal wavefront.
void rank_compute_chunk(std::int32_t* H, std::uint8_t* D, std::size_t ld,
                        const char* sequence1, const char* sequence2_block,
                        std::size_t row_begin, std::size_t row_end, std::size_t width,
                        const sw::IntScoring& scoring, int threads,
                        std::size_t sub_tile, sw::BestCell& best);

#endif
