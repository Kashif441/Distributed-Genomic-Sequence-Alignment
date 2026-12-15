#ifndef SW_KERNELS_H
#define SW_KERNELS_H

// Internal building blocks shared by the serial, OpenMP, MPI and hybrid
// engines. Every engine computes cells with compute_block(), so the cell
// recurrence, traceback priorities and tie-breaking are identical everywhere.

#include "smith_waterman.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace sw {

enum Direction : std::uint8_t { kStop = 0, kDiagonal = 1, kUp = 2, kLeft = 3 };

struct BestCell {
    std::int32_t score = 0;
    std::size_t row = 0;
    std::size_t column = 0;
};

// Deterministic ordering: higher score wins; ties go to the cell that the
// serial row-major scan meets first (smaller row, then smaller column).
inline bool is_better(const BestCell& candidate, const BestCell& current) {
    if (candidate.score != current.score) {
        return candidate.score > current.score;
    }
    if (candidate.score == 0) {
        return false;
    }
    if (candidate.row != current.row) {
        return candidate.row < current.row;
    }
    return candidate.column < current.column;
}

struct IntScoring {
    std::int32_t match;
    std::int32_t mismatch;
    std::int32_t gap;
};

inline IntScoring to_int_scoring(const ScoringParameters& scoring) {
    return IntScoring{static_cast<std::int32_t>(scoring.match),
                      static_cast<std::int32_t>(scoring.mismatch),
                      static_cast<std::int32_t>(scoring.gap)};
}

// N is unknown, so it never earns a match score, even against another N.
inline std::int32_t substitution(char a, char b, const IntScoring& s) {
    return (a == b && a != 'N') ? s.match : s.mismatch;
}

// Computes matrix rows [row_begin, row_end) x columns [col_begin, col_end)
// (1-based matrix indices). Row row_begin-1 and column col_begin-1 must
// already hold final values. `sequence2` is indexed with the same column
// numbering (column c uses sequence2[c - 1]). `best` receives the first
// maximum met in row-major order inside the block.
inline void compute_block(std::int32_t* H, std::uint8_t* D, std::size_t ld,
                          const char* sequence1, const char* sequence2,
                          std::size_t row_begin, std::size_t row_end,
                          std::size_t col_begin, std::size_t col_end,
                          const IntScoring& s, BestCell& best) {
    for (std::size_t row = row_begin; row < row_end; ++row) {
        const char base1 = sequence1[row - 1];
        std::int32_t* current = H + row * ld;
        const std::int32_t* previous = H + (row - 1) * ld;
        std::uint8_t* directions = D + row * ld;
        for (std::size_t column = col_begin; column < col_end; ++column) {
            const std::int32_t diagonal =
                previous[column - 1] + substitution(base1, sequence2[column - 1], s);
            const std::int32_t up = previous[column] + s.gap;
            const std::int32_t left = current[column - 1] + s.gap;
            const std::int32_t value =
                std::max<std::int32_t>(0, std::max(diagonal, std::max(up, left)));
            current[column] = value;
            // Traceback priority: diagonal, then up, then left.
            directions[column] = value == 0          ? kStop
                                 : value == diagonal ? kDiagonal
                                 : value == up       ? kUp
                                                     : kLeft;
            if (value > best.score) {
                best.score = value;
                best.row = row;
                best.column = column;
            }
        }
    }
}

// Follows stored directions from `best` to the first zero cell and fills the
// aligned strings, coordinates and (optionally) the traceback path.
void traceback(const std::int32_t* H, const std::uint8_t* D, std::size_t ld,
               const std::string& sequence1, const std::string& sequence2,
               const BestCell& best, bool record_path, AlignmentResult& result);

// Copies the full matrix into the result if it is within export limits.
void export_matrix_if_requested(const std::int32_t* H, std::size_t rows,
                                std::size_t columns, bool requested,
                                AlignmentResult& result);

// Throws std::length_error if an export of this size is not permitted.
void check_matrix_export_limits(std::size_t rows, std::size_t columns);

}  // namespace sw

#endif
