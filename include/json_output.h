#ifndef JSON_OUTPUT_H
#define JSON_OUTPUT_H

#include "smith_waterman.h"

#include <iosfwd>
#include <string>

struct EngineInfo {
    std::string mode = "serial";  // serial | openmp | mpi | hybrid
    int threads = 1;              // OpenMP threads per process
    int processes = 1;            // MPI processes
};

void write_json_string(std::ostream& output, const std::string& value);

// Writes the complete pairwise-alignment JSON document (backward compatible:
// every field of the original Phase 1 output is preserved).
void write_alignment_json(std::ostream& output, const std::string& sequence1,
                          const std::string& sequence2,
                          const ScoringParameters& scoring,
                          const AlignmentResult& result, const EngineInfo& engine);

// Writes the statistics fields shared by pairwise output and search hits,
// each line prefixed with `indent` and followed by a comma.
void write_alignment_fields(std::ostream& output, const AlignmentResult& result,
                            const std::string& indent);

#endif
