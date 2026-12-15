#include "json_output.h"

#include <cstdio>
#include <iomanip>
#include <ostream>

void write_json_string(std::ostream& output, const std::string& value) {
    output << '"';
    for (unsigned char character : value) {
        switch (character) {
            case '"': output << "\\\""; break;
            case '\\': output << "\\\\"; break;
            case '\n': output << "\\n"; break;
            case '\r': output << "\\r"; break;
            case '\t': output << "\\t"; break;
            default:
                if (character < 0x20) {
                    char buffer[8];
                    std::snprintf(buffer, sizeof(buffer), "\\u%04x", character);
                    output << buffer;
                } else {
                    output << static_cast<char>(character);
                }
        }
    }
    output << '"';
}

void write_alignment_fields(std::ostream& output, const AlignmentResult& result,
                            const std::string& indent) {
    output << indent << "\"score\": " << result.score << ",\n";
    output << indent << "\"aligned_sequence1\": ";
    write_json_string(output, result.aligned_sequence1);
    output << ",\n" << indent << "\"aligned_sequence2\": ";
    write_json_string(output, result.aligned_sequence2);
    output << ",\n"
           << indent << "\"start1\": " << result.start1 << ",\n"
           << indent << "\"end1\": " << result.end1 << ",\n"
           << indent << "\"start2\": " << result.start2 << ",\n"
           << indent << "\"end2\": " << result.end2 << ",\n"
           << indent << "\"identity_percent\": " << result.identity_percent << ",\n"
           << indent << "\"alignment_length\": " << result.alignment_length << ",\n"
           << indent << "\"matches\": " << result.matches << ",\n"
           << indent << "\"mismatches\": " << result.mismatches << ",\n"
           << indent << "\"gaps\": " << result.gaps << ",\n"
           << indent << "\"query_coverage_percent\": " << result.query_coverage_percent
           << ",\n"
           << indent << "\"reference_coverage_percent\": "
           << result.reference_coverage_percent << ",\n";
}

void write_alignment_json(std::ostream& output, const std::string& sequence1,
                          const std::string& sequence2,
                          const ScoringParameters& scoring,
                          const AlignmentResult& result, const EngineInfo& engine) {
    output << std::fixed << std::setprecision(6);
    output << "{\n  \"sequence1\": ";
    write_json_string(output, sequence1);
    output << ",\n  \"sequence2\": ";
    write_json_string(output, sequence2);
    output << ",\n  \"sequence1_length\": " << result.sequence1_length
           << ",\n  \"sequence2_length\": " << result.sequence2_length
           << ",\n  \"scoring\": {\"match\": " << scoring.match
           << ", \"mismatch\": " << scoring.mismatch << ", \"gap\": " << scoring.gap
           << "},\n";
    output << "  \"engine\": {\"mode\": ";
    write_json_string(output, engine.mode);
    output << ", \"threads\": " << engine.threads
           << ", \"processes\": " << engine.processes << "},\n";
    write_alignment_fields(output, result, "  ");
    if (result.has_matrix) {
        output << "  \"matrix\": {\"rows\": " << result.matrix_rows
               << ", \"columns\": " << result.matrix_columns << ", \"values\": [";
        for (std::size_t row = 0; row < result.matrix_rows; ++row) {
            output << (row == 0 ? "[" : ", [");
            for (std::size_t column = 0; column < result.matrix_columns; ++column) {
                if (column != 0) {
                    output << ',';
                }
                output << result.matrix[row * result.matrix_columns + column];
            }
            output << ']';
        }
        output << "], \"traceback_path\": [";
        for (std::size_t i = 0; i < result.traceback_path.size(); ++i) {
            output << (i == 0 ? "[" : ", [") << result.traceback_path[i].first << ','
                   << result.traceback_path[i].second << ']';
        }
        output << "]},\n";
    }
    output << "  \"computation_time_ms\": " << result.computation_time_ms << "\n}\n";
}
