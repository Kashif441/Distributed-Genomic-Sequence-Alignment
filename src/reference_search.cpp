// Reference search shared by every engine: library loading, work units,
// deterministic ranking, full-alignment refinement of reported hits and JSON.

#include "reference_search.h"
#include "json_output.h"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <iomanip>
#include <ostream>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {

std::string trim(const std::string& text) {
    const auto begin = text.find_first_not_of(" \t\r\n");
    if (begin == std::string::npos) {
        return "";
    }
    const auto end = text.find_last_not_of(" \t\r\n");
    return text.substr(begin, end - begin + 1);
}

void finish_record(std::vector<ReferenceRecord>& records, ReferenceRecord& record,
                   const std::string& path) {
    if (record.id.empty()) {
        return;
    }
    if (record.sequence.empty()) {
        throw std::invalid_argument("Reference " + record.id + " in " + path +
                                    " has no sequence");
    }
    try {
        record.sequence = normalize_dna_sequence(record.sequence);
    } catch (const std::invalid_argument&) {
        throw std::invalid_argument("Reference " + record.id + " in " + path +
                                    " contains characters other than A, C, G, T, N");
    }
    if (record.sequence.size() > genome_limits::kMaxReferenceLength) {
        throw std::length_error("Reference " + record.id + " is longer than " +
                                std::to_string(genome_limits::kMaxReferenceLength) +
                                " bases");
    }
    records.push_back(std::move(record));
    record = ReferenceRecord();
}

}  // namespace

std::vector<ReferenceRecord> read_fasta_library(const std::vector<std::string>& paths) {
    if (paths.empty()) {
        throw std::invalid_argument("At least one --library FASTA file is required");
    }
    std::vector<ReferenceRecord> records;
    std::set<std::string> seen;
    for (const std::string& path : paths) {
        std::ifstream input(path);
        if (!input) {
            throw std::runtime_error("Cannot open reference library: " + path);
        }
        ReferenceRecord record;
        std::string line;
        const std::size_t before = records.size();
        while (std::getline(input, line)) {
            line = trim(line);
            if (line.empty() || line[0] == ';') {
                continue;
            }
            if (line[0] == '>') {
                finish_record(records, record, path);
                const std::string header = trim(line.substr(1));
                const auto split = header.find_first_of(" \t");
                record.id = header.substr(0, split);
                record.description =
                    split == std::string::npos ? "" : trim(header.substr(split + 1));
                if (record.id.empty()) {
                    throw std::invalid_argument("Empty FASTA header in " + path);
                }
                if (!seen.insert(record.id).second) {
                    throw std::invalid_argument("Duplicate reference identifier " +
                                                record.id);
                }
            } else {
                if (record.id.empty()) {
                    throw std::invalid_argument("Sequence data before first header in " +
                                                path);
                }
                record.sequence += line;
            }
            if (records.size() > genome_limits::kMaxReferenceRecords) {
                throw std::length_error("Reference library exceeds " +
                                        std::to_string(genome_limits::kMaxReferenceRecords) +
                                        " records");
            }
        }
        finish_record(records, record, path);
        if (records.size() == before) {
            throw std::invalid_argument("No FASTA records found in " + path);
        }
    }
    return records;
}

std::string read_sequence_file(const std::string& path) {
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Cannot open sequence file: " + path);
    }
    std::string line;
    std::string sequence;
    bool in_record = false;
    while (std::getline(input, line)) {
        line = trim(line);
        if (line.empty() || line[0] == ';') {
            continue;
        }
        if (line[0] == '>') {
            if (in_record) {
                break;  // only the first record is used
            }
            in_record = true;
            continue;
        }
        sequence += line;
    }
    return sequence;
}

void check_search_limits(const std::string& query,
                         const std::vector<ReferenceRecord>& references,
                         bool both_strands) {
    if (query.size() > genome_limits::kMaxSearchQueryLength) {
        throw std::length_error("Search queries are limited to " +
                                std::to_string(genome_limits::kMaxSearchQueryLength) +
                                " bases");
    }
    unsigned long long library_bases = 0;
    for (const ReferenceRecord& record : references) {
        library_bases += record.sequence.size();
    }
    const unsigned long long cells =
        static_cast<unsigned long long>(query.size()) * library_bases *
        (both_strands ? 2ULL : 1ULL);
    if (cells > genome_limits::kMaxSearchCells) {
        throw std::length_error("Search workload of " + std::to_string(cells) +
                                " cells exceeds the limit of " +
                                std::to_string(genome_limits::kMaxSearchCells));
    }
}

std::vector<SearchUnit> make_search_units(const std::vector<ReferenceRecord>& references,
                                          const std::vector<std::int32_t>& record_indices,
                                          bool both_strands) {
    std::vector<SearchUnit> units;
    units.reserve(record_indices.size() * (both_strands ? 2 : 1));
    for (std::int32_t index : record_indices) {
        units.push_back(SearchUnit{index, 0});
        if (both_strands) {
            units.push_back(SearchUnit{index, 1});
        }
    }
    std::stable_sort(units.begin(), units.end(),
                     [&references](const SearchUnit& a, const SearchUnit& b) {
                         const std::size_t la = references[a.record_index].sequence.size();
                         const std::size_t lb = references[b.record_index].sequence.size();
                         if (la != lb) {
                             return la > lb;
                         }
                         if (a.record_index != b.record_index) {
                             return a.record_index < b.record_index;
                         }
                         return a.orientation < b.orientation;
                     });
    return units;
}

UnitScore score_unit(const std::string& query, const std::string& query_rc,
                     const std::vector<ReferenceRecord>& references,
                     const SearchUnit& unit, const ScoringParameters& scoring) {
    const std::string& oriented = unit.orientation == 0 ? query : query_rc;
    const LocalScore local = smith_waterman_score_only(
        oriented, references[unit.record_index].sequence, scoring);
    UnitScore score;
    score.record_index = unit.record_index;
    score.orientation = unit.orientation;
    score.score = local.score;
    score.end_query = static_cast<std::int64_t>(local.end1);
    score.end_reference = static_cast<std::int64_t>(local.end2);
    score.cells = local.cells;
    return score;
}

std::vector<UnitScore> score_units_serial(const std::string& query,
                                          const std::string& query_rc,
                                          const std::vector<ReferenceRecord>& references,
                                          const std::vector<SearchUnit>& units,
                                          const ScoringParameters& scoring) {
    std::vector<UnitScore> scores;
    scores.reserve(units.size());
    for (const SearchUnit& unit : units) {
        scores.push_back(score_unit(query, query_rc, references, unit, scoring));
    }
    return scores;
}

std::vector<SearchHit> rank_and_refine(const std::string& query,
                                       const std::string& query_rc,
                                       const std::vector<ReferenceRecord>& references,
                                       const std::vector<UnitScore>& scores,
                                       const ScoringParameters& scoring, int top) {
    // Best orientation per reference (forward wins a tie).
    std::vector<const UnitScore*> best(references.size(), nullptr);
    for (const UnitScore& score : scores) {
        const UnitScore*& slot = best[score.record_index];
        if (slot == nullptr || score.score > slot->score ||
            (score.score == slot->score && score.orientation < slot->orientation)) {
            slot = &score;
        }
    }
    std::vector<const UnitScore*> ranked;
    for (const UnitScore* candidate : best) {
        if (candidate != nullptr && candidate->score > 0) {
            ranked.push_back(candidate);
        }
    }
    std::sort(ranked.begin(), ranked.end(), [](const UnitScore* a, const UnitScore* b) {
        if (a->score != b->score) {
            return a->score > b->score;
        }
        return a->record_index < b->record_index;
    });
    if (static_cast<int>(ranked.size()) > top) {
        ranked.resize(static_cast<std::size_t>(top));
    }

    std::vector<SearchHit> hits;
    hits.reserve(ranked.size());
    for (std::size_t i = 0; i < ranked.size(); ++i) {
        const UnitScore& unit = *ranked[i];
        SearchHit hit;
        hit.rank = static_cast<int>(i) + 1;
        hit.record_index = unit.record_index;
        hit.orientation = unit.orientation;
        const std::string& oriented = unit.orientation == 0 ? query : query_rc;
        hit.alignment = smith_waterman_serial(
            oriented, references[unit.record_index].sequence, scoring, AlignmentOptions());
        if (hit.alignment.score != unit.score ||
            static_cast<std::int64_t>(hit.alignment.end1) != unit.end_query ||
            static_cast<std::int64_t>(hit.alignment.end2) != unit.end_reference) {
            throw std::logic_error("Refinement disagrees with the scoring pass for " +
                                   references[unit.record_index].id);
        }
        if (unit.orientation == 0) {
            hit.query_start = hit.alignment.start1;
            hit.query_end = hit.alignment.end1;
        } else {
            hit.query_start = query.size() - hit.alignment.end1;
            hit.query_end = query.size() - hit.alignment.start1;
        }
        hits.push_back(std::move(hit));
    }
    for (std::size_t i = 0; i < hits.size(); ++i) {
        const long long score = hits[i].alignment.score;
        hits[i].tied = (i > 0 && hits[i - 1].alignment.score == score) ||
                       (i + 1 < hits.size() && hits[i + 1].alignment.score == score);
    }
    return hits;
}

void write_search_json(std::ostream& output, const ScoringParameters& scoring,
                       const SearchSummary& summary,
                       const std::vector<ReferenceRecord>& references,
                       const std::vector<SearchHit>& hits) {
    output << std::fixed << std::setprecision(6);
    output << "{\n  \"task\": \"search\",\n  \"engine\": {\"mode\": ";
    write_json_string(output, summary.mode);
    output << ", \"threads\": " << summary.threads
           << ", \"processes\": " << summary.processes << "},\n"
           << "  \"scoring\": {\"match\": " << scoring.match
           << ", \"mismatch\": " << scoring.mismatch << ", \"gap\": " << scoring.gap
           << "},\n"
           << "  \"query_length\": " << summary.query_length << ",\n"
           << "  \"strands\": \"" << (summary.both_strands ? "both" : "forward") << "\",\n"
           << "  \"libraries\": [";
    for (std::size_t i = 0; i < summary.library_paths.size(); ++i) {
        if (i != 0) {
            output << ", ";
        }
        write_json_string(output, summary.library_paths[i]);
    }
    output << "],\n"
           << "  \"references_searched\": " << summary.references << ",\n"
           << "  \"comparisons\": " << summary.units << ",\n"
           << "  \"cells_computed\": " << summary.cells << ",\n"
           << "  \"top\": " << summary.top << ",\n"
           << "  \"scoring_phase_ms\": " << summary.scoring_ms << ",\n"
           << "  \"refinement_ms\": " << summary.refinement_ms << ",\n"
           << "  \"computation_time_ms\": " << summary.total_ms << ",\n";
    if (!summary.rank_compute_ms.empty()) {
        output << "  \"rank_load\": [";
        for (std::size_t r = 0; r < summary.rank_compute_ms.size(); ++r) {
            output << (r == 0 ? "" : ", ") << "{\"rank\": " << r
                   << ", \"comparisons\": " << summary.rank_units[r]
                   << ", \"cells\": " << summary.rank_cells[r]
                   << ", \"compute_ms\": " << summary.rank_compute_ms[r] << "}";
        }
        output << "],\n";
    }
    output << "  \"results\": [";
    for (std::size_t i = 0; i < hits.size(); ++i) {
        const SearchHit& hit = hits[i];
        const ReferenceRecord& record = references[hit.record_index];
        output << (i == 0 ? "\n" : ",\n") << "    {\n"
               << "      \"rank\": " << hit.rank << ",\n"
               << "      \"tied\": " << (hit.tied ? "true" : "false") << ",\n"
               << "      \"record_index\": " << hit.record_index << ",\n"
               << "      \"reference_id\": ";
        write_json_string(output, record.id);
        output << ",\n      \"description\": ";
        write_json_string(output, record.description);
        output << ",\n      \"reference_length\": " << record.sequence.size() << ",\n"
               << "      \"orientation\": \""
               << (hit.orientation == 0 ? "forward" : "reverse_complement") << "\",\n"
               << "      \"query_start\": " << hit.query_start << ",\n"
               << "      \"query_end\": " << hit.query_end << ",\n"
               << "      \"reference_start\": " << hit.alignment.start2 << ",\n"
               << "      \"reference_end\": " << hit.alignment.end2 << ",\n";
        write_alignment_fields(output, hit.alignment, "      ");
        output << "      \"computation_time_ms\": " << hit.alignment.computation_time_ms
               << "\n    }";
    }
    output << (hits.empty() ? "]\n}\n" : "\n  ]\n}\n");
}
