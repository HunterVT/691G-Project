#ifndef INC_691G_PROJECT_SEGMENT_DECODING_H
#define INC_691G_PROJECT_SEGMENT_DECODING_H

#include <algorithm>
#include <vector>
#include <cstddef>
#include <cmath>
#include <limits>

#include "run_viterbi.h"
#include "segment_sequences.h"

// Struct containing metrics for running segmented Viterbi
struct SegmentedViterbiResult {
    std::vector<int> optimal_path{};

    std::size_t total_segments = 0;
    std::size_t successful_segments = 0;
    std::size_t failed_segments = 0;

    std::size_t known_nucleotides = 0;
    std::size_t unknown_nucleotides = 0;

    long double total_log_probability = 0.0L;
    std::size_t scaling_count = 0;
    ObserveUnderflow underflow_observations{};


    bool success = false;
};
/**
 * Runs Viterbi decoding on a segmented sequence
 *
 * @param hmm reference to hmm used
 * @param sequence nucleotide sequence
 * @param algorithm calculation type used: probability space, log, or JIT scaling
 * @param mode identifies the storage strategy: full, rolling rows, or checkpointing
 * @returns SegmentedViterbiResult result of viterbi decoding aggregated across known sequences
 */
template <typename T>
static SegmentedViterbiResult decode_segmented_sequence(
    const HMM<T>& hmm,
    const std::string& sequence,
    const std::string& algorithm,
    const std::string& mode
) {
    SegmentedViterbiResult result{};

    // Find valid segments
    const auto segments = find_valid_segments(sequence);
    result.total_segments = segments.size();

    // Initialize chromosome-wide optimal path
    result.optimal_path.resize(sequence.size(), -1);

    // Decode individual segments
    for (const auto& segment : segments) {
        const std::size_t segment_length =
            segment.end - segment.start;

        result.known_nucleotides += segment_length;

        const std::string segment_sequence =
            sequence.substr(segment.start, segment_length);

        const ViterbiResult<T> segment_result =
            decode_sequence(
                hmm,
                segment_sequence,
                algorithm,
                mode
            );

        // Aggregate scaling counts
        result.scaling_count += segment_result.scaling_count;

        // Aggregate underflow observation counts
        result.underflow_observations.subnormal_count +=
            segment_result.underflow_observations.subnormal_count;

        result.underflow_observations.underflow_count +=
            segment_result.underflow_observations.underflow_count;

        // Aggregate first subnormal position
        if (!result.underflow_observations.first_subnormal_position.has_value() &&
            segment_result.underflow_observations.first_subnormal_position.has_value()) {

            result.underflow_observations.first_subnormal_position =
                segment.start +
                segment_result.underflow_observations.first_subnormal_position.value();
            }

        // Aggregate first underflow position
        if (!result.underflow_observations.first_underflow_position.has_value() &&
            segment_result.underflow_observations.first_underflow_position.has_value()) {

            result.underflow_observations.first_underflow_position =
                segment.start +
                segment_result.underflow_observations.first_underflow_position.value();
            }

        // Aggregate first all-zero position
        if (!result.underflow_observations.first_all_zero_position.has_value() &&
            segment_result.underflow_observations.first_all_zero_position.has_value()) {

            result.underflow_observations.first_all_zero_position =
                segment.start +
                segment_result.underflow_observations.first_all_zero_position.value();
            }

        // Handle decoding failure
        if (!segment_result.success || segment_result.optimal_path.size() != segment_length) {
            result.failed_segments++;
        }

        // Copy successful optimal path
        else {
            result.successful_segments++;
            std::copy(
                segment_result.optimal_path.begin(),
                segment_result.optimal_path.end(),
                result.optimal_path.begin() + segment.start
            );
            // Aggregate log-probability
            if (algorithm == "probability") {
                result.total_log_probability +=
                    std::log(static_cast<long double>(segment_result.final_score));
            }
            else if (algorithm == "log") {
                result.total_log_probability +=
                    static_cast<long double>(segment_result.final_score);
            }
            else if (algorithm == "scaled") {
                result.total_log_probability +=
                    segment_result.reconstructed_log_probability;
            }
        }


    }

    // Determine overall success
    result.unknown_nucleotides =
        sequence.size() - result.known_nucleotides;

    result.success =
        result.total_segments > 0 &&
        result.failed_segments == 0;

    // Invalidate aggregate score if decoding failed
    if (!result.success) {
        result.total_log_probability =
            -std::numeric_limits<long double>::infinity();
    }

    return result;
}

#endif //INC_691G_PROJECT_SEGMENT_DECODING_H
