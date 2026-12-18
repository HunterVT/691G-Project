#ifndef INC_691G_PROJECT_VITERBI_SCALED_H
#define INC_691G_PROJECT_VITERBI_SCALED_H

#include <algorithm>
#include <vector>
#include <array>
#include <string>
#include <cmath>
#include <iostream>
#include <limits>

#include "hmm.h"
#include "utility.h"
#include "viterbi_general.h"
/**
 * Implementation of Viterbi's algorithm using JIT scaling
 *
 * @param hmm reference to the hmm being used
 * @param sequence nucleotide sequence to decode
 *
 * @return ViterbiResult<T> contains final maximum score, underflow metrics, optimal path, decoding success
 *
 */
template <typename T>
static ViterbiResult<T> viterbi_scaled(
    const HMM<T>& hmm,
    const std::string& sequence
) {
    ViterbiResult<T> result{};

    // New scaling factors - when we need to scale to avoid underflow, we do
    // We use the square root of the numeric limit for our type,
    // since we use it below when checking for subnormal, and for 0 < x < 1, sqrt(x) > x
    const T scaling_threshold = std::sqrt(std::numeric_limits<T>::min());

    // Log scale, used when recalculating final probability
    long double accumulated_log_scale = 0.0L;

    // Amount of times we have scaled
    std::size_t scaling_count = 0;

    // Initialization
    std::vector<std::array<T, 8>> viterbi_matrix(sequence.size());
    std::array<int, 8> initial_row{};
    initial_row.fill(-1);
    std::vector<std::array<int, 8>> traceback_matrix(sequence.size(), initial_row);
    if (sequence.empty()) {
        return result;
    }
    const int first_nucleotide_idx = nucleotide_to_idx(sequence[0]);
    if (first_nucleotide_idx == -1) {
        return result;
    }
    for (int j = 0; j < 8; ++j) {
        viterbi_matrix[0][j] = hmm.initial_state_probabilities[j] * hmm.emission_matrix[j][first_nucleotide_idx];
    }

    // Recursion
    for (std::size_t t = 1; t < sequence.size(); ++t) {
        const int curr_nucleotide_idx = nucleotide_to_idx(sequence[t]);
        if (curr_nucleotide_idx == -1) {
            return result;
        }
        for (int j = 0; j < 8; ++j) {

            T max_score = 0.0;
            int best_predecessor = -1;

            // Calculate viterbi row
            for (int i = 0; i < 8; ++i) {
                const T previous_score = viterbi_matrix[t-1][i];
                const T transition_probability = hmm.transition_matrix[i][j];
                const T candidate_score = previous_score * transition_probability;

                // Check for underflow
                if (hmm.emission_matrix[j][curr_nucleotide_idx] > 0) {

                    // First check for and detect subnormal candidate scores
                    if (std::fpclassify(candidate_score) == FP_SUBNORMAL) {
                        ++result.underflow_observations.subnormal_count;

                        // Record first occurrence only
                        if (!result.underflow_observations.first_subnormal_position.has_value()) {
                            result.underflow_observations.first_subnormal_position = t;
                        }
                    }

                    // Detect underflow to zero
                    if (previous_score > 0 && transition_probability > 0 && std::fpclassify(candidate_score) == FP_ZERO) {
                        ++result.underflow_observations.underflow_count;

                        if (!result.underflow_observations.first_underflow_position.has_value()) {
                            result.underflow_observations.first_underflow_position = t;
                        }
                    }
                }
                // Update candidate score
                if (candidate_score > max_score) {
                    max_score = candidate_score;
                    best_predecessor = i;
                }
            }
            // Store best candidate score
            viterbi_matrix[t][j] = hmm.emission_matrix[j][curr_nucleotide_idx] * max_score;

            // Store predecessor for traceback
            if (viterbi_matrix[t][j] > 0) {
                traceback_matrix[t][j] = best_predecessor;
            }
        }
        // Take max element from row
        const T row_max = *std::max_element(
            viterbi_matrix[t].begin(),
            viterbi_matrix[t].end());
        // Check for underflow
        if (row_max == 0) {
            if (!result.underflow_observations.first_all_zero_position.has_value()) {
                result.underflow_observations.first_all_zero_position = t;
            }
        }
        // Check if row_max is less than the scaling threshold defined above
        else if (row_max < scaling_threshold) {
            for (int j = 0; j < 8; ++j) {
                // Divide every entry in the row by the row max to scale
                viterbi_matrix[t][j] = viterbi_matrix[t][j] / row_max;
            }
            // Accumulate scaling factors
            accumulated_log_scale += std::log(static_cast<long double>(row_max));
            scaling_count++;
        }
    }
    // Termination
    for (int j = 0; j < 8; ++j) {
        const T candidate_score = viterbi_matrix.back()[j];

        if (candidate_score > result.final_score) {
            // Update final maximum score
            result.final_score = candidate_score;
            // Update final state.
            result.final_state = j;
        }
    }

    result.scaling_count = scaling_count;


    if (result.final_state < 0 || result.final_state > 7) {
        std::cerr << "No valid final state found. "
                  << "Possible numerical underflow.\n";
        return result;
    }

    // Need to reconstruct the original log probability
    result.reconstructed_log_probability = std::log(static_cast<long double>(result.final_score)) + accumulated_log_scale;

    // Traceback
    result.optimal_path.resize(sequence.size(), -1);
    result.optimal_path.back() = result.final_state;
    for (std::size_t t = sequence.size() - 1; t > 0; --t) {
        // Obtain the optimal state at position t.
        const int optimal_state = result.optimal_path[t];

        // Look up its predecessor in traceback_matrix.
        int predecessor = traceback_matrix[t][optimal_state];

        if (predecessor < 0 || predecessor > 7) {
            result.optimal_path.clear();
            return result;
        }

        // Store the predecessor at position t - 1
        // in optimal_path.
        result.optimal_path[t-1] = predecessor;

    }
    result.success = true;
    return result;
}


#endif //INC_691G_PROJECT_VITERBI_SCALED_H
