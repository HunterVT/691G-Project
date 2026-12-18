#ifndef INC_691G_PROJECT_VITERBI_RECURRENCE_H
#define INC_691G_PROJECT_VITERBI_RECURRENCE_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <cstddef>
#include <array>
#include <string>

#include "hmm.h"
#include "viterbi_general.h"

// This file contains the method for computing Viterbi rows, so all implementations can call it

/**
 * @brief Calculates the current row of the Viterbi matrix.
 *
 * Computes the Viterbi recurrence for a specific implementation requested
 * Records optimal traceback, detects underflow, performs rescaling if needed
 *
 * @param hmm reference to the HMM being specified
 * @param previous_row reference to the previous Viterbi row
 * @param current_row reference to the current row needing to be computed
 * @param backpointer_row reference to the backpointer row for traceback calculation
 * @param curr_nucleotide_idx index of current observed nucleotide in the emission matrix
 * @param t 0-based sequence position
 * @param result ViterbiResult object containing numerical stability metrics
 * @param algorithm calculation type used: probability space, log, or JIT scaling
 * @param accumulated_log_scale accumulated sum of log scaling factors for final probability reconstruction
 */
template <typename T>
static void compute_next_row(
    const HMM<T>& hmm,
    const std::array<T, 8>& previous_row,
    std::array<T, 8>& current_row,
    std::array<int, 8>& backpointer_row,
    const int curr_nucleotide_idx,
    const std::size_t t,
    ViterbiResult<T>& result,
    const std::string& algorithm,
    long double& accumulated_log_scale
) {

    backpointer_row.fill(-1);

    if (algorithm == "probability" || algorithm == "scaled") {
        for (int j = 0; j < 8; ++j) {

            T max_score = 0.0;
            int best_predecessor = -1;

            for (int i = 0; i < 8; ++i) {
                // const T previous_score = viterbi_matrix[t-1][i];
                const T previous_score = previous_row[i];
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

                // Update max score and predecessor
                if (candidate_score > max_score) {
                    max_score = candidate_score;
                    best_predecessor = i;
                }
            }
            current_row[j] = hmm.emission_matrix[j][curr_nucleotide_idx] * max_score;

            // Store predecessor
            if (current_row[j] > 0) {
                backpointer_row[j] = best_predecessor;
            }
        }
        // Take max of current row
        const T row_max = *std::max_element(current_row.begin(),current_row.end());
        // Check for underflow
        if (row_max == 0) {
            if (!result.underflow_observations.first_all_zero_position.has_value()) {
                result.underflow_observations.first_all_zero_position = t;
            }
        }

        // JIT scaling - scale if less than the threshold
        else if (algorithm == "scaled") {
            const T scaling_threshold = std::sqrt(std::numeric_limits<T>::min());
            if (row_max < scaling_threshold) {
                for (int j = 0; j < 8; ++j) {
                    current_row[j] = current_row[j] / row_max;
                }
                accumulated_log_scale += std::log(static_cast<long double>(row_max));
                ++result.scaling_count;
            }
        }
    }

    // Log space
    else if (algorithm == "log") {
        for (int j = 0; j < 8; ++j) {

            T max_score = -std::numeric_limits<T>::infinity();
            int best_predecessor = -1;

            for (int i = 0; i < 8; ++i) {
                const T previous_score = previous_row[i];
                const T transition_probability = hmm.transition_matrix[i][j];
                const T candidate_score = previous_score + transition_probability;

                if (candidate_score > max_score) {
                    max_score = candidate_score;
                    best_predecessor = i;
                }
            }
            current_row[j] = hmm.emission_matrix[j][curr_nucleotide_idx] + max_score;

            if (std::isfinite(current_row[j])) {
                backpointer_row[j] = best_predecessor;
            }
        }

        const T row_max = *std::max_element(current_row.begin(),current_row.end());
        if (!std::isfinite(row_max)) {
            if (!result.underflow_observations.first_all_zero_position.has_value()) {
                result.underflow_observations.first_all_zero_position = t;
            }
        }
    }
}

#endif //INC_691G_PROJECT_VITERBI_RECURRENCE_H
