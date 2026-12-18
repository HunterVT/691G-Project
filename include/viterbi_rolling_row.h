#ifndef INC_691G_PROJECT_VITERBI_ROLLING_ROW_H
#define INC_691G_PROJECT_VITERBI_ROLLING_ROW_H

#include <algorithm>
#include <vector>
#include <array>
#include <string>
#include <cmath>
#include <iostream>
#include <utility>
#include <limits>

#include "hmm.h"
#include "utility.h"
#include "viterbi_general.h"
#include "viterbi_recurrence.h"
/**
 * Implementation of Viterbi's algorithm using rolling rows
 * Only storing the previous row of the Viterbi matrix for computation
 *
 * @param hmm reference to the hmm being used
 * @param sequence nucleotide sequence to decode
 * @param algorithm calculation type used: probability space, log, or JIT scaling
 *
 * @return ViterbiResult<T> contains final maximum score, underflow metrics, optimal path, decoding success
 *
 */
template <typename T>
static ViterbiResult<T> viterbi_rolling_row(
    const HMM<T>& hmm,
    const std::string& sequence,
    const std::string& algorithm
) {
    ViterbiResult<T> result{};
    if (algorithm == "log") {
        result.final_score = -std::numeric_limits<T>::infinity();
    }
    long double accumulated_log_scale = 0.0L;

    // Initialization
    //std::vector<std::array<T, 8>> viterbi_matrix(sequence.size());
    std::array<T, 8> previous_row;
    std::array<T, 8> current_row;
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
        if (algorithm == "log") {
            // Log-space initialization
            previous_row[j] = hmm.initial_state_probabilities[j] + hmm.emission_matrix[j][first_nucleotide_idx];
        }
        else {
            // Probability-space initialization
            previous_row[j] = hmm.initial_state_probabilities[j] * hmm.emission_matrix[j][first_nucleotide_idx];
        }
    }

    // Recursion
    for (std::size_t t = 1; t < sequence.size(); ++t) {
        const int curr_nucleotide_idx = nucleotide_to_idx(sequence[t]);
        if (curr_nucleotide_idx == -1) {
            return result;
        }
        // Calls compute_next_row from viterbi_recurrence
        compute_next_row(
        hmm,
        previous_row,
        current_row,
        traceback_matrix[t],
        curr_nucleotide_idx,
        t,
        result,
        algorithm,
        accumulated_log_scale
    );
        // Current becomes previous for next iteration
        std::swap(previous_row, current_row);
    }
    // Termination
    for (int j = 0; j < 8; ++j) {
        const T candidate_score = previous_row[j];

        if (candidate_score > result.final_score) {
            // Update final maximum score
            result.final_score = candidate_score;
            // Update final state.
            result.final_state = j;
        }
    }

    // Check for underflow
    if (result.final_state < 0 || result.final_state > 7 || !std::isfinite(result.final_score)) {
        std::cerr << "No valid final state found. "
                  << "Possible numerical underflow.\n";
        return result;
    }

    // Scaled accumulated log probs
    if (algorithm == "scaled") {
        result.reconstructed_log_probability =
            std::log(static_cast<long double>(result.final_score))
            + accumulated_log_scale;
    }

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




#endif //INC_691G_PROJECT_VITERBI_ROLLING_ROW_H
