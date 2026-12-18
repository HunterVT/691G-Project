#ifndef INC_691G_PROJECT_VITERBI_CHECKPOINT_H
#define INC_691G_PROJECT_VITERBI_CHECKPOINT_H
#include <algorithm>
#include <array>
#include <vector>
#include <string>
#include <cmath>
#include <limits>
#include <cstddef>
#include <utility>
#include <iostream>

#include "hmm.h"
#include "utility.h"
#include "viterbi_general.h"
#include "viterbi_recurrence.h"

/**
 * Implementation of Viterbi's algorithm using checkpointing
 *
 * @param hmm reference to the hmm being used in log space
 * @param sequence nucleotide sequence to decode
 * @param algorithm calculation type used: probability space, log, or JIT scaling
 *
 * @return ViterbiResult<T> contains final maximum score, underflow metrics, optimal path, decoding success
 *
 */
template <typename T>
static ViterbiResult<T> viterbi_checkpoint(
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
    std::array<T, 8> previous_row;
    std::array<T, 8> current_row;
    if (sequence.empty()) {
        return result;
    }
    const int first_nucleotide_idx = nucleotide_to_idx(sequence[0]);
    if (first_nucleotide_idx == -1) {
        return result;
    }

    const std::size_t checkpoint_interval =
    static_cast<std::size_t>(
        std::ceil(std::sqrt(static_cast<long double>(sequence.size())))
    );

    // No traceback matrix!
    std::vector<std::array<T, 8>> checkpoints;
    std::array<int, 8> backpointer_row{};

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
    checkpoints.push_back(previous_row);

    // Recursion
    for (std::size_t t = 1; t < sequence.size(); ++t) {
        const int curr_nucleotide_idx = nucleotide_to_idx(sequence[t]);
        if (curr_nucleotide_idx == -1) {
            return result;
        }
        // Calls compute_next_row from the viterbi_recurrence header
        compute_next_row(
        hmm,
        previous_row,
        current_row,
        backpointer_row,
        curr_nucleotide_idx,
        t,
        result,
        algorithm,
        accumulated_log_scale
    );

        std::swap(previous_row, current_row);

        if (t % checkpoint_interval == 0) {
            checkpoints.push_back(previous_row);
        }
    }

    // Termination
    for (int j = 0; j < 8; ++j) {
        // const T candidate_score = viterbi_matrix.back()[j];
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

    if (algorithm == "scaled") {
        result.reconstructed_log_probability =
            std::log(static_cast<long double>(result.final_score))
            + accumulated_log_scale;
    }

    // Traceback
    result.optimal_path.resize(sequence.size(), -1);
    result.optimal_path.back() = result.final_state;

    std::size_t block_end = sequence.size() - 1;

    while (block_end > 0) {
        // Determine block boundaries
        const std::size_t checkpoint_idx =
            (block_end - 1) / checkpoint_interval;

        const std::size_t block_start =
            checkpoint_idx * checkpoint_interval;

        // Restore checkpoint
        previous_row = checkpoints[checkpoint_idx];

        // Recompute block
        const std::size_t block_length = block_end - block_start;
        std::vector<std::array<int, 8>> block_traceback(
    block_length
);
        ViterbiResult<T> recomputation_result{};
        long double recomputation_log_scale = 0.0L;

        // Recompute Viterbi matrix block
        for (std::size_t t = block_start + 1; t <= block_end; ++t) {
            const int curr_nucleotide_idx = nucleotide_to_idx(sequence[t]);
            compute_next_row(
                hmm,
                previous_row,
                current_row,
                block_traceback[t-block_start - 1],
                curr_nucleotide_idx,
                t,
                recomputation_result,
                algorithm,
                recomputation_log_scale
                );
            std::swap(previous_row, current_row);
        }

        // Perform local traceback
        for (std::size_t t = block_end; t > block_start; --t) {
            const int optimal_state = result.optimal_path[t];
            const int predecessor = block_traceback[t-block_start - 1][optimal_state];
            if (predecessor < 0 || predecessor > 7) {
                result.optimal_path.clear();
                return result;
            }
            result.optimal_path[t - 1] = predecessor;
        }

        // Move to previous block
        block_end = block_start;
    }

    result.success = true;
    return result;

}


#endif //INC_691G_PROJECT_VITERBI_CHECKPOINT_H
