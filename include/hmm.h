#ifndef INC_691G_PROJECT_HMM_H
#define INC_691G_PROJECT_HMM_H

#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <iostream>

// Struct defining the structure of our HMMs
template <typename T>
struct HMM {
    // Initial state probabilities
    // State ordering: A+, C+, G+, T+. A-, C-, G-, T-
    std::array<T, 8> initial_state_probabilities{};

    // Transition probability matrix
    std::array<std::array<T, 8>, 8> transition_matrix{};

    // Emission probability matrix
    std::array<std::array<T, 4>, 8> emission_matrix{};
};
/**
 * Constructs a synthetic HMM with hardcoded values
 *
 * @retuns HMM object
 */
template <typename T>
static HMM<T> construct_synthetic_hmm() {
    HMM<T> hmm{};

    // Define constituent transition matrices.
    // Probabilities of transitioning/staying to in/out of a CpG island
    const std::array<std::array<T, 2>, 2> region_transition_probs = {
        static_cast<T>(0.99L), static_cast<T>(0.01L),
        static_cast<T>(0.001L), static_cast<T>(0.999L)
    };

    const std::array<std::array<T, 4>, 4> island_transitions = {
        static_cast<T>(0.15L), static_cast<T>(0.35L), static_cast<T>(0.35L), static_cast<T>(0.15L),
        static_cast<T>(0.15L), static_cast<T>(0.20L), static_cast<T>(0.50L), static_cast<T>(0.15L),
        static_cast<T>(0.15L), static_cast<T>(0.35L), static_cast<T>(0.35L), static_cast<T>(0.15L),
        static_cast<T>(0.15L), static_cast<T>(0.35L), static_cast<T>(0.35L), static_cast<T>(0.15L)
    };

    // Background_transitions is probability of observing next nucleotide NOT within an island
    // conditional on the current nucleotide
    const std::array<std::array<T, 4>, 4> background_transitions = {
        static_cast<T>(0.30L), static_cast<T>(0.20L), static_cast<T>(0.20L), static_cast<T>(0.30L),
        static_cast<T>(0.40L), static_cast<T>(0.12L), static_cast<T>(0.08L), static_cast<T>(0.40L),
        static_cast<T>(0.30L), static_cast<T>(0.20L), static_cast<T>(0.20L), static_cast<T>(0.30L),
        static_cast<T>(0.30L), static_cast<T>(0.20L), static_cast<T>(0.20L), static_cast<T>(0.30L),
    };

    // Initialize state probabilities.
    // State ordering: A+, C+, G+, T+. A-, C-, G-, T-
    hmm.initial_state_probabilities = {
        static_cast<T>(0.005L), static_cast<T>(0.005L), static_cast<T>(0.005L), static_cast<T>(0.005L),
        static_cast<T>(0.245L), static_cast<T>(0.245L), static_cast<T>(0.245L), static_cast<T>(0.245L)
    };

    // Construct the full transition matrix.
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {

            // Get current region and nucleotide indices
            const int current_region = i / 4;
            const int current_nucleotide = i % 4;

            // Get next (destination) region and nucleotide indices
            const int destination_region = j / 4;
            const int destination_nucleotide = j % 4;

            const T region_transition_prob = region_transition_probs[current_region][destination_region];
            T nucleotide_transition_prob = 0;


            // Calculate and store transition probability
            if (destination_region == 0) {
                nucleotide_transition_prob = island_transitions[current_nucleotide][destination_nucleotide];
            }
            else if (destination_region == 1) {
                nucleotide_transition_prob = background_transitions[current_nucleotide][destination_nucleotide];
            }
            hmm.transition_matrix[i][j] = region_transition_prob * nucleotide_transition_prob;
        }
    }

    // Construct the emission matrix.
    for (int i = 0; i < 8; ++i) {
        // Determine the nucleotide index associated with state i.
        const int nucleotide_idx = i % 4;

        // Set the corresponding emission probability to 1.
        hmm.emission_matrix[i][nucleotide_idx] = 1;

    }
    return hmm;
}
/**
 * Validates HMM object and that values are valid probabilities and finite
 *
 * @retuns boolean indicating valid or invalid HMM
 */
template <typename T>
static bool validate_hmm(const HMM<T>& hmm) {
    // Verify that our transition matrix is sound
    constexpr T epsilon = 16 * std::numeric_limits<T>::epsilon();

    // Check transition matrix
    for (int i = 0; i < 8; ++i) {
        T running_sum = 0;
        for (int j = 0; j < 8; ++j) {
            if (!std::isfinite(hmm.transition_matrix[i][j]) || hmm.transition_matrix[i][j] > 1 || hmm.transition_matrix[i][j] < 0) {
                std::cerr << "Invalid transition probability matrix!" << std::endl;
                std::cerr << "Entry/Entries are not finite!" << std::endl;
                return false;
            }
            running_sum += hmm.transition_matrix[i][j];
        }
        if (!(std::abs(running_sum - 1) < epsilon)) {
            std::cerr << "Invalid transition probability matrix!" << std::endl;
            return false;
        }
    }

    // Check initial matrix
    T init_sum = 0;
    for (int i = 0; i < 8; ++i) {
        if (!std::isfinite(hmm.initial_state_probabilities[i]) || hmm.initial_state_probabilities[i] > 1 || hmm.initial_state_probabilities[i] < 0) {
            std::cerr << "Invalid transition probability matrix!" << std::endl;
            std::cerr << "Entry/Entries are not finite!" << std::endl;
            return false;
        }
        init_sum += hmm.initial_state_probabilities[i];
    }
    if (!(std::abs(init_sum - 1) < epsilon)) {
        std::cerr << "Invalid transition probability matrix!" << std::endl;
        return false;
    }
    // Check emission matrix
    for (int i = 0; i < 8; ++i) {
        T emit_row_sum = 0.0;
        for (int k = 0; k < 4; ++k) {
            if (!std::isfinite(hmm.emission_matrix[i][k]) || hmm.emission_matrix[i][k] > 1 || hmm.emission_matrix[i][k] < 0) {
                std::cerr << "Invalid transition probability matrix!" << std::endl;
                std::cerr << "Entry/Entries are not finite!" << std::endl;
                return false;
            }
            emit_row_sum += hmm.emission_matrix[i][k];
        }
        if (!(std::abs(emit_row_sum - 1) < epsilon)) {
            std::cerr << "Invalid transition probability matrix!" << std::endl;
            return false;
        }
    }

    return true;
}
/**
 * Converts an HMM to log-space
 *
 * @param hmm reference to HMM being converted
 * @retuns HMM object
 */
template <typename T>
static HMM<T> convert_to_log(const HMM<T>& hmm) {
    HMM<T> hmm_log{};

    // Need to convert probabilities to log space
    // Convert initial state to log space
    for (int i = 0; i < 8; ++i) {
        if (hmm.initial_state_probabilities[i] == 0) {
            hmm_log.initial_state_probabilities[i] = -std::numeric_limits<T>::infinity();
        }
        else {
            const T log_prob = std::log(hmm.initial_state_probabilities[i]);
            hmm_log.initial_state_probabilities[i] = log_prob;
        }
    }

    // Convert transmission matrix to log space
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            if (hmm.transition_matrix[i][j] == 0) {
                hmm_log.transition_matrix[i][j] = -std::numeric_limits<T>::infinity();
            }
            else {
                const T log_prob = std::log(hmm.transition_matrix[i][j]);
                hmm_log.transition_matrix[i][j] = log_prob;
            }
        }
    }

    // Convert emission matrix to log space
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 4; ++j) {
            if (hmm.emission_matrix[i][j] == 0) {
                hmm_log.emission_matrix[i][j] = -std::numeric_limits<T>::infinity();
            }
            else {
                const T log_prob = std::log(hmm.emission_matrix[i][j]);
                hmm_log.emission_matrix[i][j] = log_prob;
            }
        }
    }

    return hmm_log;
}

#endif //INC_691G_PROJECT_HMM_H