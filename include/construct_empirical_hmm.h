#ifndef INC_691G_PROJECT_CONSTRUCT_EMPIRICAL_HMM_H
#define INC_691G_PROJECT_CONSTRUCT_EMPIRICAL_HMM_H

#include <cstdint>
#include <fstream>
#include <string>
#include <array>
#include <stdexcept>

#include "hmm.h"

/**
 * Constructs a empirical HMM using UCSC annotations
 *
 * @param filepath path to empirical parameters estimated
 */
template <typename T>
static HMM<T> construct_empirical_hmm(
    const std::string& filepath
) {
    HMM<T> hmm{};

    // Load empirical counts
    std::ifstream file(filepath);

    if (!file.is_open()) {
        throw std::runtime_error(
            "Unable to open empirical HMM count file: " + filepath
        );
    }
    std::array<std::int64_t, 8> initial_counts{};
    std::array<std::array<std::int64_t, 8>, 8> transition_counts{};

    for (int i = 0; i < 8; ++i) {
        if (!(file >> initial_counts[i]) || initial_counts[i] < 0) {
            throw std::runtime_error("Invalid initial state counts.");
        }
    }

    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            if (!(file >> transition_counts[i][j]) ||
                transition_counts[i][j] < 0) {
                throw std::runtime_error("Invalid transition counts.");
                }
        }
    }

    // Estimate initial state probabilities
    const long double alpha = 0.05L;
    std::int64_t total_initial_counts = 0;
    for (int i = 0; i < 8; ++i) {
        total_initial_counts += initial_counts[i];
    }
    if (total_initial_counts == 0) {
        throw std::runtime_error("No initial state observations.");
    }
    const long double initial_denominator = static_cast<long double>(total_initial_counts) + 8 * alpha;
    for (int i = 0; i < 8; ++i) {
        hmm.initial_state_probabilities[i] = static_cast<T>(
            (static_cast<long double>(initial_counts[i]) + alpha)
            / initial_denominator
        );
    }

    // Estimate transition probabilities
    for (int i = 0; i < 8; ++i) {
        std::int64_t total_transition_counts = 0;

        for (int j = 0; j < 8; ++j) {
            total_transition_counts += transition_counts[i][j];
        }

        if (total_transition_counts == 0) {
            throw std::runtime_error(
                "No outgoing transitions for state " + std::to_string(i)
            );
        }

        for (int j = 0; j < 8; ++j) {
            hmm.transition_matrix[i][j] = static_cast<T>(
                static_cast<long double>(transition_counts[i][j]) /
                static_cast<long double>(total_transition_counts)
            );
        }
    }

    // Construct emission matrix
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 4; ++j) {
            if (i % 4 == j) {
                hmm.emission_matrix[i][j] = static_cast<T>(1);
            }
            else {
                hmm.emission_matrix[i][j] = static_cast<T>(0);
            }
        }
    }
    // Validate empirical HMM
    if (!validate_hmm(hmm)) {
        throw std::runtime_error("Invalid empirical HMM.");
    }

    return hmm;
}
#endif //INC_691G_PROJECT_CONSTRUCT_EMPIRICAL_HMM_H
