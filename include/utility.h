#ifndef INC_691G_PROJECT_UTILITY_H
#define INC_691G_PROJECT_UTILITY_H

#include <string>
#include <fstream>
#include <stdexcept>
#include <iostream>
#include <iomanip>
#include <limits>
#include <array>

#include "viterbi_general.h"
// Reads a sequence from a txt file
static std::string read_sequence(const std::string &filepath) {
    // Open the file
    std::ifstream file(filepath);
    // Verify that the file opened successfully
    if (!file.is_open()) {
        throw std::runtime_error("Could not open file");
    }

    std::string sequence;

    // Read the nucleotide sequence
    // Reading nucleotide failed
    if (!std::getline(file, sequence) || sequence.empty()) {
        throw std::runtime_error("Could not read nucleotide");
    }

    // Return the sequence
    return sequence;
}
// Helper method for converting nucleotide to an index
static int nucleotide_to_idx(const char nucleotide) {
    switch (nucleotide) {
        case 'A':
            return 0;
        case 'C':
            return 1;
        case 'G':
            return 2;
        case 'T':
            return 3;
        default:
            return -1;
    }
}

/**
 * @brief Helper function to print Viterbi run results
 *
 * Displays results of a Viterbi decoding run
 *
 * @param sequence nucleotide sequence
 * @param result ViterbiResult object containing numerical stability metrics
 * @param algorithm calculation type used: probability space, log, or JIT scaling
 * @param print_full_results full results printing of island states
 */
template<typename T>
static void print_viterbi_results(
    const std::string &sequence,
    const ViterbiResult<T> &result,
    const std::string &algorithm,
    bool print_full_results = false
) {
    if (!result.success) {
        std::cout << "Decoding unsuccessful.\n";
        return;
    }
    std::cout << "Decoding successful.\n";
    std::cout << std::setprecision(std::numeric_limits<T>::max_digits10);
    constexpr std::array<char, 4> nucleotides = {
        'A', 'C', 'G', 'T'
    };

    if (print_full_results == true) {
        // Print observed sequence.
        std::cout << "Observed sequence: ";
        for (const char nucleotide: sequence) {
            std::cout << nucleotide << "  ";
        }
        std::cout << '\n';

        // Print optimal hidden state sequence.
        std::cout << "Optimal path:      ";
        for (const int state: result.optimal_path) {
            const int nucleotide_idx = state % 4;
            const int region_idx = state / 4;

            std::cout << nucleotides[nucleotide_idx]
                    << (region_idx == 0 ? '+' : '-')
                    << ' ';
        }
        std::cout << '\n';

        // Print predicted CpG island membership
        std::cout << "Island membership: ";
        for (const int state: result.optimal_path) {
            std::cout << (state / 4 == 0 ? '+' : '-')
                    << "  ";
        }
        std::cout << '\n';
    }

    if (algorithm == "probability") {
        // Print probability of the optimal path
        std::cout << "Final probability: "
                << std::scientific
                << result.final_score << '\n';
    }
    // Log space
    if (algorithm == "log") {
        std::cout << "Final log-probability: "
                << std::scientific
                << result.final_score << '\n';
    }
    // JIT scaling
    if (algorithm == "scaled") {
        std::cout << "Final Scaled Score: "
                << std::scientific
                << result.final_score << '\n';

        std::cout << "Reconstructed Log-Probability: "
                << std::scientific
                << std::setprecision(std::numeric_limits<long double>::max_digits10)
                << result.reconstructed_log_probability << '\n';
        std::cout << "Scaling count: "
                << result.scaling_count << '\n';
    }
}

// Helper function to print underflow occurrences
/**
 * Helper function to print underflow occurrences
 *
 * @param observations reference to object containing numerical observations
 * @param algorithm calculation type used: probability space, log, or JIT scaling
 */
static void print_underflow_report(
    const ObserveUnderflow &observations,
    const std::string &algorithm
) {
    if (algorithm == "probability" || algorithm == "scaled") {
        std::cout << "First subnormal position: ";
        if (observations.first_subnormal_position.has_value()) {
            std::cout << observations.first_subnormal_position.value();
        } else {
            std::cout << "None";
        }
        std::cout << '\n';

        std::cout << "First underflow position: ";
        if (observations.first_underflow_position.has_value()) {
            std::cout << observations.first_underflow_position.value();
        } else {
            std::cout << "None";
        }
        std::cout << '\n';

        std::cout << "Subnormal count: "
                << observations.subnormal_count << '\n';

        std::cout << "Underflow count: "
                << observations.underflow_count << '\n';
        std::cout << "First all-zero position: ";
        if (observations.first_all_zero_position.has_value()) {
            std::cout << observations.first_all_zero_position.value();
        } else {
            std::cout << "None";
        }
        std::cout << '\n';
    }

    if (algorithm == "log") {
        std::cout << "First unreachable row position: ";
        if (observations.first_all_zero_position.has_value()) {
            std::cout << observations.first_all_zero_position.value();
        } else {
            std::cout << "None";
        }
        std::cout << '\n';
    }
}



#endif //INC_691G_PROJECT_UTILITY_H
