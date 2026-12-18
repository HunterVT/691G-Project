#ifndef INC_691G_PROJECT_VITERBI_GENERAL_H
#define INC_691G_PROJECT_VITERBI_GENERAL_H

#include <optional>
#include <vector>

// Structs used to record benchmarking metrics

struct ObserveUnderflow {
    // First position containing a subnormal candidate score
    std::optional<std::size_t> first_subnormal_position{};

    // First position where a positive multiplication rounds to zero
    std::optional<std::size_t> first_underflow_position{};

    // First position where all Viterbi scores are zero
    std::optional<std::size_t> first_all_zero_position{};

    // Total number of subnormal candidate scores
    std::size_t subnormal_count = 0;

    // Total number of multiplications that underflow to zero
    std::size_t underflow_count = 0;
};

template <typename T>
struct ViterbiResult {
    // Final maximum score
    T final_score = 0;
    // Final state
    int final_state = -1;
    // Optimal path
    std::vector<int> optimal_path{};
    // Whether decoding was successful
    bool success = false;

    std::size_t scaling_count = 0;
    long double reconstructed_log_probability = 0.0L;

    ObserveUnderflow underflow_observations;
};

#endif //INC_691G_PROJECT_VITERBI_GENERAL_H
