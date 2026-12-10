#ifndef INC_691G_PROJECT_EXECUTION_H
#define INC_691G_PROJECT_EXECUTION_H

#include <string>
#include <chrono>
#include <iostream>

#include "hmm.h"
#include "viterbi_general.h"
#include "utility.h"
#include "viterbi_probability.h"
#include "viterbi_log.h"
#include "viterbi_scaled.h"
#include "viterbi_rolling_row.h"
#include "viterbi_checkpoint.h"

template <typename T>
static void run_viterbi(
    HMM<T> hmm,
    const std::string& sequence,
    const std::string& data_type,
    const std::string& algorithm,
    const std::string& mode
) {
    ViterbiResult<T> result{};
    if (algorithm == "log") {
        std::cerr << "\n--- Converting to log space ---\n";
        hmm = convert_to_log(hmm);
    }

    const auto start = std::chrono::steady_clock::now();
    if (algorithm == "probability") {
        if (mode == "full") {
            result = viterbi(hmm, sequence);
        }
        else if (mode == "rolling") {
            result = viterbi_rolling_row(hmm, sequence, algorithm);
        }
        else if (mode == "checkpoint") {
            result = viterbi_checkpoint(hmm, sequence, algorithm);
        }
    }
    else if (algorithm == "log") {
        if (mode == "full") {
            result = viterbi_log(hmm, sequence);
        }
        else if (mode == "rolling") {
            result = viterbi_rolling_row(hmm, sequence, algorithm);
        }
        else if (mode == "checkpoint") {
            result = viterbi_checkpoint(hmm, sequence, algorithm);
        }
    }
    else if (algorithm == "scaled") {
        if (mode == "full") {
            result = viterbi_scaled(hmm, sequence);
        }
        else if (mode == "rolling") {
            result = viterbi_rolling_row(hmm, sequence, algorithm);
        }
        else if (mode == "checkpoint") {
            result = viterbi_checkpoint(hmm, sequence, algorithm);
        }
    }
    const auto end = std::chrono::steady_clock::now();
    std::chrono::duration<double, std::milli> duration_ms =
        end - start;

    std::cout << "\n--- Viterbi Decoding ---\n";
    std::cout << "Data type: " << data_type << '\n';
    std::cout << "Algorithm: " << algorithm << '\n';
    std::cout << "Mode: " << mode << '\n';
    std::cout << "\nInput Size: " + std::to_string(sequence.size()) + " base pairs\n";
    print_viterbi_results(sequence, result, algorithm);
    print_underflow_report(result.underflow_observations, algorithm);
    std::cout << "Duration: " + std::to_string(duration_ms.count()) + "ms" << std::endl;
}


#endif //INC_691G_PROJECT_EXECUTION_H
