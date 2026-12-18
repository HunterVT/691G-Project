#ifndef INC_691G_PROJECT_EXECUTION_H
#define INC_691G_PROJECT_EXECUTION_H

#include <string>
#include <chrono>
#include <iostream>
#include <iomanip>
#include <limits>

#include "hmm.h"
#include "viterbi_general.h"
#include "utility.h"
#include "run_viterbi.h"
#include "segment_decoding.h"
#include "export_prediction.h"

// Execution wrapper for benchmarks
/**
 * Helper method for finding printing segmented viterbi results
 *
 * @param result SegmentedViterbiResult object containing metrics
 */
static void print_segmented_viterbi_results(
    const SegmentedViterbiResult& result
) {
    if (result.success) {
        std::cout << "Decoding successful.\n";
    }
    else {
        std::cout << "Decoding unsuccessful.\n";
    }

    std::cout << "Total segments: "
              << result.total_segments << '\n';

    std::cout << "Successful segments: "
              << result.successful_segments << '\n';

    std::cout << "Failed segments: "
              << result.failed_segments << '\n';

    std::cout << "Known nucleotides: "
              << result.known_nucleotides << '\n';

    std::cout << "Unknown nucleotides: "
              << result.unknown_nucleotides << '\n';

    std::cout << "Total log-probability: "
              << std::scientific
              << std::setprecision(
                  std::numeric_limits<long double>::max_digits10
              )
              << result.total_log_probability << '\n';

    std::cout << "Scaling count: "
              << result.scaling_count << '\n';
}
/**
 * Helper method for running Viterbi's algorithm
 *
 * @param hmm HMM used for testing
 * @param sequence nucleotide sequence
 * @param data_type float, double, or long double
 * @param algorithm calculation type used: probability space, log, or JIT scaling
 * @param mode identifies the storage strategy: full, rolling rows, or checkpointing
 * @param chromosome name of chromosome being tested on
 * @param output_filepath where output files are written
 */
template <typename T>
static void run_viterbi(
    HMM<T> hmm,
    const std::string& sequence,
    const std::string& data_type,
    const std::string& algorithm,
    const std::string& mode,
    const std::string& chromosome = "",
    const std::string& output_filepath = ""
) {
    SegmentedViterbiResult result{};
    if (algorithm == "log") {
        std::cerr << "\n--- Converting to log space ---\n";
        hmm = convert_to_log(hmm);
    }
    // Start time
    const auto start = std::chrono::steady_clock::now();
    // Decode segmented sequence
    result = decode_segmented_sequence(
    hmm,
    sequence,
    algorithm,
    mode
);
    // End time
    const auto end = std::chrono::steady_clock::now();
    std::chrono::duration<double, std::milli> duration_ms =
        end - start;
    // Display results
    std::cout << "\n--- Viterbi Decoding ---\n";
    std::cout << "Data type: " << data_type << '\n';
    std::cout << "Algorithm: " << algorithm << '\n';
    std::cout << "Mode: " << mode << '\n';
    std::cout << "\nInput Size: " + std::to_string(sequence.size()) + " base pairs\n";
    print_segmented_viterbi_results(result);
    print_underflow_report(result.underflow_observations, algorithm);
    std::cout << "Duration: " + std::to_string(duration_ms.count()) + "ms" << std::endl;

    // Export path results
    // Export predicted CpG islands if requested
    if (!output_filepath.empty()) {
        if (result.success) {
            const auto islands =
                find_predicted_islands(result.optimal_path);

            export_predicted_islands(
                islands,
                chromosome,
                output_filepath
            );

            std::cout << "Predicted islands: "
                      << islands.size() << '\n';

            std::cout << "Predictions exported to: "
                      << output_filepath << '\n';
        }
        else {
            std::cerr << "Prediction export skipped due to decoding failure.\n";
        }
    }
}





#endif //INC_691G_PROJECT_EXECUTION_H
