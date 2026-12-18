#include <iostream>
#include <string>

#include "include/construct_empirical_hmm.h"
#include "include/hmm.h"
#include "include/utility.h"
#include "include/execution.h"
#include "include/segment_sequences.h"
#include "include/segment_decoding.h"
#include "include/export_prediction.h"


int main(int argc, char* argv[]) {

    // Arguments
    if (argc < 5 || argc > 8) {
        std::cerr << "Usage: " << argv[0]
                  << " <path_to_sequence>"
                  << " <data_type>"
                  << " <algorithm>"
                  << " <mode>"
                  << " [empirical_count_file_path]"
                  << " [chromosome output_filepath]\n";
        return 1;
    }

    const std::string data_type = argv[2];
    const std::string algorithm = argv[3];
    const std::string mode = argv[4];

    const bool use_empirical_hmm = (argc == 6 || argc == 8);
    const bool export_predictions = (argc == 7 || argc == 8);

    std::string empirical_filepath;
    std::string chromosome;
    std::string output_filepath;

    int optional_arg_idx = 5;

    // Set the empirical file path
    if (use_empirical_hmm) {
        empirical_filepath = argv[optional_arg_idx];
        optional_arg_idx++;
    }
    // If we want to export predictions
    if (export_predictions) {
        chromosome = argv[optional_arg_idx];
        output_filepath = argv[optional_arg_idx + 1];
    }

    // Argument verification
    if (data_type != "float" && data_type != "double" && data_type != "long_double") {
        std::cerr << "Invalid data type: Use float, double, or long_double" << std::endl;
        return 1;
    }

    if (algorithm != "probability" && algorithm != "log" && algorithm != "scaled") {
        std::cerr << "Invalid algorithm: Use probability, log, or scaled" << std::endl;
        return 1;
    }

    if (mode != "full" && mode != "rolling" && mode != "checkpoint") {
        std::cerr << "Invalid mode: Use full, rolling, or checkpoint"
                  << std::endl;
        return 1;
    }

    const std::string sequence = read_sequence(argv[1]);

    HMM<float> hmm_float{};
    HMM<double> hmm_double{};
    HMM<long double> hmm_long_double{};

    // Construct the needed HMM for experiments
    if (use_empirical_hmm) {
        std::cout << "HMM model: Empirical\n";
        std::cout << "Count file: " << empirical_filepath << "\n";
        hmm_float = construct_empirical_hmm<float>(empirical_filepath);
        hmm_double = construct_empirical_hmm<double>(empirical_filepath);
        hmm_long_double = construct_empirical_hmm<long double>(empirical_filepath);
    }
    else {
        std::cout << "HMM model: Synthetic\n";
        hmm_float = construct_synthetic_hmm<float>();
        hmm_double = construct_synthetic_hmm<double>();
        hmm_long_double = construct_synthetic_hmm<long double>();
    }

    // Validate HMM
    if (!validate_hmm(hmm_float) ||
        !validate_hmm(hmm_double) ||
        !validate_hmm(hmm_long_double)) {
        return 1;
        }

    // Run the needed implementation
    if (data_type == "float") {
        run_viterbi(hmm_float, sequence, data_type, algorithm, mode, chromosome, output_filepath);
    }
    else if (data_type == "double") {
        run_viterbi(hmm_double, sequence, data_type, algorithm, mode, chromosome, output_filepath);
    }
    else if (data_type == "long_double") {
        run_viterbi(hmm_long_double, sequence, data_type, algorithm, mode, chromosome, output_filepath);
    }

    return 0;
}
