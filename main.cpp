//
// Created by hunter-vt on 11/19/26.
//

#include <iostream>
#include <vector>
#include <iomanip>
#include <string>
#include<fstream>
#include <chrono>

#include "include/hmm.h"
#include "include/viterbi_general.h"
#include "include/viterbi_probability.h"
#include "include/utility.h"
#include "include/viterbi_log.h"
#include "include/viterbi_scaled.h"


int main(int argc, char* argv[]) {

    if (argc != 4) {
        std::cerr << "Usage: " << argv[0] << " <path_to_sequence> <float, double, or 'long_double'> <algorithm>\n";
        return 1;
    }

    const std::string sequence = read_sequence(argv[1]);

    const std::string data_type = argv[2];

    const std::string algorithm = argv[3];

    if (data_type != "float" && data_type != "double" && data_type != "long_double") {
        std::cerr << "Invalid data type: Use float, double, or long_double" << std::endl;
        return 1;
    }

    if (algorithm != "probability" && algorithm != "log" && algorithm != "scaled") {
        std::cerr << "Invalid algorithm: Use probability, log, or scaled" << std::endl;
        return 1;
    }

    auto hmm_float = construct_synthetic_hmm<float>();
    auto hmm_double = construct_synthetic_hmm<double>();
    auto hmm_long_double = construct_synthetic_hmm<long double>();

    if (!validate_hmm(hmm_float) ||
        !validate_hmm(hmm_double) ||
        !validate_hmm(hmm_long_double)) {
        return 1;
        }
/**
    const std::string sequence =
        "ATATATATATATATATATAT"
        "CGCGCGCGCGCGCGCGCGCG"
        "ATATATATATATATATATAT";
    */

    // const std::string sequence(20000, 'A');

    if (algorithm == "log") {
        std::cerr << "\n--- Converting to log space ---\n";
        hmm_float = convert_to_log(hmm_float);
        hmm_double = convert_to_log(hmm_double);
        hmm_long_double = convert_to_log(hmm_long_double);
        if (data_type == "float") {
            // Get duration and run viterbi
            const auto float_start = std::chrono::steady_clock::now();
            const auto result_float = viterbi_log(hmm_float, sequence);
            const auto float_end = std::chrono::steady_clock::now();
            std::chrono::duration<double, std::milli> float_duration_ms = float_end - float_start;

            // Print results
            std::cout << "\n--- Float ---\n";
            std::cout << "\nInput Size: " + std::to_string(sequence.size()) + " base pairs\n";
            print_viterbi_results(sequence, result_float, algorithm);
            print_underflow_report(result_float.underflow_observations, algorithm);
            std::cout << "Duration: " + std::to_string(float_duration_ms.count()) + "ms" << std::endl;
        }

        if (data_type == "double") {

            // Get duration and run viterbi
            const auto double_start = std::chrono::steady_clock::now();
            const auto result_double = viterbi_log(hmm_double, sequence);
            const auto double_end = std::chrono::steady_clock::now();
            std::chrono::duration<double, std::milli> double_duration_ms = double_end - double_start;

            // Print results
            std::cout << "\n--- Double ---\n";
            std::cout << "\nInput Size: " + std::to_string(sequence.size()) + " base pairs\n";
            print_viterbi_results(sequence, result_double, algorithm);
            print_underflow_report(result_double.underflow_observations, algorithm);
            std::cout << "Duration: " + std::to_string(double_duration_ms.count()) + "ms" << std::endl;

        }

        if (data_type == "long_double") {
            // Get duration and run viterbi
            const auto long_double_start = std::chrono::steady_clock::now();
            const auto result_long_double = viterbi_log(hmm_long_double, sequence);
            const auto long_double_end = std::chrono::steady_clock::now();
            std::chrono::duration<double, std::milli> long_double_duration_ms = long_double_end - long_double_start;

            // Print results
            std::cout << "\n--- Long Double ---\n";
            std::cout << "\nInput Size: " + std::to_string(sequence.size()) + " base pairs\n";
            print_viterbi_results(sequence, result_long_double, algorithm);
            print_underflow_report(result_long_double.underflow_observations, algorithm);
            std::cout << "Duration: " + std::to_string(long_double_duration_ms.count()) + "ms" << std::endl;
        }

    }

    if (algorithm == "probability") {
        if (data_type == "float") {
            // Get duration and run viterbi
            const auto float_start = std::chrono::steady_clock::now();
            const auto result_float = viterbi(hmm_float, sequence);
            const auto float_end = std::chrono::steady_clock::now();
            std::chrono::duration<double, std::milli> float_duration_ms = float_end - float_start;

            // Print results
            std::cout << "\n--- Float ---\n";
            std::cout << "\nInput Size: " + std::to_string(sequence.size()) + " base pairs\n";
            print_viterbi_results(sequence, result_float, algorithm);
            print_underflow_report(result_float.underflow_observations, algorithm);
            std::cout << "Duration: " + std::to_string(float_duration_ms.count()) + "ms" << std::endl;
        }

        if (data_type == "double") {

            // Get duration and run viterbi
            const auto double_start = std::chrono::steady_clock::now();
            const auto result_double = viterbi(hmm_double, sequence);
            const auto double_end = std::chrono::steady_clock::now();
            std::chrono::duration<double, std::milli> double_duration_ms = double_end - double_start;

            // Print results
            std::cout << "\n--- Double ---\n";
            std::cout << "\nInput Size: " + std::to_string(sequence.size()) + " base pairs\n";
            print_viterbi_results(sequence, result_double, algorithm);
            print_underflow_report(result_double.underflow_observations, algorithm);
            std::cout << "Duration: " + std::to_string(double_duration_ms.count()) + "ms" << std::endl;

        }

        if (data_type == "long_double") {
            // Get duration and run viterbi
            const auto long_double_start = std::chrono::steady_clock::now();
            const auto result_long_double = viterbi(hmm_long_double, sequence);
            const auto long_double_end = std::chrono::steady_clock::now();
            std::chrono::duration<double, std::milli> long_double_duration_ms = long_double_end - long_double_start;

            // Print results
            std::cout << "\n--- Long Double ---\n";
            std::cout << "\nInput Size: " + std::to_string(sequence.size()) + " base pairs\n";
            print_viterbi_results(sequence, result_long_double, algorithm);
            print_underflow_report(result_long_double.underflow_observations, algorithm);
            std::cout << "Duration: " + std::to_string(long_double_duration_ms.count()) + "ms" << std::endl;
        }
    }

    if (algorithm == "scaled") {
        if (data_type == "float") {
            // Get duration and run viterbi
            const auto float_start = std::chrono::steady_clock::now();
            const auto result_float = viterbi_scaled(hmm_float, sequence);
            const auto float_end = std::chrono::steady_clock::now();
            std::chrono::duration<double, std::milli> float_duration_ms = float_end - float_start;

            // Print results
            std::cout << "\n--- Float ---\n";
            std::cout << "\nInput Size: " + std::to_string(sequence.size()) + " base pairs\n";
            print_viterbi_results(sequence, result_float, algorithm);
            print_underflow_report(result_float.underflow_observations, algorithm);
            std::cout << "Duration: " + std::to_string(float_duration_ms.count()) + "ms" << std::endl;
        }

        if (data_type == "double") {

            // Get duration and run viterbi
            const auto double_start = std::chrono::steady_clock::now();
            const auto result_double = viterbi_scaled(hmm_double, sequence);
            const auto double_end = std::chrono::steady_clock::now();
            std::chrono::duration<double, std::milli> double_duration_ms = double_end - double_start;

            // Print results
            std::cout << "\n--- Double ---\n";
            std::cout << "\nInput Size: " + std::to_string(sequence.size()) + " base pairs\n";
            print_viterbi_results(sequence, result_double, algorithm);
            print_underflow_report(result_double.underflow_observations, algorithm);
            std::cout << "Duration: " + std::to_string(double_duration_ms.count()) + "ms" << std::endl;

        }

        if (data_type == "long_double") {
            // Get duration and run viterbi
            const auto long_double_start = std::chrono::steady_clock::now();
            const auto result_long_double = viterbi_scaled(hmm_long_double, sequence);
            const auto long_double_end = std::chrono::steady_clock::now();
            std::chrono::duration<double, std::milli> long_double_duration_ms = long_double_end - long_double_start;

            // Print results
            std::cout << "\n--- Long Double ---\n";
            std::cout << "\nInput Size: " + std::to_string(sequence.size()) + " base pairs\n";
            print_viterbi_results(sequence, result_long_double, algorithm);
            print_underflow_report(result_long_double.underflow_observations, algorithm);
            std::cout << "Duration: " + std::to_string(long_double_duration_ms.count()) + "ms" << std::endl;
        }
    }



    return 0;
}
