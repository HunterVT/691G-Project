//
// Created by hunter-vt on 11/19/26.
//

#include <iostream>
#include <string>

#include "include/hmm.h"
#include "include/utility.h"
#include "include/execution.h"


int main(int argc, char* argv[]) {

    if (argc != 5) {
        std::cerr << "Usage: " << argv[0] << " <path_to_sequence> <float, double, or 'long_double'> <algorithm>"
                                             " <mode>\n";
        return 1;
    }

    const std::string data_type = argv[2];
    const std::string algorithm = argv[3];
    const std::string mode = argv[4];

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
    if (data_type == "float") {
        run_viterbi(hmm_float, sequence, data_type, algorithm, mode);
    }
    else if (data_type == "double") {
        run_viterbi(hmm_double, sequence, data_type, algorithm, mode);
    }
    else if (data_type == "long_double") {
        run_viterbi(hmm_long_double, sequence, data_type, algorithm, mode);
    }



    return 0;
}
