#ifndef INC_691G_PROJECT_CONSTRUCT_EMPICIAL_HMM_H
#define INC_691G_PROJECT_CONSTRUCT_EMPICIAL_HMM_H

#include "hmm.h"
#include <string>
#include <iostream>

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
    // Estimate initial state probabilities

    // Estimate transition probabilities

    // Construct emission matrix

    return hmm;
}
#endif //INC_691G_PROJECT_CONSTRUCT_EMPICIAL_HMM_H
