#ifndef INC_691G_PROJECT_RUN_VITERBI_H
#define INC_691G_PROJECT_RUN_VITERBI_H

#include <string>

#include "hmm.h"
#include "viterbi_general.h"
#include "viterbi_probability.h"
#include "viterbi_log.h"
#include "viterbi_scaled.h"
#include "viterbi_rolling_row.h"
#include "viterbi_checkpoint.h"

/**
 * Helper function to print underflow occurrences
 *
 * @param hmm reference to hmm being used
 * @param sequence reference to nucleotide sequence
 * @param algorithm calculation type used: probability space, log, or JIT scaling
 * @param mode identifies the storage strategy: full, rolling rows, or checkpointing
 * @returns result ViterbiResult object containing numerical stability metrics
 */
template <typename T>
static ViterbiResult<T> decode_sequence(
    const HMM<T>& hmm,
    const std::string& sequence,
    const std::string& algorithm,
    const std::string& mode
) {
    ViterbiResult<T> result{};

    // Select numerical algorithm and storage mode, calls appropriate implementation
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
    return result;
}




#endif //INC_691G_PROJECT_RUN_VITERBI_H
