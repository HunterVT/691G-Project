#ifndef INC_691G_PROJECT_SEGMENT_SEQUENCES_H
#define INC_691G_PROJECT_SEGMENT_SEQUENCES_H

#include <cstddef>
#include <filesystem>
#include <vector>
#include <string>

#include "utility.h"

// Struct for recording start and end of a sequence
struct SequenceSegment {
    std::size_t start;
    std::size_t end;
};

/**
 * Helper function to find valid nucleotide segments in a genome
 * A valid sequence is a contiguous sequence of known nucleotides
 *
 * @param sequence nucleotide sequence
 */
static std::vector<SequenceSegment> find_valid_segments(
    const std::string& sequence
) {
    std::vector<SequenceSegment> segments;

    // Identify contiguous stretches of valid nucleotides
    bool start = false;
    bool end = false;
    std::size_t temp_start = 0;
    std::size_t temp_end = 0;
    for (std::size_t i = 0; i < sequence.length(); ++i) {
        const bool is_valid = nucleotide_to_idx(sequence[i]) != -1;

        // Start recording sequence
        if (is_valid && start == false) {
            start = true;
            temp_start = i;
        }
        // End the sequence
        else if (!is_valid && start == true) {
            end = true;
            temp_end = i;
        }
        // Record the indices of the sequence
        if (start && end) {
            segments.push_back(SequenceSegment{temp_start, temp_end});
            start = false;
            end = false;
        }

    }
    // End of sequence
    if (start) {
        segments.push_back(
            SequenceSegment{temp_start, sequence.size()}
        );
    }
    return segments;
}

#endif //INC_691G_PROJECT_SEGMENT_SEQUENCES_H
