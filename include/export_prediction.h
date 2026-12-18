#ifndef INC_691G_PROJECT_EXPORT_PREDICTION_H
#define INC_691G_PROJECT_EXPORT_PREDICTION_H
#include <cstddef>
#include <vector>

#include <fstream>
#include <string>
#include <stdexcept>

// Struct defininind CpG islands
struct CpGIsland {
    std::size_t start;
    std::size_t end;
};

/**
 * Helper method for finding predicted CpG islands
 *
 * @param optimal_path vector containing optimal traceback path
 * @returns CpGIsland vector
 */
static std::vector<CpGIsland> find_predicted_islands(
    const std::vector<int>& optimal_path
) {
    std::vector<CpGIsland> islands;

    // Identify contiguous predicted CpG islands
    bool start = false;
    bool end = false;
    std::size_t temp_start = 0;
    std::size_t temp_end = 0;
    for (std::size_t i = 0; i < optimal_path.size(); ++i) {
        const bool is_island = optimal_path[i] >= 0 && optimal_path[i] < 4;

        // Island segment starts
        if (is_island && start == false) {
            start = true;
            temp_start = i;
        }
        // Island segment ends
        else if (!is_island && start == true) {
            end = true;
            temp_end = i;
        }
        // Record start and end of an island, reset start and end
        if (start && end) {
            islands.push_back(CpGIsland{temp_start, temp_end});
            start = false;
            end = false;
        }

    }
    // If start is true and we reach the end of the sequence
    if (start) {
        islands.push_back(
            CpGIsland{temp_start, optimal_path.size()}
        );
    }

    return islands;
}
/**
 * Helper method for exporting CpG island predicitons
 *
 * @param islands recorded predicted CpG islands
 * @param chromosome hg38 chromosome name being estimated against
 * @param filepath where the island prediction is written
 */
static void export_predicted_islands(
    const std::vector<CpGIsland>& islands,
    const std::string& chromosome,
    const std::string& filepath
) {
    // Open output file
    std::ofstream outFile(filepath);

    // Verify that the file opened successfully
    if (!outFile.is_open()) {
        throw std::runtime_error("Unable to open output file.");
    }

    // Write predicted island intervals
    for (const auto& island : islands) {
        outFile << chromosome << '\t'
        << island.start << '\t'
        << island.end << '\n'
        ;
    }
    outFile.close();
    // Verify that writing succeeded
    if (!outFile) {
        throw std::runtime_error("Unable to close output file.");
    }
}

#endif //INC_691G_PROJECT_EXPORT_PREDICTION_H
