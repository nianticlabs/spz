#include <charconv>
#include <cstring>
#include <fstream>
#include <iostream>
#include <vector>

#include "cc/load-spz.h"
#include "chunk-layout.h"

// Rewrites a version 3 or 4 .spz as a chunked version 4 file: the same packed points, reordered into compact
// regions of space, each core stream cut into one zstd frame per chunk.
int main(int argc, char *argv[]) {
    if (argc < 3) {
        std::cerr << "Usage: spz_chunk <input.spz> <output.spz> [points per chunk = 65536]" << std::endl;
        return 1;
    }
    int chunkPoints = 65536;
    if (argc > 3) {
        const char *end = argv[3] + std::strlen(argv[3]);
        const auto parsed = std::from_chars(argv[3], end, chunkPoints);
        if (parsed.ec != std::errc() || parsed.ptr != end || chunkPoints <= 0) {
            std::cerr << "Error: points per chunk must be a positive whole number, not " << argv[3] << std::endl;
            return 1;
        }
    }

    spz::PackedGaussians packed;
    {
        std::ifstream in(argv[1], std::ios::binary | std::ios::ate);
        if (!in.good()) {
            std::cerr << "Error: unable to open " << argv[1] << std::endl;
            return 1;
        }
        std::vector<uint8_t> data(static_cast<size_t>(in.tellg()));
        in.seekg(0, std::ios::beg);
        in.read(reinterpret_cast<char *>(data.data()), static_cast<std::streamsize>(data.size()));
        // Every extension this build knows is loaded and kept; a record it doesn't know is dropped,
        // with a warning, as in any load and save.
        spz::UnpackOptions options;
        options.customAttributes = std::nullopt;
        packed = spz::loadSpzPacked(data.data(), data.size(), options);
    }
    if (packed.numPoints == 0) {
        std::cerr << "Error: unable to load " << argv[1] << std::endl;
        return 1;
    }
    if (packed.version < 3) {
        std::cerr << "Error: " << argv[1] << " is a version " << packed.version
                  << " file; chunked files need version 3 or 4 input. Save it as version 4 first."
                  << std::endl;
        return 1;
    }

    const std::vector<int32_t> counts = spz::orderSpatially(&packed, chunkPoints);
    if (counts.empty() || !spz::saveSpzChunked(packed, counts, argv[2])) {
        std::cerr << "Error: unable to write " << argv[2] << std::endl;
        return 1;
    }
    std::cout << "Wrote " << packed.numPoints << " points in " << counts.size() << " chunks" << std::endl;
    return 0;
}
