/*
MIT License

Copyright (c) 2026 Niantic Spatial

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/

#ifndef SPZ_CHUNK_LAYOUT_H_
#define SPZ_CHUNK_LAYOUT_H_

#include <cstdint>
#include <vector>

#include "load-spz.h"

namespace spz {

// Reorders packed's points so that every run of chunkPoints consecutive points fills a compact box
// (a k-d split of the centers), and returns the points in each run, for saveSpzChunked: chunkPoints
// each, then the remainder. The points themselves are unchanged. Returns an empty vector (after
// logging) for a cloud that can't be reordered: one without points, in the version 1 float16
// layout, or carrying per-point extension data, which would no longer match its points.
std::vector<int32_t> orderSpatially(PackedGaussians* packed, int32_t chunkPoints);

// Reorders packed's points into a caller's chunks, for saveSpzChunked: chunk c gets the next
// chunkCounts[c] entries of order, which names each point once by its current index. Which points
// a chunk holds and the order of the chunks are the caller's; inside a chunk the points are put in
// Z-order, the order saveSpzChunked requires. Returns false (after logging) if order isn't a
// permutation of the points, if the counts don't add up to them, or for a cloud orderSpatially
// refuses.
bool orderInChunks(PackedGaussians* packed, std::vector<uint32_t> order,
                   const std::vector<int32_t>& chunkCounts);

// Whether the points of every chunk follow the Z-order curve through their centers (bit 0 of the
// key from x), which keeps a chunk's neighbours in space close in memory and in the streams.
// False too for chunks that aren't in packed: counts that aren't positive or that run past its
// points, or the version 1 float16 layout.
bool chunksAreInZOrder(const PackedGaussians& packed, const std::vector<int32_t>& chunkCounts);

}  // namespace spz

#endif  // SPZ_CHUNK_LAYOUT_H_
