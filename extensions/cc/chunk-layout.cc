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

#include "chunk-layout.h"

#include "chunk-index-niantic.h"
#include "splat-utils.h"

#include <algorithm>
#include <cstring>
#include <future>
#include <numeric>
#include <thread>
#include <utility>

namespace spz {
namespace {
// Subtrees above this depth are split on their own threads (2^depth of them).
constexpr int kParallelDepth = 4;

// Spreads the low 21 bits of v so that two zero bits follow each one.
uint64_t spreadBits(uint64_t v) {
  v &= 0x1fffff;
  v = (v | v << 32) & 0x1f00000000ffff;
  v = (v | v << 16) & 0x1f0000ff0000ff;
  v = (v | v << 8) & 0x100f00f00f00f00f;
  v = (v | v << 4) & 0x10c30c30c30c30c3;
  v = (v | v << 2) & 0x1249249249249249;
  return v;
}

// Point i's place on a Z-order curve through the top 21 bits of each coordinate.
uint64_t mortonKey(const uint8_t* positions, uint32_t i) {
  uint64_t key = 0;
  for (int axis = 0; axis < 3; axis++) {
    const uint32_t offset = static_cast<uint32_t>(packedCoordinate(positions, i, axis) + (1 << 23));
    key |= spreadBits(offset >> 3) << axis;
  }
  return key;
}

// Arranges the point indices in [begin, end) so that every run of chunkPoints of them, counted from
// begin, is one leaf of a k-d tree: each node is cut across its box's longest axis, at a multiple
// of chunkPoints so that only the last run can be short. The order inside a run is left open.
void split(const uint8_t* positions, uint32_t* begin, uint32_t* end, size_t chunkPoints,
           int depth) {
  const size_t count = static_cast<size_t>(end - begin);
  if (count <= chunkPoints) return;

  int axis = 0;
  int32_t longest = -1;
  for (int a = 0; a < 3; a++) {
    int32_t lo = packedCoordinate(positions, *begin, a);
    int32_t hi = lo;
    for (const uint32_t* i = begin + 1; i < end; i++) {
      const int32_t v = packedCoordinate(positions, *i, a);
      lo = std::min(lo, v);
      hi = std::max(hi, v);
    }
    if (hi - lo > longest) {
      longest = hi - lo;
      axis = a;
    }
  }

  const size_t chunks = (count + chunkPoints - 1) / chunkPoints;
  uint32_t* middle = begin + (chunks + 1) / 2 * chunkPoints;
  // Ties break on the index, so a file's layout is reproducible.
  std::nth_element(begin, middle, end, [positions, axis](uint32_t a, uint32_t b) {
    const int32_t va = packedCoordinate(positions, a, axis);
    const int32_t vb = packedCoordinate(positions, b, axis);
    return va != vb ? va < vb : a < b;
  });

#if !defined(__EMSCRIPTEN__)  // no threads on WASM, as in zstd-batch.cc
  if (depth < kParallelDepth) {
    auto left = std::async(std::launch::async, split, positions, begin, middle, chunkPoints,
                           depth + 1);
    split(positions, middle, end, chunkPoints, depth + 1);
    left.get();
    return;
  }
#endif
  split(positions, begin, middle, chunkPoints, depth + 1);
  split(positions, middle, end, chunkPoints, depth + 1);
}

// Replaces buffer's rows with rows order[0], order[1], ...
void reorderRows(std::vector<uint8_t>* buffer, const std::vector<uint32_t>& order) {
  if (buffer->empty()) return;
  const size_t stride = buffer->size() / order.size();
  std::vector<uint8_t> reordered(buffer->size());
  for (size_t i = 0; i < order.size(); i++) {
    std::memcpy(reordered.data() + i * stride, buffer->data() + size_t{order[i]} * stride, stride);
  }
  buffer->swap(reordered);
}

// Sorts the point indices in [begin, end) along the Z-order curve.
void sortInZOrder(const uint8_t* positions, uint32_t* begin, uint32_t* end) {
  std::vector<std::pair<uint64_t, uint32_t>> keyed;
  keyed.reserve(static_cast<size_t>(end - begin));
  for (const uint32_t* i = begin; i < end; i++) {
    keyed.emplace_back(mortonKey(positions, *i), *i);
  }
  // Ties break on the index, so a file's layout is reproducible.
  std::sort(keyed.begin(), keyed.end());
  for (const auto& entry : keyed) {
    *begin++ = entry.second;
  }
}

bool canReorder(const PackedGaussians& packed, const char* caller) {
  if (packed.numPoints <= 0 || packed.usesFloat16()) {
    SpzLog("[SPZ ERROR] %s: needs points in the version 2+ layout", caller);
    return false;
  }
  const size_t numPoints = static_cast<size_t>(packed.numPoints);
  bool sized = packed.positions.size() == numPoints * 9;
  for (auto attr : kAllSplatAttributes) {
    sized = sized && packedBuffer(packed, attr).size() % numPoints == 0;
  }
  if (!sized) {
    SpzLog("[SPZ ERROR] %s: the cloud's buffers don't match its %zu points", caller, numPoints);
    return false;
  }
  for (const auto& extension : packed.extensions) {
    if (dynamic_cast<const SpzFramedExtension*>(extension.get())) {
      SpzLog("[SPZ ERROR] %s: extension 0x%08x holds per-point data, which reordering would detach "
             "from its points", caller, static_cast<unsigned>(extension->extensionType));
      return false;
    }
  }
  return true;
}
}  // namespace

bool orderInChunks(PackedGaussians* packed, std::vector<uint32_t> order,
                   const std::vector<int32_t>& chunkCounts) {
  if (!canReorder(*packed, "orderInChunks")) return false;
  const size_t numPoints = static_cast<size_t>(packed->numPoints);
  uint64_t total = 0;  // 64 bits: the counts can pass 2^32 where size_t is 32 bits (WASM)
  for (int32_t count : chunkCounts) {
    total += static_cast<uint64_t>(std::max(count, 0));
  }
  std::vector<bool> seen(numPoints, false);
  bool isPermutation = order.size() == numPoints;
  for (size_t i = 0; isPermutation && i < numPoints; i++) {
    isPermutation = order[i] < numPoints && !seen[order[i]];
    if (isPermutation) seen[order[i]] = true;
  }
  if (!isPermutation || total != numPoints ||
      std::any_of(chunkCounts.begin(), chunkCounts.end(), [](int32_t c) { return c <= 0; })) {
    SpzLog("[SPZ ERROR] orderInChunks: order must hold each of the %zu points once, and the chunks "
           "must hold at least one point each and all of them together", numPoints);
    return false;
  }

  std::vector<uint32_t*> starts(chunkCounts.size() + 1, order.data());
  for (size_t c = 0; c < chunkCounts.size(); c++) {
    starts[c + 1] = starts[c] + chunkCounts[c];
  }
  const uint8_t* positions = packed->positions.data();
  const auto sortChunks = [&starts, positions](size_t first, size_t last) {
    for (size_t c = first; c < last; c++) {
      sortInZOrder(positions, starts[c], starts[c + 1]);
    }
  };
#if !defined(__EMSCRIPTEN__)  // no threads on WASM, as in zstd-batch.cc
  const size_t threads = std::min<size_t>(std::max(1u, std::thread::hardware_concurrency()),
                                          chunkCounts.size());
  std::vector<std::future<void>> pending;
  for (size_t t = 1; t < threads; t++) {
    pending.push_back(std::async(std::launch::async, sortChunks, chunkCounts.size() * t / threads,
                                 chunkCounts.size() * (t + 1) / threads));
  }
  sortChunks(0, chunkCounts.size() / threads);
  for (auto& task : pending) {
    task.get();
  }
#else
  sortChunks(0, chunkCounts.size());
#endif

  for (auto attr : kAllSplatAttributes) {
    reorderRows(&packedBuffer(*packed, attr), order);
  }
  return true;
}

bool chunksAreInZOrder(const PackedGaussians& packed, const std::vector<int32_t>& chunkCounts) {
  uint64_t total = 0;
  for (int32_t count : chunkCounts) {
    if (count <= 0) return false;
    total += static_cast<uint64_t>(count);
  }
  if (packed.usesFloat16() || total * 9 > packed.positions.size()) return false;

  const uint8_t* positions = packed.positions.data();
  uint32_t i = 0;
  for (int32_t count : chunkCounts) {
    uint64_t previous = 0;
    for (const uint32_t end = i + static_cast<uint32_t>(count); i < end; i++) {
      const uint64_t key = mortonKey(positions, i);
      if (key < previous) return false;
      previous = key;
    }
  }
  return true;
}

std::vector<int32_t> orderSpatially(PackedGaussians* packed, int32_t chunkPoints) {
  if (chunkPoints <= 0) {
    SpzLog("[SPZ ERROR] orderSpatially: needs a chunk size");
    return {};
  }
  if (!canReorder(*packed, "orderSpatially")) return {};

  const size_t numPoints = static_cast<size_t>(packed->numPoints);
  std::vector<uint32_t> order(numPoints);
  std::iota(order.begin(), order.end(), 0u);
  split(packed->positions.data(), order.data(), order.data() + numPoints,
        static_cast<size_t>(chunkPoints), 0);

  std::vector<int32_t> counts(numPoints / chunkPoints, chunkPoints);
  if (numPoints % chunkPoints != 0) {
    counts.push_back(static_cast<int32_t>(numPoints % chunkPoints));
  }
  if (!orderInChunks(packed, std::move(order), counts)) return {};
  return counts;
}

}  // namespace spz
