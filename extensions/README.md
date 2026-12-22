# SPZ Extensions

Extensions allow vendor-specific or application-specific data to be stored in SPZ files alongside the core Gaussian splat data. Multiple extensions from different vendors can coexist in the same file; unknown extension types are skipped during parsing so readers only need to understand the extensions they care about.

## Extension record format

Extensions use a **length-delimited per-record** format regardless of where they are stored:

```
[ u32 type ][ u32 byteLength ][ payload... ]
```

- **type** — 4-byte extension type ID (e.g. `0xADBE0002` for Adobe safe orbit camera).
- **byteLength** — 4-byte length in bytes of the following payload.
- **payload** — exactly `byteLength` bytes of extension-specific data.

Records repeat back-to-back. Extensions occupy the plaintext header zone between the fixed 32-byte `NgspFileHeader` and the Table of Contents. The block spans bytes `[32, tocByteOffset)`, where `tocByteOffset` is read directly from the header — no need to decompress anything to locate or parse extensions.

### Why length-delimited?

- **Unknown types can be skipped**: a reader that doesn’t recognize `type` can skip `byteLength` bytes and continue to the next record.
- **Multiple vendors**: different vendors can use their own type IDs and payloads in the same file without conflicting.

When the library encounters an **unknown extension type** (a type it does not implement), it skips that record and continues: it logs a warning including the type ID and payload size (e.g. `[SPZ WARNING] Unknown extension type 0x12340001 (24 bytes) was skipped — loaded data may be incorrect`), advances the stream past the payload by `byteLength` bytes, and parses the next record. The load succeeds; only extensions the library knows are added to the result. This allows files to carry extensions from multiple vendors while each reader uses only the ones it supports.

### Extension type ID allocation (avoiding collisions)

The 32-bit extension type is split into two 16-bit fields so multiple vendors can allocate IDs without coordination:

| Bits    | Field         | Range (hex) | Meaning |
|--------|----------------|------------|---------|
| 31–16  | **Vendor ID**  | `0x0001`–`0xFFFF` | Unique per vendor; pick a value and use it for all your extensions. |
| 15–0   | **Extension ID** | `0x0001`–`0xFFFF` | Unique within that vendor; you can use any numbering scheme. |

- **Layout:** `type_u32 == (VENDOR_ID << 16) | EXTENSION_ID`.  
- **Reserved:** `0x00000000` is not used as an extension type (no vendor 0).  
- **Vendor ID:** Choose a 16-bit value that is unique to your organization or product (e.g. Adobe uses `0xADBE`). To avoid collisions, avoid the allocated vendor IDs below and document or register your vendor ID if you publish extensions.  
- **Extension ID:** Within your vendor space, use the low 16 bits for each extension (e.g. `0x0001`, `0x0002`, …). No global registry; uniqueness per vendor is enough.

Allocated vendor IDs:

| Vendor ID | Vendor |
|-----------|--------|
| `0xADBE`  | Adobe |
| `0x4E53`  | Niantic (`'NS'`) |

Example: Adobe vendor ID `0xADBE`, extension index 2 → `0xADBE0002u` (`SPZ_ADOBE_safe_orbit_camera`).

## Builds without extension support

If an SPZ file that contains extensions is loaded by a library build that was **not** built with extension support (`SPZ_BUILD_EXTENSIONS` is OFF, the default):

- **The load still succeeds.** Core Gaussian splat data (positions, colors, SH, etc.) is read and returned as usual.
- **Extension data is ignored.** The header’s extension flag is read, but the extension block is not parsed. A warning is logged. The exact message depends on the file format:
  - NGSP v4: `[SPZ WARNING] loadSpzPacked: file has extensions but extension support is disabled — skipped extensions may affect how data was packed or will be unpacked; build with SPZ_BUILD_EXTENSIONS to ensure correct results`
  - Legacy gzip: `[SPZ WARNING] deserializePackedGaussians: stream has extensions but extension support is disabled — skipped extensions may affect how data was packed or will be unpacked; build with SPZ_BUILD_EXTENSIONS to ensure correct results`
- **Returned clouds have no extensions.** `PackedGaussians` and `GaussianCloud` in a no-extension build do not have an `extensions` member; the loaded result simply omits any extension data.
- **Data may be incorrect.** Some extensions (such as `SPZ_ADOBE_coordinate_system`) alter how data is packed or unpacked. If a file was written with such an extension, a build without extension support will silently misinterpret the data — for example, applying the wrong coordinate system conversion. The warning above is the only signal this has occurred.

To preserve or use extension data, and to ensure correct data interpretation, build with `-DSPZ_BUILD_EXTENSIONS=ON`.

## Using extensions

### C++

1. **Build with extensions enabled**  
   CMake: `-DSPZ_BUILD_EXTENSIONS=ON`.

2. **Load/Save**  
   Extensions are part of `PackedGaussians` and `GaussianCloud`. When you call `loadSpz` / `loadSpzPacked` or `saveSpz`, the extension list is read/written automatically. For version 4 and above, `saveSpz` writes extension records into the plaintext header zone, and any bulk data they carry into extension frames (see [Storing bulk data in extension frames](#storing-bulk-data-in-extension-frames)).

3. **Access a known extension**  
   Use `findExtensionByType<T>()`. Include the header for the concrete extension type you use:

   ```cpp
   #include "splat-extensions.h"
   #include "safe-orbit-camera-adobe.h"

   auto ext = spz::findExtensionByType<spz::SpzExtensionSafeOrbitCameraAdobe>(cloud.extensions);
   if (ext) {
     float minElev = ext->safeOrbitElevationMin;
     float maxElev = ext->safeOrbitElevationMax;
     float minRadius = ext->safeOrbitRadiusMin;
   }
   ```

4. **Add an extension before saving**  
   Push a shared pointer onto the extensions vector. Include the extension’s header:

   ```cpp
   #include "splat-extensions.h"
   #include "safe-orbit-camera-adobe.h"

   auto ext = std::make_shared<spz::SpzExtensionSafeOrbitCameraAdobe>();
   ext->safeOrbitElevationMin = -0.5f;
   ext->safeOrbitElevationMax = 0.5f;
   ext->safeOrbitRadiusMin = 1.0f;
   packed.extensions.push_back(ext);
   ```

### Python

With extension support built in, `GaussianCloud.extensions` is a list of extension objects. Check `extension_type` and cast or use type-specific classes (e.g. `SpzExtensionSafeOrbitCameraAdobe`) as exposed by the bindings.

### JavaScript / TypeScript (WASM)

The WASM build exposes extension types and the cloud’s `extensions` array. Use the generated TypeScript types and the same pattern: iterate or filter by `extensionType`, then use the concrete extension interface.

### PLY extension element names

When loading PLY files, the loader treats non-vertex elements as either “known” (handled by an extension) or unknown. Known elements are consumed by `readExtensionsFromPly`; unknown ones are reported and skipped. The set of known names is derived from the **PLY extension registry** in `extensions/cc/splat-extensions.cc`: each extension that supports PLY declares a static member (e.g. `SpzExtensionSafeOrbitCameraAdobe::kRequiredPlyElementNames`) and is registered with an exemplar in `getPlyExtensionRegistry()`. The union of all registered extension element names is used to answer **`isKnownPlyExtensionElement(const std::string& elementName)`**. To add PLY support for a new extension, implement the three abstract PLY methods on your extension struct and register it in the registry (see “Adding a new extension” below).

## Adding a new extension

To add a new extension type in the C++ codebase:

1. **Define the type ID**  
   In `extensions/cc/splat-extensions.h`, add a value to `enum class SpzExtensionType` using your vendor prefix, e.g.:

   ```cpp
   enum class SpzExtensionType : uint32_t {
     SPZ_ADOBE_safe_orbit_camera = 0xADBE0002u,
     SPZ_MYVENDOR_my_extension    = 0xXXXX0001u,  // your vendor ID and ID
   };
   ```

2. **Define the extension struct**  
   Declare a struct that inherits `SpzExtensionBase`, with your payload fields and the required overrides. You can add it in `extensions/cc/splat-extensions.h` or in a separate header (e.g. `my-extension.h`) that `#include "splat-extensions.h"`; the built-in Adobe safe orbit extension lives in `safe-orbit-camera-adobe.h` / `safe-orbit-camera-adobe.cc` as a reference. The struct must have:

   - Constructor.
   - `uint32_t payloadBytes() const override` — return the payload size in bytes.
   - `void write(std::ostream& os) const override` — emit type (4 bytes), byteLength (4 bytes), then payload; use `payloadBytes()` for the length (see step 3).
   - `SpzExtensionBase* copyAsRawData() const override` — allocate a copy (e.g. `return new MyExtension(*this);`).
   - Optional: `bool isValid() const override` — return false, logging the reason, if `write()` would emit a payload your `read()` rejects; `saveSpz` then fails. Defaults to true.
   - `static std::optional<SpzExtensionBasePtr> read(std::istream& is)` — read payload from `is` (caller provides a stream of exactly your payload bytes).
   - `static SpzExtensionType type()` — return your enum value.
   - The three PLY methods (required because they are pure virtual on the base): `tryReadFromPly(std::istream& in, const std::unordered_set<std::string>& elementNames) const override`, `writePlyHeader(std::ostream& out) const override`, `writePlyData(std::ostream& out) const override`. If your extension does not support PLY, implement them to return `std::nullopt` / no-op as appropriate; if it does, see step 6.

3. **Implement write() and payloadBytes()**  
   Implement `payloadBytes()` to return your payload size. Implement `write()` to emit type, byteLength (use `payloadBytes()`), then payload. Example:

   ```cpp
   uint32_t MyExtension::payloadBytes() const {
     return sizeof(field1) + sizeof(field2);  // your payload size
   }

   void MyExtension::write(std::ostream& os) const {
     const uint32_t t = static_cast<uint32_t>(extensionType);
     const uint32_t len = payloadBytes();
     os.write(reinterpret_cast<const char*>(&t), sizeof(t));
     os.write(reinterpret_cast<const char*>(&len), sizeof(len));
     os.write(reinterpret_cast<const char*>(&field1), sizeof(field1));
     // ... rest of payload
   }
   ```

4. **Implement read()**  
   Your `read(std::istream& is)` receives a stream positioned at the **start of your payload** (the caller has already read type and byteLength and verified the length). Read exactly your payload and return an `std::optional<SpzExtensionBasePtr>`. On parse failure, return `std::nullopt` (if the stream is a temporary buffer, e.g. from an extension payload, no rollback is needed).

5. **Register in the parser**  
   In `extensions/cc/splat-extensions.cc`, ensure your extension’s header is included (e.g. `#include "my-extension.h"`). In `tryParseExtension`, add a `case` for your `SpzExtensionType`: read `byteLength` bytes into a buffer, open an `std::istringstream` on it, and call `MyExtension::read(iss)`. Push the result into `out` if valid. Return `true` to continue. Unknown types are already handled: the common code skips `byteLength` bytes and logs a warning.

   If your extension affects the packed coordinate system, also add a case in `getPackedCoordinateSystem` (in the same file) that calls your extension’s resolve logic. This ensures `packGaussians` and `unpackGaussians` apply the correct coordinate conversion.

6. **Optional: PLY round-trip**  
   If you want your extension to load/save from PLY as well:

   - **Required PLY element names** — In your extension struct, add a static member, e.g. `static const std::unordered_set<std::string> kRequiredPlyElementNames;`, and define it in the .cc with the PLY extra element names your extension uses.
   - **Implement the three PLY methods** — `tryReadFromPly(in, elementNames)`: if `elementNames` contains all of `kRequiredPlyElementNames`, read your bytes from `in` and return a new instance (or `std::nullopt` on failure). `writePlyHeader(out)`: write the PLY `element` / `property` lines for your data. `writePlyData(out)`: write the binary data for your extension.
   - **Register in the PLY registry** — In `extensions/cc/splat-extensions.cc`, inside `getPlyExtensionRegistry()`, add an entry: `{&MyExtension::kRequiredPlyElementNames, std::make_shared<MyExtension>()}`. Order in the registry is the order used when reading/writing PLY. You do **not** edit `readExtensionsFromPly`, `writeExtensionsToPlyHeader`, or `writeExtensionsToPlyData`; they loop over the registry and call your virtual methods.

7. **Bindings**  
   Expose the new type and struct in Python (`extensions/python/splat-extensions.cc`) and Emscripten (`extensions/emscripten/splat-extensions.cc`, plus `.d.ts.in` if needed) so callers can construct and read your extension from the cloud’s `extensions` list. Each binding file must `#include` your extension’s header (e.g. `#include "safe-orbit-camera-adobe.h"`) to get the full type definition.

### Storing bulk data in extension frames

Records live in the plaintext zone before the TOC, which is capped at 4 GiB and must be read before any stream. Extensions that carry per-point or other bulk data should store it in extension frames instead: zstd skippable frames, each wrapping one zstd frame, appended to the last core stream (see [Extension frames](../README.md#extension-frames)). The record keeps only a small descriptor and the list of its extension frames.

Optional capabilities are separate interfaces, declared in `splat-extensions.h`, that an extension inherits alongside `SpzExtensionBase`. The library detects them with `dynamic_cast`, so `SpzExtensionBase`, and every extension built against it, is unchanged.

| Interface | What the extension provides | What the library does |
| --- | --- | --- |
| `SpzFramedExtension` | `planFrameWrites(numPoints)`: an `SpzFrameWritePlan` holding the bulk data and a `writeRecord(os, frames)` that writes the record once its extension frames are placed (`std::nullopt` fails the save) | Splits the data into extension frames of at most 16 MiB uncompressed, compresses them in parallel with the core streams, and passes one `SpzFrameLocation` per extension frame to `writeRecord`. `writeAllExtensions` skips framed records, since they can't be written without extension frames. |
| `SpzFrameReadPlan` (a struct returned by the record's parser) | `type`, the extension `frames`, an optional uniqueness `key`, and two functions: `dataBytes(numPoints)` and `resolve(numPoints, data)` | Drops records sharing a key, validates the extension frames against the file and the decoded size before allocating, decompresses them in parallel with the core streams, and calls `resolve` with the concatenated data. A record that fails any step is dropped; the core data still loads. |
| `SpzKeyedExtension` | `uniquenessKey()` | `saveSpz` fails if two records of the same type share a key; loading drops every record that does. |
| `SpzCoordinateDependentExtension` | `withConvertedCoordinates(c)`: a converted copy, or `nullptr` if unaffected | Called whenever the cloud is converted between coordinate systems. Records are shared between clouds, so never modify `*this`. |

Extension frames exist only in version 4 files: `saveSpz` refuses older versions when a record has frame data.

**Why extension frames are listed by their record, not the TOC.** Released readers require `numStreams` to equal the number of core streams, and the TOC sizes to add up to the end of the file, so an extra TOC entry would make them reject the file. A record's frame table is invisible to them, because unknown records are skipped by length, and the extension frames still count toward the file length through the last core stream's `compressedSize`. zstd would skip them in any stream; the last one is used because the core streams then stay contiguous at the front of the file, with all extension data at its end. If a future v5 bumps the format version anyway, moving extension frames into real TOC entries would be the cleaner end state.

## Built-in extensions

- **SPZ_NIANTIC_custom_attribute** (`0x4E530002`) — A named per-point attribute (normals, material parameters, embeddings, ...); a cloud may carry any number of them. Implemented in `extensions/cc/custom-attribute-niantic.h` and `custom-attribute-niantic.cc`. The values are stored in [extension frames](#storing-bulk-data-in-extension-frames), so attribute-bearing files load in every SPZ v4 reader; readers without this extension get the core cloud and skip the attribute.

  `dim` is the number of floats per point (1–65535, so embeddings of any width fit). `semantic` says whether coordinate conversions apply:

  | `semantic` | Value | `dim` | Coordinate conversion | Typical use |
  | --- | --- | --- | --- | --- |
  | `CUSTOM` | 0 | Any | Never converted (like glTF's `_`-prefixed attributes) | Material parameters, embeddings, IDs |
  | `SPATIAL` | 1 | Multiple of 3 | Each xyz triple rotated and flipped like positions | Normals, directions, velocities |

  The `name` is a free-form label used to look the attribute up (`"roughness"`, a PLY property name, …); it has no effect on behavior. Names are unique within a cloud: `saveSpz` fails on a duplicate, and loading drops every attribute that shares a name. Readers drop attributes whose `semantic` they don't know, since they can't know how those convert.

  **Payload:**

  ```
  u16 nameLength, u8 name[nameLength]   // printable ASCII (0x20-0x7E), 1-65535 bytes
  u16 dim                               // floats per point, >= 1
  u8  semantic                          // 0 CUSTOM, 1 SPATIAL (dim % 3 == 0)
  u8  bits                              // 32 = float32; 1-16 = quantized
  f32 min[dim], f32 max[dim]            // only when quantized
  u32 frameCount
  frameCount x { u64 frameOffset; u64 compressedSize; u64 uncompressedSize; }   // the frame table: one
                                                                                 // entry per extension frame
  ```

  Joining the extension frames' decompressed payloads in order gives the values component-major: every point's first component, then every point's second, and so on. float32 components are 4 bytes, little-endian. Quantized components store level `round((v - min) / (max - min) * (2^bits - 1))`, rounding halves away from zero, or 0 when `min == max`; decoded in double precision as `min + level * ((max - min) / (2^bits - 1))`. A level takes `ceil(bits / 8)` bytes, stored as byte planes: a component's data is every point's least significant level byte, then (for `bits` 9–16) every point's most significant byte. Splitting the bytes this way compresses better than storing them together; with `bits` ≤ 8 there is a single plane, one byte per point.

  Readers MUST drop the attribute (the core cloud still loads) when:
  - `nameLength` is 0, or the name has a byte outside printable ASCII (0x20-0x7E);
  - `semantic` is unknown, or `SPATIAL` with `dim` not a multiple of 3, or `dim` is 0;
  - `bits` is not 32 or 1–16, a quantized range isn't finite with `min <= max`, or a decoded level exceeds `2^bits - 1`;
  - the extension frames' decompressed sizes don't add up to `numPoints * dim * (bits == 32 ? 4 : ceil(bits / 8))`;
  - another custom attribute in the file with a well-formed descriptor (valid name, `dim`, `semantic` and `bits`) has the same name, compared byte for byte without Unicode normalization. This applies even when that attribute's extension frames or values are invalid; an attribute whose descriptor is malformed is dropped on its own and doesn't count.

  Readers MUST ignore bytes after the frame table: later versions may append fields there.

  An attribute of any size is supported; large ones simply have more extension frames. Readers that can't hold the decoded attribute in memory (e.g. over 4 GiB on wasm32) drop it and still load the core cloud.

  `SPATIAL` values are stored in the same coordinate system as the file's positions (RUB, or the system named by `SPZ_ADOBE_coordinate_system`) and are converted with them on load. The conversion treats each triple as an ordinary (polar) vector, which suits normals, directions and velocities; it would give pseudovectors such as angular velocity the wrong sign under mirroring conversions.

  Readers that predate this extension, and builds without extension support, load the core cloud and log a warning that an unknown extension was skipped and "data may be incorrect". For custom attributes that warning is harmless: they never change how the core data is packed. PLY can't carry custom attributes yet; saving to PLY drops them with a warning.

  ```python
  normal = spz.SpzExtensionCustomAttributeNiantic()
  normal.name = "normal"
  normal.dim = 3
  normal.semantic = spz.SpzAttributeSemantic.SPATIAL  # converted with coordinates
  normal.bits = 32
  normal.values = normals                             # (num_points, 3) floats

  embedding = spz.SpzExtensionCustomAttributeNiantic()
  embedding.name = "clip_embedding"                   # semantic defaults to CUSTOM: never converted
  embedding.dim = 512
  embedding.bits = 8
  embedding.values = clip_features                    # num_points * 512 floats

  cloud.extensions = [normal, embedding]

  options = spz.UnpackOptions()
  options.custom_attributes = ["normal"]              # attributes load only when asked for
  loaded = spz.load_spz("scene.spz", options)
  normals = spz.find_custom_attribute(loaded, "normal").values.reshape(-1, 3)
  ```

  In C++, `spz::findCustomAttribute(cloud.extensions, "normal")` does the same; in JavaScript, attributes expose `getValues()` and `setValues()`.

  Custom attributes are opt-in on load: `UnpackOptions::customAttributes` (`custom_attributes` in Python, `customAttributes` in JavaScript) names the ones to decode, and its default, an empty list, decodes none, just like a build without extension support. Attributes cost memory in proportion to the point count, and most loaders (viewers) only render the core cloud. Unlisted attributes are skipped before their extension frames are decompressed, so they cost nothing. `std::nullopt` / `None` / `null` decodes them all; **tools that load and re-save a file must set it, or the attributes are lost**.

  ```js
  const viewer = spz.loadSpzFromBuffer(bytes, { to: spz.CoordinateSystem.RUB });  // no attributes
  const all = spz.loadSpzFromBuffer(bytes, { to: spz.CoordinateSystem.RUB, customAttributes: null });
  ```


- <a id="chunked-files"></a>**SPZ_NIANTIC_chunk_index** (`0x4E530003`) — The index of a chunked file: a version 4 file whose points are grouped into chunks that can each be read on their own, with HTTP range requests, from one `.spz`. Implemented in `extensions/cc/chunk-index-niantic.h` and `chunk-index-niantic.cc`; `chunk-layout.h` orders a cloud's points into chunks.

  **A chunked file.** A plain version 4 file stores each attribute as its own stream (positions, alphas, colors, scales, rotations, and spherical harmonics unless `shDegree` is 0), compressed as one zstd frame that covers all points. A chunked file groups the points into chunks, each a run of consecutive points, and compresses every stream as one zstd frame per chunk instead, back to back in chunk order:

  ```
  positions:  [chunk 0][chunk 1][chunk 2] ...
  alphas:     [chunk 0][chunk 1][chunk 2] ...
  ...
  ```

  The frame of chunk `c` in a stream holds that attribute for the points of chunk `c` and nothing else, so a reader gets a chunk by fetching and decoding one frame from each stream.

  Apart from the header's extension flag and `tocByteOffset`, which the index record moves, and each stream's `compressedSize`, nothing differs from a plain file of the same points in the same order: `numPoints`, `numStreams`, each `uncompressedSize` and the decoded streams are identical.

  **Readers that don't know the index** load the file whole, provided they decode every zstd frame of a stream, as the [core format](../README.md) requires. This library does, with or without extension support; a build without it logs the "extension support is disabled" warning above, which is harmless here. A reader built on a zstd call that stops after the first frame reads only the first chunk or fails. Such calls exist: Node 22's `zlib.zstdDecompressSync` and the `compression.zstd.ZstdDecompressor.decompress` method of Python 3.14 and later both return the first frame only, without an error.

  **Readers that know the index** read the file's first `tocByteOffset + 16 * numStreams` bytes (both fields are in the 32-byte header), which hold the header, the index and the TOC, then fetch only the frames of the chunks they want: one byte range per stream for a chunk, and one per stream for any run of chunks that are consecutive in the index.

  The record describes the file's layout, not the cloud, so it is not in a cloud's `extensions`: `saveSpzChunked` writes it, `loadSpzChunkIndex` reads it, and saving a loaded cloud with `saveSpz` writes a plain file without it.

  **Payload** (little-endian). The record is the first record of the extension zone, and a file has at most one; a record of this type anywhere else is ignored.

  ```
  u8  version = 1
  u8  numStreams                   // the header's
  u16 entryBytes                   // >= 36 + 4 * numStreams
  u32 chunkCount
  u32 rootCount = chunkCount       // reserved
  u32 requiredFeatures = 0         // a set bit names a feature a reader must know to use the index
  u64 extraOffset = 0              // reserved
  chunkCount x {                   // entryBytes each
    u32 count                      // points in the chunk, at least 1
    i24 min[3], i24 max[3]         // box of its centers, bounds included: x, y, z, two's complement,
                                   // in the positions stream's fixed-point units
    u8  flags                      // bit 0: NOT_CORE, bit 1: STRAGGLERS
    u8  maxScale                   // the largest byte among the chunk's rows of the scales stream
    f32 error = 0                  // reserved
    u32 firstChild = 0             // reserved
    u32 childCount = 0             // reserved
    u32 size[numStreams]           // compressed bytes of its zstd frame in each core stream, in TOC order
  }
  ```

  **Chunks and offsets.** An entry without `NOT_CORE` is a core chunk. The core chunks, in entry order, are the file's points in order: the first holds points 0 to `count - 1`, the next the points after those. Frame offsets are not stored. In each stream a core chunk's frame starts where the previous core chunk's ends, and the first starts at the stream's start, which is the end of the TOC plus the `compressedSize` of the streams before it. Offsets pass 4 GiB in large files, so readers MUST add them up in 64 bits. A chunk's frame decodes to `count` times the stream's bytes per point: 9 for positions, 1 for alphas, 3 for colors, 3 for scales, 4 for rotations, and 9, 24, 45 or 72 for spherical harmonics of degree 1 to 4.

  **Boxes.** Every center of a chunk lies inside its box. Writers SHOULD write the tight box, as this library does, and readers may rely only on containment. Dividing by 2^`fractionalBits` gives coordinates in the coordinate system the file stores; a reader that converts positions to another system converts the boxes the same way, and where an axis is flipped that axis's `min` and `max` change places. A box bounds centers, not splats, and `maxScale` bounds how far the chunk's splats reach past it: growing the box on every side by `3 * exp(maxScale / 16 - 10)`, the 3σ reach of the chunk's largest splat, gives a box that holds every splat of the chunk whole. That pad is in the file's coordinates, the ones the division above gives; to grow the stored integers, multiply it by 2^`fractionalBits`. A reader that culls chunks by box and must not drop a visible splat uses the grown box. One large splat makes the pad large, so a reader MAY cull by the plain box and accept that a splat centered just outside the view arrives late.

  **Flags.**
  - `NOT_CORE` (bit 0): the entry is not a chunk of the core streams. Version 1 writers never set it. Readers MUST leave such an entry out of the offsets and out of the point count, and MUST NOT draw it; its other fields have no meaning in version 1. The bit is kept for coarser levels in a later revision, and this rule is what lets a version 1 reader load such a file correctly, drawing every point once.
  - `STRAGGLERS` (bit 1): the chunk gathers points that lie apart from the rest of the scene, which a writer moved out of the other chunks so that their boxes stay tight. The flag is advice and never changes which points are the file's: its box bounds its centers like any other, and a reader that shows the whole file draws its points. A reader MAY frame the scene from the boxes of the unflagged chunks (from all boxes if every chunk is flagged) and read flagged chunks last. The flag promises nothing about how much of the scene the other boxes cover.
  - Writers MUST write the other bits as 0, and readers MUST ignore them.

  **Reserved fields.** `rootCount`, `extraOffset`, `error`, `firstChild` and `childCount` are kept for levels of detail in a later revision. Writers MUST write the values shown above, and readers MUST ignore them. Version 1 has no levels of detail: every chunk holds points of the file at full detail, each point in one chunk.

  **Later revisions.** A revision that readers of version 1 can still use adds fields to the entries (a larger `entryBytes`), bytes after the last entry, or flag bits; readers MUST skip the bytes of an entry past the fields they know and the bytes after the last entry. Such a revision keeps `version` at 1. A revision that changes what the fields above mean sets a bit of `requiredFeatures`. Version 1 defines no bit. `version` changes only if the 24-byte head itself is laid out differently.

  **When not to use the index.** A reader MUST NOT use the index, and MAY load the file whole as a reader that doesn't know the index does, when:
  - `version` is not 1, or `requiredFeatures` has a bit the reader doesn't know;
  - `numStreams` differs from the header's, `entryBytes` is below `36 + 4 * numStreams`, or the record is too short for `chunkCount` entries;
  - a core chunk has a `count` of 0, or a `min` above its `max` on any axis;
  - the counts of the core chunks don't add up to `numPoints`;
  - for any stream, the sizes of the core chunks don't add up to the stream's `compressedSize` (for the last stream: exceed it, since extension frames may follow).

  That also covers a file whose streams a tool rewrote while keeping the record.

  **Reading a chunk.** Before allocating for a fetched frame, a reader MUST check that the chunk's `size` bytes in that stream are exactly one zstd frame whose header records a decompressed size of `count` times the stream's bytes per point, and MUST decode into a buffer of that size. The checks above compare sizes, not content: like the core streams, version 1 carries no checksum of its own. A writer MAY set zstd's content checksum on its frames, which zstd decoders verify. Every read is a single byte range. A reader SHOULD fetch a run of consecutive chunks as one range per stream, MAY bridge a short gap between two runs when that costs less than another request, and MAY fetch some streams later than others (spherical harmonics are often more than half of a chunk's bytes). The index describes one version of the file. If the file is replaced between the read of the index and the read of a chunk, the frame check above is what stops the chunk from decoding as garbage, since the old offsets rarely land on a frame of the expected size. A reader MAY also make its chunk requests conditional on the validator of its first response (`If-Match` with the `ETag`); across origins that header costs a preflight request the server must allow, and it fails on weak validators, so it suits servers the reader's author controls.

  **Writers** MUST:
  - write every core stream as one zstd frame per core chunk, in entry order, and record the decompressed size in each frame's header;
  - keep each frame below 4 GiB, the range of `size`;
  - write `maxScale`, the reserved fields and the unused flag bits as given above;
  - store the points of a chunk in ascending order of their Z-order key, points with equal keys in any order. The key interleaves the top 21 bits of the three stored coordinates, x lowest: with `c[a]` the 24-bit signed coordinate of axis `a` (0 for x, 1 for y, 2 for z) as the positions stream stores it, and `t[a] = (c[a] + 2^23) >> 3`, bit `3 * b + a` of the key is bit `b` of `t[a]`, for `b` from 0 to 20. Readers MAY rely on this order, which keeps neighbours in space neighbours in memory once a chunk is loaded.

  Writers SHOULD make each chunk a compact region of space, and SHOULD order the chunks so that chunks a view needs together are consecutive in the index, since those merge into one range per stream. Chunks of 32,768 to 65,536 points are a good size. At 65,536 the index is small (60 bytes per chunk at six streams, about 92 KB per 100 million points) and the file grows by under 1% against single-frame streams of the same point order. A reader fetches the whole index before any chunk and version 1 has no paged index, so much smaller chunks cost every reader: at 4,096 points the index is about 1.5 MB per 100 million points.

  **Limits and scope.** `chunkCount` is bounded only by the record's u32 `byteLength`. Per-point extension data (custom attributes) is not addressable by chunk in version 1: its extension frames are cut independently of the chunks. A chunked file is still one cloud in one coordinate frame at one level of detail; scenes that need several levels of detail or more extent than SPZ's fixed-point positions hold are the job of a tileset such as 3D Tiles.

  **Sample.** `samples/chunked.spz` is a chunked file for testing readers: 2,000 points of degree 0 in four chunks of 600, 600, 600 and 200 points, the last flagged `STRAGGLERS`. `tests/python/test_chunked_sample.py` rebuilds its points and checks them against a whole-file load.

  ```cpp
  spz::PackedGaussians packed = spz::loadSpzPacked(data, size, options);   // options.customAttributes = std::nullopt
  std::vector<int32_t> counts = spz::orderSpatially(&packed, 65536);         // k-d split of the centers
  spz::saveSpzChunked(packed, counts, "chunked.spz");                        // packed bytes are kept as they are

  // Or with the caller's own chunks: chunk c holds the next counts[c] entries of order.
  spz::orderInChunks(&packed, std::move(order), counts);                     // puts each chunk in Z-order
  spz::saveSpzChunked(packed, counts, "chunked.spz", flags);                 // flags: 0 or kFlagStragglers each

  auto index = spz::loadSpzChunkIndex(prefix, prefixSize);                   // header + zone + TOC is enough
  ```

  `spz.chunk_spz(data, chunk_points=65536)` does the rewrite in Python (`spz.chunk_spz_as(data, order, chunk_counts, chunk_flags)` with the caller's chunks, `spz.load_chunk_index(data)` to read the index), and the `spz_chunk <input.spz> <output.spz> [points per chunk]` tool from the command line. The source can be a version 3 file; the result is always version 4. `saveSpzChunked` refuses chunks that aren't in Z-order, and `orderSpatially` and `orderInChunks` refuse clouds that carry per-point extension data (custom attributes), which reordering would detach from their points. A record of a type the build doesn't know is dropped with a warning, as in any load and save.

- **SPZ_ADOBE_safe_orbit_camera** (`0xADBE0002`) — Camera orbit limits (elevation min/max, radius min) for restricting the view. Implemented in `extensions/cc/safe-orbit-camera-adobe.h` and `safe-orbit-camera-adobe.cc`. See the main [README](../README.md) for attributes and defaults.

- **SPZ_ADOBE_coordinate_system** (`0xADBE0003`) — Records the coordinate system in which the Gaussian data is physically stored in the file. Implemented in `extensions/cc/coordinate-system-adobe.h` and `coordinate-system-adobe.cc`.

  **Payload:** one `uint32_t` — the `CoordinateSystem` enum value (4 bytes). Valid range: 1–16 (see `CoordinateSystem` enum). Value 0 (`UNSPECIFIED`) is treated as absent and will produce a warning; it is not a valid way to express "use the default".

  **This extension is a descriptor, not an instruction.** It labels what coordinate system the packed data is already in. Readers must not apply an additional conversion based on it — `unpackGaussians` uses it internally and performs the full conversion to `UnpackOptions::to` automatically. Manually applying a conversion on top will double-transform the data.

  **For writers:** attach this extension before saving to store data in a coordinate system other than the default RUB. `packGaussians` will then convert `PackOptions::from → extension.coordinateSystem` instead of `PackOptions::from → RUB`. The library never creates this extension automatically.

  **For readers:** if you use `unpackGaussians` / `loadSpz`, no action is needed — the conversion is handled for you. Only inspect this extension directly if you are processing raw packed data outside of those functions.

  **Compatibility note:** a non-extension build ignores this extension and always assumes RUB, logging a warning at both load and unpack time. If the file was stored in a different coordinate system, the resulting data will be incorrect. See "Builds without extension support" above.

  ```python
  ext = spz.SpzExtensionCoordinateSystemAdobe()
  ext.coordinate_system = spz.RDF
  cloud.extensions = [ext]
  # pack with from_coord=RUB → stored as RDF; load with to_coord=RUB → converted back automatically
  ```

- **SPZ_NIANTIC_georeference** (`0x4E530001`) — Records a similarity transform that places the asset in a geocentric CRS. Implemented in `extensions/cc/georeference-niantic.h` and `georeference-niantic.cc`.

  **Payload** (little-endian, byte-packed, 76 bytes fixed + variable `crs`):

  | Offset | Size | Field | Description |
  |--------|------|-------|-------------|
  | 0 | 1 | `ext_version` | `uint8_t`, must be 1 |
  | 1 | 1 | `flags` | `uint8_t`, bit 0 `has_epoch`, bits 1-2 `crs_encoding`, bits 3-7 reserved |
  | 2 | 2 | `crs_length` | `uint16_t`, bytes of the `crs` string |
  | 4 | 24 | `origin[3]` | `double`, meters |
  | 28 | 32 | `rotation[4]` | `double`, unit quaternion x, y, z, w |
  | 60 | 8 | `scale` | `double`, uniform scale |
  | 68 | 8 | `epoch` | `double`, coordinate epoch as a decimal year; writers write NaN when `has_epoch` = 0 |
  | 76 | `crs_length` | `crs` | Target CRS, **not** null-terminated; syntax given by `crs_encoding` |

  **Transform:** `p_crs = scale * (q * p_local * q⁻¹) + origin`, where `p_local` is a position in RUB, whatever frame the data is stored in. `q` is `rotation`, a unit Hamilton quaternion (x, y, z, w) applied as an active rotation from RUB axes to the target CRS axes (e.g. ECEF, not a local east-north-up frame). `scale` is uniform and positive; `origin` is in meters. The library never applies the transform to the Gaussian data.

  **Target CRS:** `crs` is the only CRS in the record. The target must be a geocentric CRS: a geodetic CRS with X, Y, Z axes in meters (ECEF on Earth). Heights derived from `p_crs` are ellipsoidal. `crs_encoding` gives the syntax of `crs`:

  - `0` = an `AUTHORITY:CODE` naming a CRS in the PROJ database, e.g. `EPSG:4978` (WGS 84 ECEF) or `EPSG:9988` (ITRF2020). Write it exactly as the database lists it (`EPSG:4978`, not `epsg:4978`), so readers can compare codes as strings.
  - `1` = an inline PROJJSON `GeodeticCRS` with a Cartesian coordinate system, for a target without a code — e.g. the Moon, using the datum of `IAU_2015:30100`.

  Writers use a code when the target has one. A reader that cannot resolve `crs` may still apply the transform, but must not assume any body or datum. The library performs no registry lookup, so conformance of the CRS type is the writer's responsibility.

  **Epoch:** `epoch` is the coordinate epoch of `p_crs` (OGC 18-010r11 §16): the decimal year at which the coordinates are valid in a dynamic target frame (e.g. ITRF2020 at 2026.7), not the frame's reference epoch. `crs` carries no coordinate epoch: no `@epoch` code suffix and no PROJJSON `CoordinateMetadata`. Writers set `epoch` for dynamic targets and should not set it for `EPSG:4978`: an epoch does not identify a realization of the WGS 84 datum ensemble, so use a realization-specific CRS (e.g. `EPSG:9988`) when the epoch matters. Readers ignore it for static targets.

  **Validation on load** (a rejected payload is skipped with a warning and the core data still loads). The payload is rejected unless:

  - `ext_version` is 1;
  - `crs_encoding` is `0` or `1`;
  - `crs_length` does not exceed the remaining payload bytes;
  - `crs` is non-empty and, for `crs_encoding` = 0, printable ASCII (no spaces, no `@`) with exactly one `:` and both parts non-empty, or, for `crs_encoding` = 1, well-formed UTF-8 (it is not parsed). Unknown authorities and codes are accepted as written;
  - every `origin` component is finite;
  - `rotation` satisfies `abs(sqrt(x² + y² + z² + w²) − 1) <= 1e-6`;
  - `scale` is finite and greater than zero;
  - `epoch` is finite when `has_epoch` is set.

  Reserved `flags` bits are ignored on read; writers write them as 0.

  **Validation on save:** a `rotation` within 1e-3 of unit norm is normalized. If the record then breaks any rule above, including a `crs` over 65,535 bytes, `saveSpz` logs the reason and returns false without saving.

  **For writers:** attach this extension before saving, with the transform defined from RUB positions. The library never creates this extension automatically.

  **For readers:** loaded positions are always local; the library never applies the transform. Load with `to_coord` = RUB and apply the transform yourself in double precision.

  **Compatibility note:** a non-extension build skips this extension with a warning. The Gaussian data is unaffected; only the georeference is lost.

  ```python
  import numpy as np

  ext = spz.SpzExtensionGeoreferenceNiantic()
  ext.crs = "EPSG:9988"                       # ITRF2020 ECEF; EPSG:4978 for WGS 84; PROJJSON + crs_encoding for other bodies
  ext.epoch = 2026.7                          # coordinate epoch, decimal year
  ext.origin = [4194304.5, -555555.25, 4713930.125]
  ext.rotation = [0.0, 0.0, 0.0, 1.0]         # x, y, z, w
  ext.scale = 1.0
  cloud.extensions = [ext]

  # Reading: load in RUB, then apply the transform to the local positions
  from scipy.spatial.transform import Rotation  # from_quat expects x, y, z, w
  opts = spz.UnpackOptions()
  opts.to_coord = spz.CoordinateSystem.RUB
  loaded = spz.load_spz("georeferenced.spz", opts)
  geo = next(e for e in loaded.extensions
             if e.extension_type == spz.SpzExtensionType.SPZ_NIANTIC_georeference)
  p_local = loaded.positions.reshape(-1, 3).astype(np.float64)
  p_ecef = geo.scale * Rotation.from_quat(geo.rotation).apply(p_local) + np.array(geo.origin)
  ```
