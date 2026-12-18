// Extension bindings for the spz Python module.
// This file contains all Python bindings related to SPZ extensions.

#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/ndarray.h>

#include <cstring>

#include "src/cc/load-spz.h"
#include "src/cc/splat-types.h"
#include "extensions/cc/splat-extensions.h"
#include "extensions/cc/safe-orbit-camera-adobe.h"
#include "extensions/cc/coordinate-system-adobe.h"
#include "extensions/cc/georeference-niantic.h"
#include "extensions/cc/custom-attribute-niantic.h"
#include "extensions/cc/chunk-layout.h"
#include "extensions/python/splat-extensions.h"

namespace nb = nanobind;

namespace {
// Any-shape, C-contiguous float32 array, so values can be set from e.g. a (num_points, dim) array.
using FloatArray = nb::ndarray<nb::numpy, float, nb::c_contig, nb::device::cpu>;
using FloatArray1D = nb::ndarray<nb::numpy, float, nb::ndim<1>, nb::c_contig, nb::device::cpu>;

// Returns a NumPy array that owns a copy of values.
FloatArray1D copyToNumpy(const std::vector<float>& values) {
    if (values.empty()) return FloatArray1D(nullptr, {0}, nb::handle());
    float* data = new float[values.size()];
    std::memcpy(data, values.data(), values.size() * sizeof(float));
    nb::capsule owner(data, [](void* p) noexcept { delete[] static_cast<float*>(p); });
    return FloatArray1D(data, {values.size()}, owner);
}

// Why chunk_spz or chunk_spz_as failed, naming the cause a caller can act on.
std::string chunkFailure(const spz::PackedGaussians& packed) {
    if (packed.numPoints == 0) return "Failed to load the SPZ bytes";
    if (packed.version < 3) {
        return "Chunked files need version 3 or 4 input and this is version " +
               std::to_string(packed.version) + ": save it as version 4 first";
    }
    return "Failed to rewrite the SPZ bytes as a chunked file (the log has the reason)";
}
}  // namespace

namespace spz {
namespace python {

// Register all extension-related Python bindings
void register_extensions(nb::module_& m) {
    // -------------------------------------------------------------------------
    // Extensions structs
    // -------------------------------------------------------------------------
    nb::enum_<spz::SpzExtensionType>(m, "SpzExtensionType", R"doc(
        Enumeration of vendor-specific SPZ extension types.
        More extensions may be added in the future, with their values defined as
        VENDOR_ID << 16 | EXTENSION_ID, where:
        - VENDOR_ID is a unique identifier for the vendor (e.g., Adobe = 0xADBE);
        - EXTENSION_ID is a unique identifier for the specific extension within that vendor's namespace.
    )doc")
        .value("SPZ_ADOBE_safe_orbit_camera", spz::SpzExtensionType::SPZ_ADOBE_safe_orbit_camera,
               "Adobe safe orbit camera extension")
        .value("SPZ_ADOBE_coordinate_system", spz::SpzExtensionType::SPZ_ADOBE_coordinate_system,
               "Adobe coordinate system extension — records the native coordinate system of the asset")
        .value("SPZ_NIANTIC_georeference", spz::SpzExtensionType::SPZ_NIANTIC_georeference,
               "Niantic georeference extension — similarity transform from the local frame to a body-fixed geocentric CRS")
        .value("SPZ_NIANTIC_custom_attribute", spz::SpzExtensionType::SPZ_NIANTIC_custom_attribute,
               "Niantic custom attribute extension — a named per-point attribute")
        .export_values();

    nb::class_<spz::SpzExtensionBase>(m, "SpzExtensionBase")
        .def_ro("extension_type", &spz::SpzExtensionBase::extensionType,
                "Type of the SPZ extension");

    nb::class_<spz::SpzExtensionSafeOrbitCameraAdobe, spz::SpzExtensionBase>(m, "SpzExtensionSafeOrbitCameraAdobe")
        .def(nb::init<>())
        .def_rw("safe_orbit_elevation_min", &spz::SpzExtensionSafeOrbitCameraAdobe::safeOrbitElevationMin,
                "Minimum elevation angle for safe orbit (radians)")
        .def_rw("safe_orbit_elevation_max", &spz::SpzExtensionSafeOrbitCameraAdobe::safeOrbitElevationMax,
                "Maximum elevation angle for safe orbit (radians)")
        .def_rw("safe_orbit_radius_min", &spz::SpzExtensionSafeOrbitCameraAdobe::safeOrbitRadiusMin,
                "Minimum radius for safe orbit")
        .def_static("type", &spz::SpzExtensionSafeOrbitCameraAdobe::type,
                    "Static method to get the extension type enum value");
    nb::class_<spz::SpzExtensionCoordinateSystemAdobe, spz::SpzExtensionBase>(m, "SpzExtensionCoordinateSystemAdobe")
        .def(nb::init<>())
        .def_rw("coordinate_system", &spz::SpzExtensionCoordinateSystemAdobe::coordinateSystem,
                "Native coordinate system of the asset's Gaussian data")
        .def_static("type", &spz::SpzExtensionCoordinateSystemAdobe::type,
                    "Static method to get the extension type enum value");
    nb::enum_<spz::SpzExtensionGeoreferenceNiantic::CrsEncoding>(
        m, "GeoreferenceCrsEncoding", "Serialization of SpzExtensionGeoreferenceNiantic.crs")
        .value("AUTHORITY_CODE", spz::SpzExtensionGeoreferenceNiantic::CrsEncoding::AuthorityCode)
        .value("PROJJSON", spz::SpzExtensionGeoreferenceNiantic::CrsEncoding::Projjson);
    nb::class_<spz::SpzExtensionGeoreferenceNiantic, spz::SpzExtensionBase>(m, "SpzExtensionGeoreferenceNiantic")
        .def(nb::init<>())
        .def_rw("crs", &spz::SpzExtensionGeoreferenceNiantic::crs,
                "Target geocentric CRS, e.g. \"EPSG:4978\" or inline PROJJSON; required")
        .def_rw("crs_encoding", &spz::SpzExtensionGeoreferenceNiantic::crsEncoding,
                "Serialization of crs: AUTHORITY_CODE (default) or PROJJSON (only when no code exists)")
        // Tuples, so element assignment raises instead of silently editing a copy.
        .def_prop_rw("origin",
                     [](const spz::SpzExtensionGeoreferenceNiantic& e) {
                       return std::make_tuple(e.origin[0], e.origin[1], e.origin[2]);
                     },
                     [](spz::SpzExtensionGeoreferenceNiantic& e, const std::array<double, 3>& v) { e.origin = v; },
                     "Translation from the RUB origin to the target CRS, in meters (x, y, z)")
        .def_prop_rw("rotation",
                     [](const spz::SpzExtensionGeoreferenceNiantic& e) {
                       return std::make_tuple(e.rotation[0], e.rotation[1], e.rotation[2], e.rotation[3]);
                     },
                     [](spz::SpzExtensionGeoreferenceNiantic& e, const std::array<double, 4>& v) { e.rotation = v; },
                     "Unit Hamilton quaternion (x, y, z, w) rotating RUB positions into the target CRS; "
                     "near-unit values are normalized on save")
        .def_rw("scale", &spz::SpzExtensionGeoreferenceNiantic::scale,
                "Dimensionless uniform scale from RUB positions into the target CRS; must be finite and > 0")
        .def_rw("epoch", &spz::SpzExtensionGeoreferenceNiantic::epoch,
                "Coordinate epoch of the transformed coordinates, as a decimal year; NaN when absent")
        .def_static("type", &spz::SpzExtensionGeoreferenceNiantic::type,
                    "Static method to get the extension type enum value");
    nb::enum_<spz::SpzAttributeSemantic>(m, "SpzAttributeSemantic",
        "How a custom attribute responds to coordinate conversions.")
        .value("CUSTOM", spz::SpzAttributeSemantic::Custom, "Never converted")
        .value("SPATIAL", spz::SpzAttributeSemantic::Spatial,
               "xyz triples in the cloud's coordinate space (normals, directions, ...), converted like positions");
    nb::class_<spz::SpzExtensionCustomAttributeNiantic, spz::SpzExtensionBase>(m, "SpzExtensionCustomAttributeNiantic",
        R"doc(A named per-point attribute, stored in SPZ v4 files in extension frames (zstd skippable frames).

        dim is the number of floats per point and semantic how they convert: SPATIAL needs dim to
        be a multiple of 3 and each xyz triple is converted with the cloud's coordinates; CUSTOM is
        never converted. name is a free-form label. Saving fails unless names are 1-65535 bytes of printable
        ASCII and unique in the cloud, bits is 32 (lossless float32) or 1-16 (quantized per component), values
        holds num_points * dim floats, point-major, and the file version is 4 or later.)doc")
        .def(nb::init<>())
        .def_rw("name", &spz::SpzExtensionCustomAttributeNiantic::name, "Free-form label of printable ASCII, unique per cloud")
        .def_rw("semantic", &spz::SpzExtensionCustomAttributeNiantic::semantic,
                "SPATIAL values are converted with the cloud's coordinates; CUSTOM never are")
        .def_rw("dim", &spz::SpzExtensionCustomAttributeNiantic::dim, "Floats per point (1-65535)")
        .def_rw("bits", &spz::SpzExtensionCustomAttributeNiantic::bits,
                "32 for float32, or 1-16 for quantized storage")
        .def_prop_rw("values",
                     [](const spz::SpzExtensionCustomAttributeNiantic& self) { return copyToNumpy(self.values); },
                     [](spz::SpzExtensionCustomAttributeNiantic& self, const FloatArray& arr) {
                         self.values.assign(arr.data(), arr.data() + arr.size());
                     },
                     nb::rv_policy::move, "num_points * dim float32 values, point-major; set from any C-contiguous array, e.g. (num_points, dim) (copied on access)")
        .def_static("type", &spz::SpzExtensionCustomAttributeNiantic::type,
                    "Static method to get the extension type enum value");
    m.def("find_custom_attribute",
          [](const spz::GaussianCloud& cloud, const std::string& name) {
              return spz::findCustomAttribute(cloud.extensions, name);
          },
          nb::arg("cloud"), nb::arg("name"),
          "Returns the cloud's custom attribute called name, or None. Coordinate conversions "
          "replace SPATIAL attributes with converted copies, so look it up again after converting.");
    m.def("is_known_ply_extension_element", &spz::isKnownPlyExtensionElement, nb::arg("element_name"),
          "Returns True if the PLY extra element name is handled by an extension.");
    m.def("chunk_spz",
          [](const nb::bytes& data, int32_t chunk_points) {
              spz::UnpackOptions options;
              options.customAttributes = std::nullopt;
              spz::PackedGaussians packed = spz::loadSpzPacked(
                  reinterpret_cast<const uint8_t*>(data.c_str()), data.size(), options);
              const std::vector<int32_t> counts = spz::orderSpatially(&packed, chunk_points);
              std::vector<uint8_t> output;
              if (counts.empty() || !spz::saveSpzChunked(packed, counts, &output)) {
                  throw std::runtime_error(chunkFailure(packed));
              }
              return nb::bytes(reinterpret_cast<const char*>(output.data()), output.size());
          },
          nb::arg("data"), nb::arg("chunk_points") = 65536,
          "Rewrites version 3 or 4 SPZ bytes as a chunked version 4 file: the same packed points, "
          "reordered into compact regions of space of chunk_points points, each core stream one "
          "zstd frame per chunk, with an SPZ_NIANTIC_chunk_index record. A version 4 reader that "
          "decodes every zstd frame of a stream, as this library does, loads the result whole. "
          "Version 1 and 2 bytes are refused: save them as version 4 first.");
    m.def("chunk_spz_as",
          [](const nb::bytes& data, std::vector<uint32_t> order,
             const std::vector<int32_t>& chunk_counts, const std::vector<uint8_t>& chunk_flags) {
              spz::UnpackOptions options;
              options.customAttributes = std::nullopt;
              spz::PackedGaussians packed = spz::loadSpzPacked(
                  reinterpret_cast<const uint8_t*>(data.c_str()), data.size(), options);
              std::vector<uint8_t> output;
              if (!spz::orderInChunks(&packed, std::move(order), chunk_counts) ||
                  !spz::saveSpzChunked(packed, chunk_counts, &output, chunk_flags)) {
                  throw std::runtime_error(chunkFailure(packed));
              }
              return nb::bytes(reinterpret_cast<const char*>(output.data()), output.size());
          },
          nb::arg("data"), nb::arg("order"), nb::arg("chunk_counts"),
          nb::arg("chunk_flags") = std::vector<uint8_t>(),
          "As chunk_spz, with the caller's chunks: chunk c holds the next chunk_counts[c] entries of "
          "order, which names each point once by its index in data. Inside a chunk the points are "
          "put in Z-order. chunk_flags, if given, sets each chunk's flags in the index: 0, or 2 for "
          "a chunk of stragglers.");
    m.def("load_chunk_index",
          [](const nb::bytes& data) -> nb::object {
              const std::optional<spz::SpzChunkIndex> index = spz::loadSpzChunkIndex(
                  reinterpret_cast<const uint8_t*>(data.c_str()), data.size());
              if (!index) return nb::none();
              nb::list chunks;
              for (const spz::SpzChunk& chunk : index->chunks) {
                  nb::dict entry;
                  entry["count"] = chunk.count;
                  entry["min"] = chunk.min;
                  entry["max"] = chunk.max;
                  entry["flags"] = chunk.flags;
                  entry["max_scale"] = chunk.maxScale;
                  entry["sizes"] = chunk.sizes;
                  chunks.append(entry);
              }
              nb::dict result;
              result["num_streams"] = index->numStreams;
              result["chunks"] = chunks;
              return result;
          },
          nb::arg("data"),
          "Returns the chunk index of version 4 SPZ bytes as a dict, or None when the file is not "
          "chunked or its index doesn't describe its streams. data may be only the start of the "
          "file, as long as it holds the header, the extension records and the table of contents. "
          "flags come back as stored: an entry with bit 0 (NOT_CORE) set is not a chunk of the "
          "core streams and must be left out of point counts and frame offsets.");
}

// Register extension-related properties for GaussianCloud
void register_gaussian_cloud_extensions(nb::class_<spz::GaussianCloud>& cloud) {
    cloud.def_rw("extensions", &spz::GaussianCloud::extensions,
                 "List of SPZ extensions associated with this GaussianCloud.");
}

}  // namespace python
}  // namespace spz

