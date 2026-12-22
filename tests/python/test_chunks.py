"""Tests for chunked SPZ 4 files and their SPZ_NIANTIC_chunk_index record."""

import struct

import numpy as np
import pytest

import spz

if not spz.has_extension_support():
    pytest.skip("built without extension support", allow_module_level=True)

HEADER = struct.Struct("<IIIBBBBI12x")
INDEX_HEAD = struct.Struct("<BBHIIIQ")
ZSTD_MAGIC = 0xFD2FB528
CHUNK_INDEX_TYPE = 0x4E530003
SAFE_ORBIT_CAMERA_TYPE = 0xADBE0002
FLAG_HAS_EXTENSIONS = 0x2
FIELDS = ("positions", "scales", "rotations", "alphas", "colors", "sh")
FRACTIONAL_BITS = 12


def _make_cloud(num_points, sh_degree=1, seed=0):
    rng = np.random.default_rng(seed)
    cloud = spz.GaussianCloud()
    cloud.sh_degree = sh_degree
    cloud.positions = rng.uniform(-4.0, 4.0, size=num_points * 3).astype(np.float32)
    cloud.scales = rng.uniform(-2.0, 2.0, size=num_points * 3).astype(np.float32)
    cloud.rotations = rng.uniform(-1.0, 1.0, size=num_points * 4).astype(np.float32)
    cloud.alphas = rng.uniform(-1.0, 1.0, size=num_points).astype(np.float32)
    cloud.colors = rng.uniform(0.0, 1.0, size=num_points * 3).astype(np.float32)
    sh_dim = {0: 0, 1: 3, 2: 8, 3: 15}[sh_degree]
    cloud.sh = rng.uniform(-0.5, 0.5, size=num_points * sh_dim * 3).astype(np.float32)
    return cloud


def _save(cloud, version=4):
    options = spz.PackOptions()
    options.version = version
    return spz.save_spz_to_buffer(cloud, options)


def _rows(cloud):
    """The cloud's points as rows of every attribute, sorted, so that order doesn't matter."""
    n = cloud.num_points
    table = np.hstack([np.asarray(getattr(cloud, f)).reshape(n, -1) for f in FIELDS if len(getattr(cloud, f))])
    return table[np.lexsort(table.T[::-1])]


def _parse(data):
    magic, version, num_points, sh_degree, frac, flags, num_streams, tbo = HEADER.unpack_from(data)
    toc = [struct.unpack_from("<QQ", data, tbo + 16 * i) for i in range(num_streams)]
    starts, offset = [], tbo + 16 * num_streams
    for compressed, _ in toc:
        starts.append(offset)
        offset += compressed
    records, pos = [], 32
    while pos < tbo:
        rtype, length = struct.unpack_from("<II", data, pos)
        records.append((rtype, data[pos + 8:pos + 8 + length]))
        pos += 8 + length
    return {"num_points": num_points, "flags": flags, "num_streams": num_streams, "toc": toc,
            "starts": starts, "records": records, "end": offset}


def _int24(payload, at):
    return int.from_bytes(payload[at:at + 3], "little", signed=True)


def _index(info):
    """The chunk index, parsed from the record's bytes as extensions/README.md lays them out."""
    payload = next(p for t, p in info["records"] if t == CHUNK_INDEX_TYPE)
    version, num_streams, entry_bytes, chunk_count, root_count, required, extra_offset = INDEX_HEAD.unpack_from(payload)
    assert version == 1 and entry_bytes == 36 + 4 * num_streams
    assert len(payload) == INDEX_HEAD.size + chunk_count * entry_bytes
    # The fields kept for a later revision hold the values the spec fixes.
    assert (root_count, required, extra_offset) == (chunk_count, 0, 0)
    chunks = []
    for i in range(chunk_count):
        at = INDEX_HEAD.size + i * entry_bytes
        (count,) = struct.unpack_from("<I", payload, at)
        box = [_int24(payload, at + 4 + 3 * k) for k in range(6)]
        flags, max_scale, error, first_child, child_count = struct.unpack_from("<BBfII", payload, at + 22)
        assert (error, first_child, child_count) == (0.0, 0, 0)
        sizes = struct.unpack_from(f"<{num_streams}I", payload, at + 36)
        chunks.append({"count": count, "min": box[:3], "max": box[3:], "flags": flags,
                       "max_scale": max_scale, "sizes": sizes})
    return {"num_streams": num_streams, "chunks": chunks}


@pytest.mark.parametrize("sh_degree", [0, 1, 3])
def test_chunked_file_loads_as_the_same_points(sh_degree):
    plain = _save(_make_cloud(1050, sh_degree))
    chunked = spz.chunk_spz(plain, 100)
    np.testing.assert_array_equal(_rows(spz.load_spz_from_buffer(chunked)),
                                  _rows(spz.load_spz_from_buffer(plain)))


def test_index_accounts_for_every_point_and_frame():
    info = _parse(spz.chunk_spz(_save(_make_cloud(1050)), 100))
    index = _index(info)
    chunks = index["chunks"]

    assert info["flags"] & FLAG_HAS_EXTENSIONS
    assert info["records"][0][0] == CHUNK_INDEX_TYPE
    assert index["num_streams"] == info["num_streams"] == 6
    assert [c["count"] for c in chunks] == [100] * 10 + [50]
    assert all(c["flags"] == 0 for c in chunks)
    for s, (compressed, uncompressed) in enumerate(info["toc"]):
        assert sum(c["sizes"][s] for c in chunks) == compressed
        assert uncompressed % info["num_points"] == 0


def _frame_content_size(data, at):
    """Frame_Content_Size of the zstd frame at `at` (RFC 8878, 3.1.1.1), or None if it has none."""
    assert struct.unpack_from("<I", data, at)[0] == ZSTD_MAGIC
    descriptor = data[at + 4]
    fcs_flag, single_segment, dict_flag = descriptor >> 6, (descriptor >> 5) & 1, descriptor & 3
    pos = at + 5 + (0 if single_segment else 1) + (0, 1, 2, 4)[dict_flag]
    size = (1 if single_segment else 0, 2, 4, 8)[fcs_flag]
    if size == 0:
        return None
    value = int.from_bytes(data[pos:pos + size], "little")
    return value + 256 if size == 2 else value


def test_every_chunk_frame_is_a_zstd_frame_that_records_its_decoded_size():
    data = spz.chunk_spz(_save(_make_cloud(1050)), 100)
    info = _parse(data)
    offsets = list(info["starts"])
    for chunk in _index(info)["chunks"]:
        for s, size in enumerate(chunk["sizes"]):
            bytes_per_point = info["toc"][s][1] // info["num_points"]
            assert _frame_content_size(data, offsets[s]) == chunk["count"] * bytes_per_point
            offsets[s] += size
    assert offsets == info["starts"][1:] + [info["end"]] and info["end"] == len(data)


def test_boxes_are_the_exact_boxes_of_each_chunk():
    data = spz.chunk_spz(_save(_make_cloud(1050)), 100)
    positions = np.asarray(spz.load_spz_from_buffer(data).positions).reshape(-1, 3)
    # Positions load as code / 2^fractionalBits, exactly; the default coordinate system flips nothing.
    codes = np.round(positions.astype(np.float64) * (1 << FRACTIONAL_BITS)).astype(np.int64)
    start = 0
    for chunk in _index(_parse(data))["chunks"]:
        rows = codes[start:start + chunk["count"]]
        assert rows.min(axis=0).tolist() == chunk["min"]
        assert rows.max(axis=0).tolist() == chunk["max"]
        start += chunk["count"]
    assert start == len(codes)


def test_chunks_are_compact_regions():
    data = spz.chunk_spz(_save(_make_cloud(4000, sh_degree=0)), 500)
    chunks = _index(_parse(data))["chunks"]
    scene = np.prod(np.max([c["max"] for c in chunks], axis=0) - np.min([c["min"] for c in chunks], axis=0))
    volumes = [np.prod(np.subtract(c["max"], c["min"])) for c in chunks]
    # Eight chunks of uniform points: each box is about an eighth of the scene, and they don't overlap.
    assert max(volumes) < 0.25 * scene and sum(volumes) <= scene


def test_single_chunk_when_the_cloud_is_smaller_than_a_chunk():
    plain = _save(_make_cloud(50))
    chunked = spz.chunk_spz(plain)
    assert [c["count"] for c in _index(_parse(chunked))["chunks"]] == [50]
    np.testing.assert_array_equal(_rows(spz.load_spz_from_buffer(chunked)),
                                  _rows(spz.load_spz_from_buffer(plain)))


def test_chunking_is_reproducible():
    plain = _save(_make_cloud(1050))
    assert spz.chunk_spz(plain, 100) == spz.chunk_spz(plain, 100)


def test_other_records_are_kept_after_the_index():
    cloud = _make_cloud(300)
    camera = spz.SpzExtensionSafeOrbitCameraAdobe()
    camera.safe_orbit_elevation_min = 0.25
    cloud.extensions = [camera]
    chunked = spz.chunk_spz(_save(cloud), 100)

    assert [t for t, _ in _parse(chunked)["records"]] == [CHUNK_INDEX_TYPE, SAFE_ORBIT_CAMERA_TYPE]
    loaded = spz.load_spz_from_buffer(chunked)
    assert len(loaded.extensions) == 1
    assert loaded.extensions[0].safe_orbit_elevation_min == pytest.approx(0.25)


def test_saving_a_loaded_chunked_file_drops_the_index():
    chunked = spz.chunk_spz(_save(_make_cloud(300)), 100)
    resaved = _parse(_save(spz.load_spz_from_buffer(chunked)))
    assert resaved["records"] == [] and not resaved["flags"] & FLAG_HAS_EXTENSIONS


def test_per_point_extension_data_is_refused():
    cloud = _make_cloud(300)
    attribute = spz.SpzExtensionCustomAttributeNiantic()
    attribute.name = "roughness"
    attribute.dim = 1
    attribute.values = np.linspace(0.0, 1.0, 300, dtype=np.float32)
    cloud.extensions = [attribute]
    with pytest.raises(RuntimeError):
        spz.chunk_spz(_save(cloud), 100)


@pytest.mark.parametrize("data", [b"", b"not an spz file"])
def test_bytes_that_are_not_spz_are_refused(data):
    with pytest.raises(RuntimeError):
        spz.chunk_spz(data, 100)


def test_version_3_files_become_chunked_version_4_files():
    plain = _save(_make_cloud(300), version=3)
    chunked = spz.chunk_spz(plain, 100)
    assert HEADER.unpack_from(chunked)[1] == 4
    assert len(spz.load_chunk_index(chunked)["chunks"]) == 3
    np.testing.assert_array_equal(_rows(spz.load_spz_from_buffer(chunked)),
                                  _rows(spz.load_spz_from_buffer(plain)))


def test_version_2_files_are_refused():
    with pytest.raises(RuntimeError):
        spz.chunk_spz(_save(_make_cloud(300), version=2), 100)


def test_chunk_size_must_be_positive():
    with pytest.raises(RuntimeError):
        spz.chunk_spz(_save(_make_cloud(300)), 0)


def _with_index_bytes(data, offset, value):
    """data with value written at offset bytes into the chunk index's payload."""
    return data[:40 + offset] + value + data[40 + offset + len(value):]


def test_library_reads_the_index_the_spec_describes():
    data = spz.chunk_spz(_save(_make_cloud(1050)), 100)
    index = spz.load_chunk_index(data)
    expected = _index(_parse(data))
    assert index["num_streams"] == expected["num_streams"]
    assert [{**c, "sizes": tuple(c["sizes"])} for c in index["chunks"]] == expected["chunks"]


def test_index_is_read_from_the_start_of_the_file_alone():
    data = spz.chunk_spz(_save(_make_cloud(1050)), 100)
    head = _parse(data)["starts"][0]
    assert spz.load_chunk_index(data[:head]) == spz.load_chunk_index(data)
    assert spz.load_chunk_index(data[:head - 1]) is None


def test_files_without_an_index_have_none():
    assert spz.load_chunk_index(_save(_make_cloud(300))) is None
    assert spz.load_chunk_index(_save(_make_cloud(300), version=3)) is None
    assert spz.load_chunk_index(b"") is None


@pytest.mark.parametrize("offset, value", [
    (0, b"\x02"),                         # a version this reader doesn't know
    (1, b"\x05"),                         # stream count that isn't the header's
    (2, struct.pack("<H", 59)),           # entries too short for their fields
    (12, struct.pack("<I", 1)),           # a feature this reader doesn't know
    (24, struct.pack("<I", 99)),          # counts that don't sum to the file's points
    (24 + 36, struct.pack("<I", 1)),      # sizes that don't sum to the stream's bytes
    (24 + 22, b"\x01"),                   # an entry that isn't a core chunk, so its points are missing
    (24 + 4, b"\xff\xff\x7f"),            # a box whose min is above its max
])
def test_an_index_that_does_not_describe_the_file_is_ignored(offset, value):
    data = spz.chunk_spz(_save(_make_cloud(1050)), 100)
    assert len(spz.load_chunk_index(data)["chunks"]) == 11
    damaged = _with_index_bytes(data, offset, value)
    assert spz.load_chunk_index(damaged) is None
    # The index is only a description: the points still load.
    np.testing.assert_array_equal(_rows(spz.load_spz_from_buffer(damaged)),
                                  _rows(spz.load_spz_from_buffer(data)))


def test_longer_entries_and_trailing_bytes_are_skipped():
    data = spz.chunk_spz(_save(_make_cloud(300)), 100)
    info = _parse(data)
    payload = info["records"][0][1]
    entries = [payload[24 + 60 * i:24 + 60 * (i + 1)] + b"\xaa" * 4 for i in range(3)]
    grown = payload[:2] + struct.pack("<H", 64) + payload[4:24] + b"".join(entries) + b"\xbb" * 5
    record = struct.pack("<II", CHUNK_INDEX_TYPE, len(grown)) + grown
    toc_offset = 32 + len(record)
    rewritten = data[:16] + struct.pack("<I", toc_offset) + data[20:32] + record + data[40 + len(payload):]
    assert spz.load_chunk_index(rewritten) == spz.load_chunk_index(data)


def test_a_chunk_without_points_voids_the_index():
    data = spz.chunk_spz_as(_save(_make_cloud(300)), list(range(300)), [100, 200])
    # Moving a chunk's points to its neighbour keeps every sum, so only the count rule catches it.
    moved = _with_index_bytes(_with_index_bytes(data, 24, struct.pack("<I", 0)), 24 + 60, struct.pack("<I", 300))
    assert spz.load_chunk_index(moved) is None


def test_reserved_fields_are_ignored():
    data = spz.chunk_spz(_save(_make_cloud(300)), 100)
    index = spz.load_chunk_index(data)
    changed = data
    for offset, value in [(8, struct.pack("<I", 99)), (16, struct.pack("<Q", 2**60)),
                          (24 + 24, struct.pack("<fII", float("nan"), 7, 9))]:
        changed = _with_index_bytes(changed, offset, value)
    assert spz.load_chunk_index(changed) == index


def test_an_index_that_is_not_the_first_record_is_ignored():
    data = spz.chunk_spz(_save(_make_cloud(300)), 100)
    info = _parse(data)
    index_record = data[32:40 + len(info["records"][0][1])]
    other = struct.pack("<II", 0x7E570001, 4) + b"\0" * 4
    toc_offset = 32 + len(other) + len(index_record)
    moved = data[:16] + struct.pack("<I", toc_offset) + data[20:32] + other + index_record + \
        data[32 + len(index_record):]
    assert spz.load_chunk_index(moved) is None
    np.testing.assert_array_equal(_rows(spz.load_spz_from_buffer(moved)), _rows(spz.load_spz_from_buffer(data)))


def test_max_scale_bounds_the_scales_of_each_chunk():
    cloud = _make_cloud(1050)
    data = spz.chunk_spz(_save(cloud), 100)
    loaded = spz.load_spz_from_buffer(data)
    # Scales are stored as round((log scale + 10) * 16).
    stored = np.round((np.asarray(loaded.scales).reshape(-1, 3) + 10.0) * 16.0).astype(int)
    start = 0
    for chunk in spz.load_chunk_index(data)["chunks"]:
        assert chunk["max_scale"] == stored[start:start + chunk["count"]].max()
        start += chunk["count"]
    assert start == 1050


def test_flag_bits_the_reader_does_not_know_keep_the_index():
    data = spz.chunk_spz(_save(_make_cloud(300)), 100)
    index = spz.load_chunk_index(_with_index_bytes(data, 24 + 22, b"\x82"))
    assert [c["flags"] for c in index["chunks"]] == [0x82, 0, 0]


def _point_rows(data):
    cloud = spz.load_spz_from_buffer(data)
    return np.hstack([np.asarray(getattr(cloud, f)).reshape(cloud.num_points, -1) for f in FIELDS])


def _sorted(rows):
    return rows[np.lexsort(rows.T[::-1])]


def test_a_callers_chunks_hold_the_points_it_names():
    plain = _save(_make_cloud(1000))
    order = np.random.default_rng(1).permutation(1000)
    counts = [300, 50, 650]
    chunked = spz.chunk_spz_as(plain, order.tolist(), counts, [0, 2, 0])

    index = spz.load_chunk_index(chunked)
    assert [c["count"] for c in index["chunks"]] == counts
    assert [c["flags"] for c in index["chunks"]] == [0, 2, 0]
    before, after = _point_rows(plain), _point_rows(chunked)
    start = 0
    for count in counts:
        np.testing.assert_array_equal(_sorted(after[start:start + count]),
                                      _sorted(before[order[start:start + count]]))
        start += count


def test_the_order_inside_a_chunk_is_the_librarys():
    plain = _save(_make_cloud(1000))
    order = np.arange(1000)
    shuffled = np.concatenate([np.random.default_rng(2).permutation(order[:400]), order[400:][::-1]])
    assert spz.chunk_spz_as(plain, order.tolist(), [400, 600]) == \
        spz.chunk_spz_as(plain, shuffled.tolist(), [400, 600])
    # chunk_spz puts its own chunks in the same order.
    chunked = spz.chunk_spz(plain, 100)
    assert spz.chunk_spz_as(chunked, order.tolist(), [100] * 10) == chunked


def _z_order_keys(data):
    """Each point's Z-order key, computed from its center as extensions/README.md defines it."""
    positions = np.asarray(spz.load_spz_from_buffer(data).positions, dtype=np.float64).reshape(-1, 3)
    top = (np.round(positions * (1 << FRACTIONAL_BITS)).astype(np.int64) + (1 << 23)) >> 3
    keys = np.zeros(len(top), dtype=np.int64)
    for bit in range(21):
        for axis in range(3):
            keys |= ((top[:, axis] >> bit) & 1) << (3 * bit + axis)
    return keys


@pytest.mark.parametrize("chunk", [
    lambda plain: spz.chunk_spz(plain, 300),
    lambda plain: spz.chunk_spz_as(plain, np.random.default_rng(3).permutation(1000).tolist(), [300, 300, 400]),
])
def test_points_of_a_chunk_are_in_the_specs_z_order(chunk):
    data = chunk(_save(_make_cloud(1000)))
    keys = _z_order_keys(data)
    assert len(np.unique(keys)) > 900  # the key tells the points apart
    start = 0
    for count in (c["count"] for c in spz.load_chunk_index(data)["chunks"]):
        assert np.all(np.diff(keys[start:start + count]) >= 0)
        start += count
    assert start == 1000


def test_points_with_the_same_key_keep_their_order():
    cloud = _make_cloud(200)
    cloud.positions = np.zeros(600, dtype=np.float32)
    plain = _save(cloud)
    chunked = spz.chunk_spz_as(plain, list(range(199, -1, -1)), [200])
    np.testing.assert_array_equal(_point_rows(chunked), _point_rows(plain))


@pytest.mark.parametrize("order, counts, flags", [
    (list(range(299)), [100, 199], []),             # a point left out
    ([0] + list(range(299)), [100, 200], []),       # a point named twice
    (list(range(299)) + [300], [100, 200], []),     # a point that doesn't exist
    (list(range(300)), [100, 100], []),             # chunks that don't hold every point
    (list(range(300)), [300, 0], []),               # an empty chunk
    (list(range(300)), [100, 200], [0]),            # flags for some chunks only
    (list(range(300)), [100, 200], [1, 0]),         # NOT_CORE, which version 1 writers never set
])
def test_chunks_that_do_not_fit_the_cloud_are_refused(order, counts, flags):
    with pytest.raises(RuntimeError):
        spz.chunk_spz_as(_save(_make_cloud(300)), order, counts, flags)
