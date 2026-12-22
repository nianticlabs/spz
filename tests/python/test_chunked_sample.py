"""samples/chunked.spz, the chunked file readers are tested with (see extensions/README.md).

Runs in builds without extension support too: such a build must load a chunked file whole.
"""
import struct
from pathlib import Path

import numpy as np
import pytest

import spz

SAMPLE = Path(__file__).resolve().parents[2] / "samples" / "chunked.spz"
COUNTS, FLAGS = [600, 600, 600, 200], [0, 0, 0, 2]
FIELDS = ("positions", "scales", "rotations", "alphas", "colors")


def _source_cloud():
    """The cloud the sample was written from."""
    rng = np.random.default_rng(7)
    n = sum(COUNTS)
    cloud = spz.GaussianCloud()
    cloud.sh_degree = 0
    cloud.positions = rng.uniform(-4.0, 4.0, size=n * 3).astype(np.float32)
    cloud.scales = rng.uniform(-6.0, -2.0, size=n * 3).astype(np.float32)
    cloud.rotations = rng.uniform(-1.0, 1.0, size=n * 4).astype(np.float32)
    cloud.alphas = rng.uniform(-1.0, 1.0, size=n).astype(np.float32)
    cloud.colors = rng.uniform(0.0, 1.0, size=n * 3).astype(np.float32)
    cloud.sh = np.zeros(0, dtype=np.float32)
    return cloud


def _rows(cloud):
    n = cloud.num_points
    table = np.hstack([np.asarray(getattr(cloud, f)).reshape(n, -1) for f in FIELDS])
    return table[np.lexsort(table.T[::-1])]


def test_sample_loads_whole_as_the_points_it_was_written_from():
    plain = spz.load_spz_from_buffer(spz.save_spz_to_buffer(_source_cloud(), spz.PackOptions()))
    sample = spz.load_spz(str(SAMPLE))
    assert sample.num_points == sum(COUNTS)
    np.testing.assert_array_equal(_rows(sample), _rows(plain))


def test_sample_streams_are_one_zstd_frame_per_chunk():
    data = SAMPLE.read_bytes()
    num_streams, toc_offset = data[15], struct.unpack_from("<I", data, 16)[0]
    assert struct.unpack_from("<II", data, 32) == (0x4E530003, 24 + len(COUNTS) * (36 + 4 * num_streams))
    offset = toc_offset + 16 * num_streams
    for stream in range(num_streams):
        for chunk in range(len(COUNTS)):
            assert struct.unpack_from("<I", data, offset)[0] == 0xFD2FB528
            offset += struct.unpack_from("<I", data, 40 + 24 + chunk * (36 + 4 * num_streams) + 36 + 4 * stream)[0]
    assert offset == len(data)


def test_sample_is_what_the_library_writes():
    if not hasattr(spz, "chunk_spz_as"):
        pytest.skip("a build without extension support reads the sample but can't write one")
    plain = spz.save_spz_to_buffer(_source_cloud(), spz.PackOptions())
    written = spz.chunk_spz_as(plain, list(range(sum(COUNTS))), COUNTS, FLAGS)
    # Compared by index and by points, not by bytes: zstd's output differs between its versions.
    index, sample = spz.load_chunk_index(written), spz.load_chunk_index(SAMPLE.read_bytes())
    assert [c["count"] for c in sample["chunks"]] == COUNTS
    assert [c["flags"] for c in sample["chunks"]] == FLAGS
    for key in ("count", "min", "max", "flags", "max_scale"):
        assert [c[key] for c in index["chunks"]] == [c[key] for c in sample["chunks"]]
    np.testing.assert_array_equal(_rows(spz.load_spz_from_buffer(written)),
                                  _rows(spz.load_spz(str(SAMPLE))))
