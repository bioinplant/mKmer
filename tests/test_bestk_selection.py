"""Unit tests for the automatic best-K selection logic (mKmer.KmerFrequency).

Run with pytest, or directly: python tests/test_bestk_selection.py
"""

import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from mKmer.KmerFrequency.KmerFrequency import (  # noqa: E402
    extract_k, select_best_k, write_best_k_file, read_histo,
)
from mKmer.KmerAuto.KmerAuto import (  # noqa: E402
    read_key_value_file, read_first_number, find_histo_for_k,
)


def _write_histo(directory, name, records):
    path = os.path.join(directory, name)
    with open(path, 'w') as f:
        for depth, count in records:
            f.write("%d %d\n" % (depth, count))
    return path


def test_extract_k():
    assert extract_k("/any/path/13mer_counts.histo") == 13
    assert extract_k("11mer_counts.histo") == 11


def test_read_histo():
    with tempfile.TemporaryDirectory() as d:
        path = _write_histo(d, "x.histo", [(1, 10), (2, 20)])
        assert read_histo(path) == [(1, 10), (2, 20)]


def test_select_best_k_prefers_largest_qualifying():
    with tempfile.TemporaryDirectory() as d:
        paths = [
            # peak at depth 2 -> does not qualify
            _write_histo(d, "11mer_counts.histo", [(1, 500), (2, 900), (3, 300)]),
            # peak at depth 1 -> qualifies
            _write_histo(d, "12mer_counts.histo", [(1, 8000), (2, 3000)]),
            # peak at depth 1 -> qualifies, largest -> wins
            _write_histo(d, "13mer_counts.histo", [(1, 12000), (2, 4000)]),
        ]
        best_k, best_histo, info, reason = select_best_k(paths)
        assert best_k == 13
        assert best_histo.endswith("13mer_counts.histo")
        assert set(info) == {11, 12, 13}
        assert "largest" in reason


def test_select_best_k_fallback_when_none_qualifies():
    with tempfile.TemporaryDirectory() as d:
        paths = [
            _write_histo(d, "11mer_counts.histo", [(1, 100), (2, 900)]),
            _write_histo(d, "12mer_counts.histo", [(1, 100), (2, 300), (3, 900)]),
        ]
        best_k, _, _, reason = select_best_k(paths)
        assert best_k == 11
        assert "fell back" in reason


def test_write_and_parse_best_k_file():
    with tempfile.TemporaryDirectory() as d:
        write_best_k_file(d, 13, "/tmp/13mer_counts.histo", "test rule")
        kv = read_key_value_file(os.path.join(d, "best_k.txt"))
        assert int(kv["best_k"]) == 13
        assert kv["best_histo"] == "13mer_counts.histo"
        assert kv["rule"] == "test rule"


def test_find_histo_for_k():
    with tempfile.TemporaryDirectory() as d:
        paths = [_write_histo(d, "12mer_counts.histo", [(1, 1)])]
        assert find_histo_for_k(paths, 12).endswith("12mer_counts.histo")


def test_read_first_number():
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "topkmer.txt")
        with open(path, "w") as f:
            f.write("10234\n")
        assert read_first_number(path) == 10234


if __name__ == "__main__":
    test_extract_k()
    test_read_histo()
    test_select_best_k_prefers_largest_qualifying()
    test_select_best_k_fallback_when_none_qualifies()
    test_write_and_parse_best_k_file()
    test_find_histo_for_k()
    test_read_first_number()
    print("ALL_UNIT_TESTS_PASSED")
