"""Exercise the full-stream gate independently of the generation library."""

import hashlib
import json
import platform
import sys
from importlib.metadata import version
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bench_stream import check_files, main


def test_compare(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    data = b"first\nother\nthird\n"
    a.write_bytes(data)
    b.write_bytes(data)
    args = (a, b, 3, b"first\n", b"third\n")
    assert check_files(*args) == hashlib.sha256(data).hexdigest()
    for broken in (data.replace(b"other", b"OTHER"), data[:-1], data + b"x"):
        b.write_bytes(broken)
        with pytest.raises(ArithmeticError):
            check_files(*args)
    b.write_bytes(data)
    with pytest.raises(ArithmeticError, match="fresh exporter"):
        check_files(a, b, 3, b"first\n", b"wrong\n")
    a.write_bytes(b"x" * 3)
    b.write_bytes(b"x" * 3)
    with pytest.raises(ArithmeticError, match="distinct frame"):
        check_files(a, b, 3, b"x", b"x")


def test_arguments(tmp_path):
    for args in (["--rounds", "0"], ["--count", "1", "1"], ["--base", str(2**32 - 1)]):
        with pytest.raises(SystemExit):
            main(["--out", str(tmp_path / "unused"), *args])
    assert not (tmp_path / "unused").exists()
    with pytest.raises(SystemExit):
        main(["--out", str(tmp_path)])


def test_real_files(tmp_path):
    pytest.importorskip("genice3")
    if platform.python_implementation() != "CPython" or sys.version_info[:2] != (3, 12):
        pytest.skip("requires CPython 3.12")
    pins = {"genice3": "3.1.3", "genice-core": "1.6.1", "networkx": "3.7", "numpy": "2.5.5"}
    if any(version(k) != v for k, v in pins.items()):
        pytest.skip("requires the genice extra")
    out = tmp_path / "pairs"
    main(["--out", str(out), "--base", "2007", "--count", "1", "8", "--rounds", "2"])
    rows = [json.loads(line) for line in (out / "pairs.jsonl").read_text().splitlines()]
    assert [r["base"] for r in rows] == [2007, 2008, 2009, 2017]
    assert [r["order"][0] for r in rows] == ["stock", "batch", "stock", "batch"]
    for row in rows:
        folder = out / row["directory"]
        ref = (folder / "stock.gro").read_bytes()
        assert ref == (folder / "batch.gro").read_bytes()
        assert row["sha256"] == hashlib.sha256(ref).hexdigest()
        assert row["stock"]["waters"] == row["batch"]["waters"] == 128
        assert len(ref) == row["stock"]["bytes"] == row["batch"]["bytes"]
