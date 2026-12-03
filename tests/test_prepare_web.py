"""Offline checks for full-runtime installation and incomplete archive recovery."""

import io
import json
from pathlib import Path
import runpy
import tarfile

import pytest


PREPARE = runpy.run_path(str(Path(__file__).resolve().parents[1] / "scripts" / "prepare_web.py"))


def archive(tmp_path, prefix="pyodide/", missing=None, extra=None, version="0.27.5"):
    packages = {
        "matplotlib": {"file_name": "matplotlib.whl", "depends": ["numpy", "fonts"]},
        "biopython": {"file_name": "biopython.whl", "depends": ["numpy"]},
        "numpy": {"file_name": "numpy.whl", "depends": []},
        "fonts": {"file_name": "fonts.zip", "depends": []},
    }
    files = {name: b"fixture" for name in PREPARE["CORE_FILES"]}
    files.update({p["file_name"]: b"package" for p in packages.values()})
    files["pyodide-lock.json"] = json.dumps({"info": {"version": version}, "packages": packages}).encode()
    if missing:
        del files[missing]
    files = {prefix + name: data for name, data in files.items()}
    if extra:
        files[extra] = b"unsafe"
    path = tmp_path / "runtime.tar.bz2"
    with tarfile.open(path, "w:bz2") as bundle:
        for name, data in files.items():
            member = tarfile.TarInfo(name)
            member.size = len(data)
            bundle.addfile(member, io.BytesIO(data))
    return path


@pytest.mark.parametrize("prefix", ["pyodide/", ""])
def test_install_and_refresh_preserves_local_runtime(tmp_path, prefix):
    site = PREPARE["prepare_site"](tmp_path / "site")
    PREPARE["install_runtime"](archive(tmp_path, prefix), site)
    PREPARE["prepare_site"](site)
    PREPARE["validate_runtime"](site / "runtime")
    assert (site / "pyvam" / "drawMT.py").is_file()
    assert (site / "runtime" / "numpy.whl").read_bytes() == b"package"
    assert (site / "build-info.json").is_file()


@pytest.mark.parametrize("kwargs, message", [
    ({"missing": "numpy.whl"}, "Missing package numpy"),
    ({"version": "0.27.4"}, "Expected Pyodide 0.27.5"),
    ({"extra": "pyodide/../../escape"}, "Unsafe archive path"),
])
def test_bad_archive_does_not_replace_existing_runtime(tmp_path, kwargs, message):
    site = tmp_path / "site"
    runtime = site / "runtime"
    runtime.mkdir(parents=True)
    (runtime / "existing").write_text("keep")
    with pytest.raises(ValueError, match=message):
        PREPARE["install_runtime"](archive(tmp_path, **kwargs), site)
    assert (runtime / "existing").read_text() == "keep"
    assert not (tmp_path / "escape").exists()
