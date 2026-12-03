#!/usr/bin/env python3
"""Assemble PyVAM Web, optionally with a self-hosted Pyodide distribution."""

import argparse
import ast
import json
from pathlib import Path, PurePosixPath
import shutil
import shlex
import subprocess
import tarfile
import tempfile
import urllib.request


ROOT = Path(__file__).resolve().parents[1]
VERSION = "0.27.5"
RUNTIME_URL = (
    f"https://github.com/pyodide/pyodide/releases/download/{VERSION}/"
    f"pyodide-{VERSION}.tar.bz2"
)
CORE_FILES = (
    "pyodide.js", "pyodide.asm.js", "pyodide.asm.wasm",
    "python_stdlib.zip", "pyodide-lock.json",
)


def validate_runtime(directory):
    """Require the right runtime and every transitive plotting dependency."""
    for name in CORE_FILES:
        if not (directory / name).is_file():
            raise ValueError(f"Missing runtime file: {name}")
    lock = json.loads((directory / "pyodide-lock.json").read_text())
    if lock.get("info", {}).get("version") != VERSION:
        raise ValueError(f"Expected Pyodide {VERSION}; use its full distribution")
    packages = lock["packages"]
    pending = ["matplotlib", "biopython"]
    checked = set()
    while pending:
        name = pending.pop()
        if name in checked:
            continue
        checked.add(name)
        package = packages[name]
        filename = package["file_name"]
        if PurePosixPath(filename).name != filename:
            raise ValueError(f"Invalid runtime package filename: {filename}")
        if not (directory / filename).is_file():
            raise ValueError(f"Missing package {name}: {filename}. Use the full archive, not pyodide-core.")
        pending.extend(package.get("depends", []))


def install_runtime(archive, site):
    """Stage and validate before replacing an existing runtime directory."""
    with tempfile.TemporaryDirectory(prefix=".runtime-", dir=site) as temporary:
        staged = Path(temporary) / "runtime"
        staged.mkdir()
        with tarfile.open(archive, "r:*") as bundle:
            members = bundle.getmembers()
            roots = [PurePosixPath(m.name).parent for m in members
                     if m.isfile() and PurePosixPath(m.name).name == "pyodide.js"]
            if len(roots) != 1:
                raise ValueError("Archive must contain exactly one Pyodide distribution")
            prefix = roots[0]
            for member in members:
                path = PurePosixPath(member.name)
                if path.is_absolute() or ".." in path.parts:
                    raise ValueError(f"Unsafe archive path: {member.name}")
                if not path.is_relative_to(prefix):
                    continue
                destination = staged / path.relative_to(prefix)
                if member.isdir():
                    destination.mkdir(parents=True, exist_ok=True)
                elif member.isfile():
                    destination.parent.mkdir(parents=True, exist_ok=True)
                    with bundle.extractfile(member) as source, destination.open("wb") as output:
                        shutil.copyfileobj(source, output)
                # Links and special files are not needed by the static web runtime.
        validate_runtime(staged)
        target = site / "runtime"
        if target.is_symlink():
            raise ValueError("Refusing to replace a runtime symlink")
        if target.exists():
            shutil.rmtree(target)
        staged.rename(target)


def download_runtime(destination):
    print(f"Downloading full Pyodide {VERSION} (200+ MB) from:\n{RUNTIME_URL}", flush=True)
    with urllib.request.urlopen(RUNTIME_URL, timeout=60) as response, destination.open("wb") as output:
        downloaded = 0
        next_report = 20 * 1024 * 1024
        while chunk := response.read(1024 * 1024):
            output.write(chunk)
            downloaded += len(chunk)
            if downloaded >= next_report:
                print(f"Downloaded {downloaded // (1024 * 1024)} MB…", flush=True)
                next_report += 20 * 1024 * 1024


def prepare_site(site):
    site = site.resolve()
    # A build must not overwrite source files or an ancestor of this repository.
    if site == ROOT or ROOT.is_relative_to(site) or any(
        site.is_relative_to(ROOT / name) for name in ("docs", "pyvam", "scripts", "tests", ".git")
    ):
        raise ValueError("Choose a separate output directory, such as /tmp/pyvam-web")
    site.mkdir(parents=True, exist_ok=True)
    shutil.copytree(ROOT / "docs", site, dirs_exist_ok=True)
    (site / "pyvam").mkdir(exist_ok=True)
    for name in ("config.py", "parserGB.py", "drawMT.py"):
        shutil.copy2(ROOT / "pyvam" / name, site / "pyvam" / name)
    tree = ast.parse((ROOT / "setup.py").read_text())
    setup = next(n for n in ast.walk(tree) if isinstance(n, ast.Call)
                 and isinstance(n.func, ast.Name) and n.func.id == "setup")
    version = next(ast.literal_eval(k.value) for k in setup.keywords if k.arg == "version")
    try:
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        commit = "unknown"
    (site / "build-info.json").write_text(json.dumps({"version": f"v{version}-local", "commit": commit}))
    return site


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("/tmp/pyvam-web"))
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--download-runtime", action="store_true", help="Download the full official Pyodide release")
    source.add_argument("--runtime-archive", type=Path, help="Install an already downloaded full Pyodide archive")
    args = parser.parse_args()
    try:
        site = prepare_site(args.output)
        if args.download_runtime:
            with tempfile.TemporaryDirectory(prefix="pyvam-download-") as temporary:
                archive = Path(temporary) / "pyodide.tar.bz2"
                download_runtime(archive)
                install_runtime(archive, site)
        elif args.runtime_archive:
            install_runtime(args.runtime_archive, site)
        local = (site / "runtime").exists()
        if local:
            validate_runtime(site / "runtime")
    except (OSError, ValueError, KeyError, tarfile.TarError) as error:
        parser.exit(1, f"Preparation failed: {error}\n")
    print(f"Site ready: {site}")
    print(f"python -m http.server 8000 --bind 127.0.0.1 --directory {shlex.quote(str(site))}")
    print("Open http://localhost:8000/" + ("?runtime-source=local" if local else ""))


if __name__ == "__main__":
    main()
