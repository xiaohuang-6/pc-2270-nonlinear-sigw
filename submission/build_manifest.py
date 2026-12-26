#!/usr/bin/env python3
"""
PC-002270: Build deterministic SHA-256 manifest.json covering all tracked
submission files, data certificates, proof, log, and verification scripts.
"""
from __future__ import annotations

import hashlib
import json
import os


INCLUDE_DIRS = ["submission", "data", "trace"]
INCLUDE_FILES = ["README.md", "proof.md", "log.md", "verify.sh", "LICENSE"]
SKIP_NAMES = {"__pycache__", "misner_sharp_1d", "reentry_3d_spectral", "tamper_results.json"}
SKIP_EXTS = {".pyc", ".pyo", ".o"}


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    files = {}
    for fn in INCLUDE_FILES:
        if os.path.isfile(fn):
            files[fn] = sha256_file(fn)
    for d in INCLUDE_DIRS:
        if not os.path.isdir(d):
            continue
        for root, dirs, fnames in os.walk(d):
            dirs[:] = sorted(x for x in dirs if x not in SKIP_NAMES)
            for fn in sorted(fnames):
                if fn in SKIP_NAMES or os.path.splitext(fn)[1] in SKIP_EXTS:
                    continue
                rel = os.path.join(root, fn).replace("\\", "/")
                files[rel] = sha256_file(rel)
    manifest = {
        "problem": "PC-002270",
        "title": "Nonlinear horizon-reentry corrections to scalar-induced gravitational-wave spectra",
        "file_count": len(files),
        "files": dict(sorted(files.items())),
    }
    with open("manifest.json", "w") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"Wrote manifest.json ({len(files)} files)")


if __name__ == "__main__":
    main()
