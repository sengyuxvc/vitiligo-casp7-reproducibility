#!/usr/bin/env python3
"""Write a deterministic SHA-256 manifest for release files."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path


EXCLUDED_PARTS = {".git", ".venv", "__pycache__", "generated"}
EXCLUDED_NAMES = {".DS_Store", "MANIFEST.sha256"}


def digest(path: Path) -> str:
    hasher = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            hasher.update(block)
    return hasher.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path, nargs="?", default=Path.cwd())
    args = parser.parse_args()
    root = args.root.resolve()

    files = []
    for path in root.rglob("*"):
        relative = path.relative_to(root)
        if not path.is_file() or path.name in EXCLUDED_NAMES:
            continue
        if any(part in EXCLUDED_PARTS for part in relative.parts):
            continue
        files.append(relative)

    lines = [f"{digest(root / relative)}  {relative.as_posix()}" for relative in sorted(files)]
    output = root / "MANIFEST.sha256"
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"PASS: wrote {len(lines)} hashes to {output.name}")


if __name__ == "__main__":
    main()
