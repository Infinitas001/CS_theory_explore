"""Check the imported files, without running notebook code or needing NumPy."""

import hashlib
import json
import re
import zipfile

from . import ROOT

ARCHIVE = ROOT / "archive"
ROUNDS = ROOT / "rounds"
SCRIPTS = {"01": "verify_pairing.py", "02": "pairing_round2.py", "03": "pairing_round3.py"}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify():
    expected = {ARCHIVE / name for name in ("index.json", "high_Tc_round3.zip")}
    for number, name in SCRIPTS.items():
        folder = ROUNDS / number
        expected.update(p for p in folder.iterdir() if p.is_file())
        (notebook,) = folder.glob("*.md")
        blocks = re.findall(
            rb"^```python\r?\n(.*?)^```\s*$", notebook.read_bytes(), re.MULTILINE | re.DOTALL
        )
        if blocks != [(folder / name).read_bytes()]:
            raise ValueError(f"{notebook.name}: embedded script differs from {name}")

    paths = set()
    for line in (ARCHIVE / "SHA256SUMS").read_text().splitlines():
        sha, filename = line.split("  ", 1)
        path = ROOT / filename
        if path not in expected or path in paths or digest(path) != sha:
            raise ValueError(f"Unexpected file, duplicate or changed SHA-256: {filename}")
        paths.add(path)
    if paths != expected:
        raise ValueError(f"Update the archive inventory: {expected - paths}")

    with zipfile.ZipFile(ARCHIVE / "high_Tc_round3.zip") as original:
        files = {p.name: p for p in paths if p.parent == ROUNDS / "03"}
        if sorted(files) != sorted(original.namelist()) or original.testzip():
            raise ValueError("The round 03 zip member list or CRC differs")
        for name, path in files.items():
            if original.read(name) != path.read_bytes():
                raise ValueError(f"{name} differs from the supplied zip")

    turns = json.loads((ARCHIVE / "index.json").read_text(encoding="utf-8"))
    for entry in turns:
        if entry["answer"] and digest(ARCHIVE / entry["answer"]) != entry["archive_sha256"]:
            raise ValueError(f"Changed answer: {entry['turn']}")
    return len(paths)


if __name__ == "__main__":
    print(f"Verified {verify()} hashes, all archived answers, 3 code blocks and the round 03 zip.")
