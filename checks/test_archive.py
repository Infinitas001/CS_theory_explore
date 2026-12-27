"""Check public navigation, provenance and rejection of corrupted CSVs."""

import json
import re
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from .archive import ARCHIVE, ROOT, ROUNDS, verify
from .reproduce import compare_csv


class ArchiveTests(unittest.TestCase):
    def test_manifest_and_turn_mapping(self):
        self.assertEqual(verify(), 16)
        turns = json.loads((ARCHIVE / "index.json").read_text(encoding="utf-8"))
        self.assertEqual([x["turn"] for x in turns], [f"T{i:02}" for i in range(1, 7)])
        self.assertEqual([t["turn"] for t in turns if not t["answer"]], ["T02"])
        self.assertEqual(sum(len(t.get("citations", [])) for t in turns), 20)
        for turn in turns:
            if not turn["answer"]:
                continue
            body = (ARCHIVE / turn["answer"]).read_text(encoding="utf-8")
            for n in turn["citations"]:
                self.assertIn(f"references.md#{turn['turn'].lower()}-{n}", body)
            for filename in turn["attachments"].values():
                self.assertIn(filename, body)
            self.assertEqual(body.count("!["), len(turn["images"]))

    def test_relative_links(self):
        documents = [ROOT / "README.md", ROOT / "AGENTS.md"]
        for folder in (ARCHIVE, ROUNDS, ROOT / "research", ROOT / "experiments", ROOT / "verification"):
            documents.extend(folder.rglob("*.md"))
        for source in documents:
            text = source.read_text(encoding="utf-8")
            self.assertNotRegex(text, r"sandbox:/|chatgpt-content-reference|sediment://|/workspace/")
            for dest in re.findall(r"\]\(([^)\n]+)\)", text):
                if dest.startswith(("https://", "http://")):
                    continue
                location, _, anchor = dest.partition("#")
                target = (source.parent / location).resolve() if location else source
                self.assertTrue(target.is_relative_to(ROOT) and target.exists(), (source, dest))
                if anchor:
                    self.assertIn(f'id="{anchor}"', target.read_text(encoding="utf-8"))

    def test_csv_replay_rejects_drift(self):
        with TemporaryDirectory() as temp:
            a, b = Path(temp) / "a.csv", Path(temp) / "b.csv"
            ref = "grid,ref,change3\nold,0.1,0\nnew,nan,1\n"
            a.write_text(ref)
            b.write_text(ref.replace("0.1", "0.100000001"))
            self.assertEqual(compare_csv(a, b), "matches within tolerance")
            with self.assertRaises(ValueError):
                compare_csv(a, b, exact=True)
            for source, swap in (
                ("0.1", "0.11"),
                ("nan", "1"),
                ("change3", "change2"),
                ("old", "new"),
                ("0.1,0", "0.1,1"),
                ("new,nan,1\n", ""),
            ):
                b.write_text(ref.replace(source, swap))
                with self.assertRaises(ValueError):
                    compare_csv(a, b)
