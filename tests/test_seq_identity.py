"""Tests for g2f_seq_identity.py (synthetic sequences only)."""
import gzip
import json
import os
import subprocess
import sys
import tempfile
import unittest

import util

TOOL = os.path.join(util.PIPELINE_DIR, "scripts", "g2f_seq_identity.py")
SEQ = {"SAMPLE_A_chr01": "ACGTNNNNNacgt" * 9, "SAMPLE_A_chr02": "GGGCCCAT" * 11, "ctg7": "ATATCG" * 7}


def write(path, recs, width=20, gz=False, desc=""):
    text = "".join(f">{i}{desc}\n" + "\n".join(s[k:k + width] for k in range(0, len(s), width)) + "\n"
                   for i, s in recs)
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        with open(path, "w") as fh:
            fh.write(text)
    return path


def run(*args):
    return subprocess.run([sys.executable, TOOL] + [str(a) for a in args], capture_output=True, text=True)


def digest(path, d):
    out = f"{d}/{os.path.basename(path)}.json"
    r = run("digest", path, "--json", out)
    assert r.returncode == 0, r.stderr
    with open(out) as fh:
        return json.load(fh), out


class SeqIdentity(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.base, self.bj = digest(write(f"{self.d}/a.fa", SEQ.items()), self.d)

    def test_format_independent(self):
        """Line width, gzip, header descriptions and soft-masking do not change identity."""
        soft = [(i, s.lower()) for i, s in SEQ.items()]
        other, _ = digest(write(f"{self.d}/b.fa.gz", soft, width=7, gz=True, desc=" some text"), self.d)
        self.assertEqual(other["named_digest"], self.base["named_digest"])
        self.assertEqual(other["content_digest"], self.base["content_digest"])
        self.assertEqual(other["total_bp"], sum(len(s) for s in SEQ.values()))

    def test_order_independent(self):
        other, _ = digest(write(f"{self.d}/c.fa", reversed(list(SEQ.items()))), self.d)
        self.assertEqual(other["named_digest"], self.base["named_digest"])

    def test_rename_detected_with_map(self):
        ren = {"SAMPLE_A_chr01": "chr01", "SAMPLE_A_chr02": "chr02", "ctg7": "ctg7"}
        other, oj = digest(write(f"{self.d}/d.fa", [(ren[i], s) for i, s in SEQ.items()]), self.d)
        self.assertEqual(other["content_digest"], self.base["content_digest"])
        self.assertNotEqual(other["named_digest"], self.base["named_digest"])
        r = run("compare", self.bj, oj)
        self.assertEqual(r.returncode, 0, r.stderr)
        rep = json.loads(r.stdout)
        self.assertFalse(rep["same_coordinates"])
        self.assertEqual(rep["id_map"], ren)

    def test_one_base_change_detected(self):
        mod = dict(SEQ)
        mod["ctg7"] = "C" + mod["ctg7"][1:]
        other, oj = digest(write(f"{self.d}/e.fa", mod.items()), self.d)
        self.assertNotEqual(other["content_digest"], self.base["content_digest"])
        r = run("compare", self.bj, oj)
        self.assertEqual(r.returncode, 1)
        self.assertFalse(json.loads(r.stdout)["same_content"])

    def test_duplicate_ids_rejected(self):
        r = run("digest", write(f"{self.d}/f.fa", [("x", "ACGT"), ("x", "GGGG")]))
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("duplicate", r.stderr)

    def test_ambiguous_rename_has_no_map(self):
        a, aj = digest(write(f"{self.d}/g.fa", [("x", "ACGT"), ("y", "ACGT")]), self.d)
        b, bj = digest(write(f"{self.d}/h.fa", [("p", "ACGT"), ("q", "ACGT")]), self.d)
        rep = json.loads(run("compare", aj, bj).stdout)
        self.assertTrue(rep["same_content"])
        self.assertIsNone(rep["id_map"])
        self.assertTrue(rep["problems"])


if __name__ == "__main__":
    unittest.main()
