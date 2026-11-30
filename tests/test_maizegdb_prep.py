"""Synthetic tests for the standalone MaizeGDB workbook and manifest builder."""

import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree as ET
from zipfile import ZipFile


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "maizegdb_prep.py"
NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
REL = "http://schemas.openxmlformats.org/package/2006/relationships"
FIELDS = {
    "BioProject": (3, "*project_title"),
    "BioSample": (3, "*sample_name"),
    "WGS": (3, "^*assembly_name"),
    "Chromosomes": (2, "*assembly_name"),
    "Assembly_stats": (4, "^*assembly_name"),
    "Annotation": (3, "*annotation_name"),
}


def workbook(path):
    sheets = []
    rels = []
    with ZipFile(path, "w") as out:
        for i, (name, (header, field)) in enumerate(FIELDS.items(), 1):
            sheets.append(f'<sheet name="{name}" sheetId="{i}" r:id="rId{i}"/>')
            rels.append(f'<Relationship Id="rId{i}" Target="worksheets/example{i}.xml"/>')
            out.writestr(f"xl/worksheets/example{i}.xml", f"""
                <worksheet xmlns="{NS}">
                  <dimension ref="A1:C{header+2}"/>
                  <sheetData>
                    <row r="{header}"><c r="C{header}" s="1" t="inlineStr"><is><t>Example</t></is></c></row>
                    <row r="{header+1}"><c r="B{header+1}" t="inlineStr"><is><t>Field Name</t></is></c></row>
                    <row r="{header+2}"><c r="B{header+2}" t="s"><v>{i-1}</v></c></row>
                  </sheetData>
                </worksheet>
            """)
        out.writestr("xl/sharedStrings.xml", f'<sst xmlns="{NS}">' +
                     "".join(f"<si><t>{field}</t></si>" for _, field in FIELDS.values()) + "</sst>")
        out.writestr("xl/workbook.xml", f'<workbook xmlns="{NS}" xmlns:r="{R}"><sheets>' +
                     "".join(sheets) + "</sheets></workbook>")
        out.writestr("xl/_rels/workbook.xml.rels", f'<Relationships xmlns="{REL}">' +
                     "".join(rels) + "</Relationships>")
        out.writestr("xl/comments1.xml", "<example>keep worksheet notes intact</example>")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class MaizeGDBPrepTest(unittest.TestCase):
    def setUp(self):
        scratch = TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        workbook(self.root / "template.xlsx")
        self.fasta = self.root / "a.fa"
        self.fasta.write_text(">scaffold:1\nACGT\n")
        self.fai = self.root / "a.fa.fai"
        self.fai.write_text("scaffold:1\t4\t12\t4\t5\n")
        self.gff = self.root / "genes.gff3"
        self.gff.write_text("##gff-version 3\n##sequence-region scaffold%3A1 1 4\n"
                            "scaffold%3A1\tOtherSource\tgene\t1\t4\t.\t+\t.\tID=g1\n")
        self.config = {
            "schema": "maizegdb-prep/1",
            "metadata": {"WGS": [{"assembly_name": "Assembly test A"}], "BioProject": [{}]},
            "assets": [
                {"id": "scaffolds", "assembly": "Assembly test A", "role": "assembly_fasta",
                 "path": self.fasta.name, "delivery_path": "payload/genome.fa", "sha256": sha(self.fasta),
                 "fai": {"path": self.fai.name, "sha256": sha(self.fai)}},
                {"id": "models", "assembly": "Assembly test A", "role": "gff3",
                 "path": self.gff.name, "delivery_path": "payload/genes.gff3", "sha256": sha(self.gff),
                 "coordinate_fasta": "scaffolds"},
            ],
        }

    def invoke(self, output="review", flags=(), template="template.xlsx"):
        path = self.root / "manifest.json"
        path.write_text(json.dumps(self.config))
        return subprocess.run(
            [sys.executable, "-B", str(SCRIPT), "--manifest", path.name, "--template", template,
             "--output", output, *flags],
            cwd=self.root, capture_output=True, text=True,
        )

    def test_prepare_and_verify_workbook_and_delivery(self):
        result = self.invoke()
        self.assertEqual(result.returncode, 0, result.stderr)
        review = self.root / "review"
        with ZipFile(review / "Genome_metadata.xlsx") as saved:
            with ZipFile(self.root / "template.xlsx") as source:
                self.assertEqual(saved.read("xl/comments1.xml"), source.read("xl/comments1.xml"))
            xml = ET.fromstring(saved.read("xl/worksheets/example3.xml"))
            self.assertEqual(xml.findtext(f".//{{{NS}}}c[@r='C5']/{{{NS}}}is/{{{NS}}}t"), "Assembly test A")
        with (review / "DELIVERY.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([r["id"] for r in rows], ["scaffolds", "models", "metadata_workbook"])
        receipt = json.loads((review / "VALIDATED.json").read_text())
        self.assertEqual(receipt["gff3_pairs"][0]["features"], 1)
        self.assertEqual(receipt["assemblies"]["scaffolds"]["bp"], 4)
        self.assertEqual(receipt["payload_checksum_basis"], "expected hashes supplied by manifest")
        self.assertIn("BioProject\t1\tproject_title\t*", (review / "MISSING_METADATA.tsv").read_text())
        self.assertFalse((review / "payload").exists())
        self.assertNotEqual(self.invoke().returncode, 0)

    def test_wrong_coordinate_index_is_rejected(self):
        self.gff.write_text("scaffold:1\tsrc\tgene\t1\t5\t.\t+\t.\tID=g1\n")
        result = self.invoke()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("outside the paired FASTA index", result.stderr)
        self.assertFalse((self.root / "review").exists())

    def test_pinned_receipt_and_explicit_rehash(self):
        self.fasta.chmod(0o444)
        self.gff.chmod(0o444)
        pair = self.root / "pair.json"
        evidence = {
            "schema": "maizegdb-prep/pair-check/1", "state": "validated", "features": 1,
            "fasta_sha256": sha(self.fasta), "fai_sha256": sha(self.fai), "gff3_sha256": sha(self.gff),
        }
        pair.write_text(json.dumps(evidence))
        self.config["assets"][1]["pair_receipt"] = {"path": pair.name, "sha256": sha(pair)}
        result = self.invoke()
        self.assertEqual(result.returncode, 0, result.stderr)
        receipt = json.loads((self.root / "review/VALIDATED.json").read_text())
        self.assertEqual(receipt["gff3_pairs"][0]["basis"], "pinned pair receipt")
        evidence["fasta_sha256"] = "0" * 64
        pair.write_text(json.dumps(evidence))
        self.config["assets"][1]["pair_receipt"]["sha256"] = sha(pair)
        result = self.invoke("stale_receipt")
        self.assertIn("does not validate these exact inputs", result.stderr)
        self.fasta.chmod(0o644)
        self.fasta.write_text(">scaffold:1\nTTTT\n")
        result = self.invoke("changed_fasta", ("--rehash",))
        self.assertIn("File checksum mismatch", result.stderr)

    def test_metadata_links_and_stale_sequence_region(self):
        self.config["metadata"]["BioSample"] = [{"sample_name": "SAMPLE_A"}]
        self.config["metadata"]["WGS"][0]["sample_name"] = "SAMPLE_B"
        result = self.invoke()
        self.assertIn("no matching BioSample", result.stderr)
        self.config["metadata"]["WGS"][0].pop("sample_name")
        with self.gff.open("a") as stream:
            stream.write("##sequence-region absent 1 2\n")
        result = self.invoke()
        self.assertIn("absent coordinates outside", result.stderr)

    def test_missing_wgs_metadata_is_a_clear_error(self):
        del self.config["metadata"]["WGS"]
        result = self.invoke()
        self.assertEqual(result.returncode, 1)
        self.assertIn("metadata.WGS must list one entry per assembly", result.stderr)
        self.assertFalse((self.root / "review").exists())

    def test_failed_workbook_leaves_marker_not_validation(self):
        (self.root / "broken.xlsx").write_bytes(b"not a zip")
        result = self.invoke(template="broken.xlsx")
        self.assertEqual(result.returncode, 1)
        self.assertTrue((self.root / "review" / "FAILED").exists())
        self.assertFalse((self.root / "review" / "VALIDATED.json").exists())


if __name__ == "__main__":
    unittest.main()
