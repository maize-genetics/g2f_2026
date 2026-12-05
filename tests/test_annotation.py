"""Annotation stage (workflow/rules/annotation.smk, scripts/g2f_annotation.py) on synthetic genomes.

Helixer, gffread, PSAURON, minimap2 and apptainer (EDTA, RepeatMasker, bedtools) are stubs (tests/stubs/annotation);
the annotation/0*/ step scripts are the real ones. These tests check plumbing, identity keying, reuse, validation,
resume and the frozen-path guard; tests/test_realtools.py style real-tool checks run only when the images are set.
"""
import glob
import gzip
import hashlib
import json
import os
import random
import subprocess
import sys
import unittest

import yaml


def put(path, data):
    with open(path, "wb" if isinstance(data, bytes) else "w") as fh:
        fh.write(data)


def load(path):
    with open(path) as fh:
        return json.load(fh)

import test_workflow as TW
from util import PIPELINE_DIR

STUBS = os.path.join(PIPELINE_DIR, "tests", "stubs", "annotation")
ANNOT = os.path.join(PIPELINE_DIR, "scripts", "g2f_annotation.py")
SEQID = os.path.join(PIPELINE_DIR, "scripts", "g2f_seq_identity.py")
ASSEMBLY_JOBS = {"hifiasm", "meryl_count", "busco", "merqury", "gfa_to_fasta", "assembly_stats"}


def genome(path, seed=7, mutate=False):
    rng = random.Random(seed)
    recs = [(f"chr{i:02d}", 1500) for i in range(1, 11)] + [("ctgA", 600), ("ctgB", 300)]
    text = ""
    for name, n in recs:
        s = "".join(rng.choice("ACGT") for _ in range(n))
        if mutate and name == "ctgA":
            s = ("A" if s[0] != "A" else "C") + s[1:]
        text += f">{name}\n" + "\n".join(s[k:k + 60] for k in range(0, n, 60)) + "\n"
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    return path


def digest(path):
    r = subprocess.run([sys.executable, SEQID, "digest", path], capture_output=True, text=True, check=True)
    return json.loads(r.stdout)["named_digest"]


@unittest.skipUnless(TW.have_snakemake(), "needs snakemake")
class Annotation(TW.WorkflowCase):
    def build_data(self):
        os.makedirs(f"{self.tmp}/data", exist_ok=True)       # no reads: annotation-only project

    def setUp(self):
        super().setUp()
        t = self.tmp
        os.makedirs(f"{t}/in", exist_ok=True)
        os.makedirs(f"{t}/images", exist_ok=True)
        os.makedirs(f"{t}/models", exist_ok=True)
        os.makedirs(f"{t}/releases", exist_ok=True)
        self.fa = genome(f"{t}/in/G1.scaffolds.fa.gz")
        for img in ("edta230.sif", "edta222.sif", "rm.sif"):
            put(f"{t}/images/{img}", "stub image")
        put(f"{t}/models/land_plant_v0.3_a_0080.h5", b"stub model")
        md5 = hashlib.md5(b"stub model").hexdigest()
        put(f"{t}/org.fa", ">NC_001666\nACGT\n>NC_007982\nACGT\n")
        with open(os.path.join(PIPELINE_DIR, "config", "annotation_science.yaml")) as fh:
            sci = yaml.safe_load(fh)
        sci["helixer"]["model_md5"] = md5
        sci["validation"]["te_long_record_bp"] = 1000      # exercise the LTR-span check on 1.5-kb chromosomes
        self.sci = sci
        self.write_yaml("annotation_science.yaml", sci)
        self.ann = {
            "science": f"{t}/annotation_science.yaml", "results_dir": f"{t}/results",
            "frozen_paths": [f"{t}/releases"],
            "tools": {"helixer": f"{STUBS}/helixer", "helixer_version_cmd": f"{STUBS}/helixer --version",
                      "helixer_models_dir": f"{t}/models", "gffread": f"{STUBS}/gffread",
                      "psauron": f"{STUBS}/psauron", "minimap2": f"{STUBS}/minimap2",
                      "edta230_sif": f"{t}/images/edta230.sif", "edta222_sif": f"{t}/images/edta222.sif",
                      "repeatmasker_sif": f"{t}/images/rm.sif", "organelle_fasta": f"{t}/org.fa"},
            "targets": {"G1": {"fasta": self.fa, "named_digest": digest(self.fa), "origin": "external"}}}
        self.write_ann()

    def write_ann(self, with_key=True):
        self.write_yaml("annotation.yaml", self.ann)
        if with_key:
            self.config["annotation"] = f"{self.tmp}/annotation.yaml"
        else:
            self.config.pop("annotation", None)
        self.write_yaml("config.yaml", self.config)

    def run_smk(self, *args, env=None):
        e = {"PATH": f"{STUBS}:{os.environ['PATH']}", **(env or {})}
        return self.smk(*args, env=e)

    def inst(self, unit="G1"):
        d = self.ann["targets"][unit]["named_digest"][:16]
        return f"{self.tmp}/results/{unit}/annotation/{d}/{self.sci['method_id']}"

    # ------------------------------------------------------------------ dry runs
    def test_assembly_targets_unchanged(self):
        for with_key in (False, True):
            self.write_ann(with_key)
            r = self.run_smk("-n", "all")
            self.assertEqual(r.returncode, 0, r.all)
            self.assertFalse({j for j in TW.jobs(r.all) if j.startswith("annotat")}, r.all)

    def test_annotation_only_dry_run(self):
        r = self.run_smk("-n", "annotate_all")
        self.assertEqual(r.returncode, 0, r.all)
        js = TW.jobs(r.all)
        for j in ("annotation_prepare", "annotation_helixer", "annotation_psauron", "annotation_nuclear_split",
                  "annotation_edta_raw", "annotation_edta_combine", "annotation_repeatmasker",
                  "annotation_validate_te", "annotation_validate_genes"):
            self.assertIn(j, js)
        self.assertFalse(js & ASSEMBLY_JOBS, js)

    def test_helixer_target_does_not_run_te(self):
        r = self.run_smk("-n", "annotate_helixer")
        self.assertEqual(r.returncode, 0, r.all)
        self.assertFalse({j for j in TW.jobs(r.all) if "edta" in j or "repeatmasker" in j})

    def test_frozen_results_dir_refused(self):
        self.ann["results_dir"] = f"{self.tmp}/releases/x"
        self.write_ann()
        r = self.run_smk("-n", "annotate_all")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("frozen", r.all)

    def test_missing_digest_refused(self):
        self.ann["targets"]["G1"]["named_digest"] = "abc"
        self.write_ann()
        r = self.run_smk("-n", "annotate_all")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("named_digest", r.all)

    # ------------------------------------------------------------------ execution with stubs
    def test_end_to_end_resume_and_identity(self):
        # interrupted run: Helixer fails, nothing downstream is produced, rerun resumes after prepare
        r = self.run_smk("annotate_all", env={"STUB_HELIXER_FAIL": "1"})
        self.assertNotEqual(r.returncode, 0)
        inst = self.inst()
        self.assertTrue(os.path.exists(f"{inst}/identity.json"))
        prep_mtime = os.path.getmtime(f"{inst}/inputs/G1.scaffolds.fa")
        self.assertFalse(glob.glob(f"{inst}/raw/G1/*.raw.gff3"))
        r = self.run_smk("annotate_all")
        self.assertEqual(r.returncode, 0, r.all)
        self.assertEqual(os.path.getmtime(f"{inst}/inputs/G1.scaffolds.fa"), prep_mtime)
        genes = load(f"{inst}/checks/G1.genes.validated.json")
        self.assertEqual(genes["status"], "pass")
        self.assertEqual(genes["counts"]["gene"], 11)          # 10 chromosomes + ctgA (ctgB < 400 bp)
        te = load(f"{inst}/checks/G1.te.validated.json")
        self.assertEqual(te["status"], "pass")
        self.assertEqual(te["nuclear_records"], 10)            # chromosomes only
        res = f"{inst}/te_annotation/runs/G1/results"
        self.assertIn("chr01", open(f"{res}/G1.nuclear.EDTA.intact.gff3").read())
        self.assertTrue(os.path.exists(f"{inst}/provenance/helixer.json"))
        prov = load(f"{inst}/provenance/helixer.json")
        self.assertIn("0.3.3", json.dumps(prov))
        self.assertIn("--model-filepath", open(f"{inst}/config.sh").read())
        self.assertEqual(load(f"{inst}/method.json")["method_id"], self.sci["method_id"])
        # nothing more to do
        r = self.run_smk("-n", "annotate_all")
        self.assertIn("Nothing to be done", r.all)

        # changed science under the same method_id is refused
        self.sci["te"]["sensitive"] = 0
        self.write_yaml("annotation_science.yaml", self.sci)
        r = self.run_smk("-n", "annotate_all")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("new method_id", r.all)

    def test_changed_genome_is_refused_then_rekeyed(self):
        genome(self.fa, mutate=True)                          # one base changed, digest in config is stale
        r = self.run_smk("annotate_helixer")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("differs from the configured identity", r.all)
        old = self.inst()
        self.ann["targets"]["G1"]["named_digest"] = digest(self.fa)
        self.write_ann()
        self.assertNotEqual(self.inst(), old)                 # new identity -> new directory, no stale reuse
        r = self.run_smk("-n", "annotate_helixer")
        self.assertEqual(r.returncode, 0, r.all)
        self.assertIn("annotation_helixer", TW.jobs(r.all))

    def test_truncated_ltr_annotation_fails_validation(self):
        r = self.run_smk("annotate_edta", env={"STUB_TRUNCATE_LTR": "1"})
        self.assertNotEqual(r.returncode, 0)
        rec = load(f"{self.inst()}/checks/G1.te.report.json")
        self.assertFalse(os.path.exists(f"{self.inst()}/checks/G1.te.validated.json"))
        self.assertEqual(rec["status"], "fail")
        self.assertIn("truncated LTR", " ".join(rec["problems"]))

    def test_model_md5_mismatch_stops_helixer(self):
        put(f"{self.tmp}/models/land_plant_v0.3_a_0080.h5", b"other model")
        r = self.run_smk("annotate_helixer")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("md5", r.all)
        self.assertFalse(glob.glob(f"{self.inst()}/raw/G1/*.raw.gff3"))

    def test_reuse_registers_identical_assembly_without_running(self):
        r = self.run_smk("annotate_helixer")
        self.assertEqual(r.returncode, 0, r.all)
        gff = f"{self.inst()}/raw/G1/G1.scaffolds.helixer.raw.gff3"
        # a second target: the same sequence in another file, reusing G1's gene models
        fa2 = genome(f"{self.tmp}/in/G2.fa.gz")
        self.ann["targets"]["G2"] = {"fasta": fa2, "named_digest": digest(fa2),
                                     "reuse": {"gff3": gff, "annotated_fasta": self.fa}}
        self.write_ann()
        r = self.run_smk("annotate_helixer")
        self.assertEqual(r.returncode, 0, r.all)
        self.assertNotIn("annotation_helixer", TW.jobs(r.all))      # G2 is registered, not annotated
        rec = load(glob.glob(f"{self.tmp}/results/G2/annotation/*/*/reuse/G2.reuse.validated.json")[0])
        self.assertEqual(rec["decision"], "reuse")
        self.assertFalse(glob.glob(f"{self.tmp}/results/G2/annotation/*/*/raw"))

    def test_reuse_with_te_runs_edta_only(self):
        """EDTA on registered gene models: no Helixer or PSAURON job, full TE chain and checks, then a no-op rerun."""
        r = self.run_smk("annotate_helixer")
        self.assertEqual(r.returncode, 0, r.all)
        scored = f"{self.inst()}/raw/G1/G1.scaffolds.helixer.psauron.gff3"
        fa2 = genome(f"{self.tmp}/in/G2.fa.gz")
        self.ann["targets"] = {"G2": {"fasta": fa2, "named_digest": digest(fa2),
                                      "reuse": {"gff3": scored, "annotated_fasta": self.fa, "te": True}}}
        self.write_ann()
        r = self.run_smk("-n", "annotate_edta")
        self.assertEqual(r.returncode, 0, r.all)
        js = TW.jobs(r.all)
        self.assertFalse(js & {"annotation_helixer", "annotation_psauron"}, js)
        for j in ("annotation_reuse", "annotation_reuse_genes_raw", "annotation_reuse_genes_scored",
                  "annotation_extract", "annotation_validate_genes", "annotation_nuclear_split",
                  "annotation_edta_combine", "annotation_validate_te"):
            self.assertIn(j, js)
        r = self.run_smk("annotate_edta")
        self.assertEqual(r.returncode, 0, r.all)
        self.assertTrue(glob.glob(f"{self.tmp}/results/G2/annotation/*/*/checks/G2.te.validated.json"))
        r = self.run_smk("-n", "annotate_edta")
        self.assertEqual(r.returncode, 0, r.all)
        self.assertFalse(TW.jobs(r.all), r.all)                      # nothing to redo
        r = self.run_smk("-n", "annotate_helixer")                    # gene target = the registration only
        self.assertFalse(TW.jobs(r.all), r.all)

    def test_reuse_without_scores_cannot_feed_te(self):
        r = self.run_smk("annotate_helixer")
        raw = f"{self.inst()}/raw/G1/G1.scaffolds.helixer.raw.gff3"
        fa2 = genome(f"{self.tmp}/in/G2.fa.gz")
        self.ann["targets"] = {"G2": {"fasta": fa2, "named_digest": digest(fa2),
                                      "reuse": {"gff3": raw, "annotated_fasta": self.fa, "te": True}}}
        self.write_ann()
        r = self.run_smk("annotate_edta")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("no PSAURON scores", r.all)


class ReuseCli(unittest.TestCase):
    """Reuse is refused for renamed or changed sequence."""
    def setUp(self):
        import tempfile
        self.d = tempfile.mkdtemp()
        self.fa = genome(f"{self.d}/a.fa.gz")
        self.gff = f"{self.d}/a.gff3"
        put(self.gff, "##gff-version 3\nchr01\tH\tgene\t1\t300\t.\t+\t.\tID=g1\n"
                                  "chr01\tH\tmRNA\t1\t300\t.\t+\t.\tID=t1;Parent=g1\n"
                                  "chr01\tH\tCDS\t1\t300\t.\t+\t0\tID=c1;Parent=t1\n")

    def run_reuse(self, target):
        return subprocess.run([sys.executable, ANNOT, "reuse", "--unit", "U", "--target-fasta", target,
                               "--target-digest", digest(target), "--annotated-fasta", self.fa, "--gff3", self.gff,
                               "--out", f"{self.d}/r.json"], capture_output=True, text=True)

    def test_identical(self):
        self.assertEqual(self.run_reuse(genome(f"{self.d}/b.fa.gz")).returncode, 0)

    def test_changed_sequence(self):
        r = self.run_reuse(genome(f"{self.d}/c.fa.gz", mutate=True))
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("different sequences", r.stderr)

    def test_renamed(self):
        with gzip.open(self.fa, "rt") as fh:
            text = fh.read().replace(">chr", ">X_chr")
        p = f"{self.d}/d.fa.gz"
        with gzip.open(p, "wt") as fh:
            fh.write(text)
        r = self.run_reuse(p)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("different IDs", r.stderr)


if __name__ == "__main__":
    unittest.main()


class TeShortIds(unittest.TestCase):
    """te_prep_inputs.py names (BLAST+ 50-character limit inside LTR_retriever) and te_restore_ids.py round trip."""
    PREP = os.path.join(PIPELINE_DIR, "annotation", "06_te_annotation", "te_prep_inputs.py")
    RESTORE = os.path.join(PIPELINE_DIR, "annotation", "06_te_annotation", "te_restore_ids.py")

    def prep(self, recs):
        import tempfile
        d = tempfile.mkdtemp(prefix="teids_")
        os.makedirs(f"{d}/nuclear_genome/U")
        put(f"{d}/units.tsv", "U\n")
        put(f"{d}/nuclear_genome/U/U.nuclear.fa", "".join(f">{n} desc\n{'A' * L}\n" for n, L in recs))
        r = subprocess.run([sys.executable, self.PREP, "--project", d], capture_output=True, text=True)
        return d, r

    def test_ids_are_short_and_candidate_names_fit(self):
        sys.path.insert(0, os.path.dirname(self.PREP))
        import te_prep_inputs as T
        d, r = self.prep([(f"chr{i:02d}", 50) for i in range(1, 11)])
        self.assertEqual(r.returncode, 0, r.stderr)
        ids = [l[1:].strip() for l in open(f"{d}/te_annotation/inputs/U.nuclear.fa") if l.startswith(">")]
        self.assertEqual(ids, [f"s{i:02d}" for i in range(1, 11)])
        # worst case for a 999,999,999 bp chromosome stays within the BLAST+ limit
        self.assertLessEqual(T.blast_id_length(3, 999_999_999), 50)
        # the former 6-character names exceed it from 10 Mb on: the defect this scheme fixes
        self.assertEqual(T.blast_id_length(6, 9_999_999), 47)
        self.assertGreater(T.blast_id_length(6, 10_000_000), 50)

    def test_too_many_records_for_long_chromosomes_refused(self):
        sys.path.insert(0, os.path.dirname(self.PREP))
        import te_prep_inputs as T
        self.assertGreater(T.blast_id_length(4, 123_456_789), 50)  # 100+ records need s001: refused

    def test_restore_round_trip(self):
        d, r = self.prep([(f"chr{i:02d}", 50) for i in range(1, 12)])
        self.assertEqual(r.returncode, 0, r.stderr)
        import re as _re
        sys.path.insert(0, os.path.dirname(self.RESTORE))
        import te_restore_ids as R
        idmap = dict(l.split("\t")[:2] for l in list(open(f"{d}/te_annotation/inputs/U.nuclear.idmap.tsv"))[1:])
        line = "s03\tEDTA\trepeat_region\t1\t9\t.\t+\t.\tID=r1;Name=s03:1..9;x=s11|s03:2..8;TE_s01x;fam_s02\n"
        out = R.ID.sub(lambda m: idmap.get(m.group(0), m.group(0)), line)
        self.assertEqual(out, "chr03\tEDTA\trepeat_region\t1\t9\t.\t+\t.\tID=r1;Name=chr03:1..9;x=chr11|chr03:2..8;"
                              "TE_s01x;fam_s02\n")
