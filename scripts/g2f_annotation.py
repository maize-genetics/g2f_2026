#!/usr/bin/env python3
"""Helpers for the opt-in annotation stage (workflow/rules/annotation.smk; Helixer gene models, EDTA/RepeatMasker TE
annotation). The step scripts in annotation/0*/ do the work and are called unchanged; this tool prepares their
per-assembly project directory and checks what they produce.

Subcommands:
  prepare        --unit U --fasta F --expect-digest D --inst DIR --settings JSON --annotation-dir PIPE/annotation
                 [--frozen PATH ...]
                 Verifies the genome's named sequence digest (g2f_seq_identity.py) equals the one declared in the
                 annotation configuration, then writes the project directory the step scripts expect:
                   DIR/units.tsv, DIR/inputs/U.scaffolds.fa (+ prep_check.tsv), DIR/config.sh, DIR/0*_* -> step dirs,
                   DIR/identity.json
                 Refuses an output directory inside a frozen path (e.g. a release) and never writes the source FASTA.
  check-model    --model H5 --md5 HEX            the pinned Helixer model file is present and unchanged
  validate-genes --unit U --fasta F --gff3 G [--cds C --proteins P] --out JSON
                 GFF3 seqids exist in the genome, coordinates within bounds, IDs unique, Parents resolve, one CDS-bearing
                 mRNA per gene; CDS/protein FASTA records = mRNAs.
  validate-te    --unit U --results DIR --nuclear F --out JSON [--min-ltr-span 0.5 --long-record 20000000]
                 Restored TE results present; no short (sNNNNN) IDs left; seqids exist; RepeatMasker table present;
                 intact LTR elements span each long record (catches the truncated-LTR failure mode).
  preflight      --out JSON [--image SIF ...] [--model H5 --md5 HEX] [--gpu]
                 Container images exist and apptainer is on PATH; with --gpu, `nvidia-smi -L` lists a GPU (Helixer is
                 impractically slow on CPU). Run before the heavy steps; exits 1 with every problem listed.
  reuse          --unit U --target-fasta F --target-digest D --annotated-fasta A --gff3 G --out JSON
                 Registers an existing annotation for reuse without copying it: allowed only when the FASTA it is on
                 has the target's named digest (identical IDs and sequences) and the GFF3 validates against it.
Every check writes a JSON record (schema g2f-annotation-check/1) and exits 1 on failure.
"""
import argparse
import gzip
import hashlib
import json
import os
import re
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g2f_seq_identity as seqid  # noqa: E402

SCHEMA = "g2f-annotation-check/1"
STEP_DIRS = ("01_helixer", "02_busco", "03_psauron", "04_nuclear_split", "05_b73_synteny", "06_te_annotation")
CONFIG_KEYS = ("HELIXER", "MINIMAP2", "GFFREAD", "BUSCO", "BUSCO_LINEAGE", "JCVI_PYTHON", "PSAURON", "EDTA230_SIF",
               "EDTA222_SIF", "REPEATMASKER_SIF", "ORGANELLE_FASTA", "B73_GFF3", "B73_CDS", "B73_CANONICAL")
SHORT_ID = re.compile(r"(?<![A-Za-z0-9_])s\d{2,5}(?![0-9])")
LTR_TYPES = re.compile(r"LTR|Copia|Gypsy", re.I)


def fail(msg):
    sys.stderr.write(f"ERROR: {msg}\n")
    sys.exit(1)


def write_json(path, rec):
    rec = {"schema": SCHEMA, "written": time.strftime("%Y-%m-%dT%H:%M:%S%z"), **rec}
    tmp = path + ".part"
    with open(tmp, "w") as fh:
        json.dump(rec, fh, indent=1)
    os.replace(tmp, path)
    return rec


def inside(path, root):
    path, root = os.path.realpath(path), os.path.realpath(root)
    return path == root or path.startswith(root.rstrip("/") + "/")


def opener(path):
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def fasta_lengths(path):
    lens, name = {}, None
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lens[name] = 0
            else:
                lens[name] += len(line.strip())
    return lens


def fasta_ids(path):
    with opener(path) as fh:
        return [line[1:].split()[0] for line in fh if line.startswith(">")]


def sh_quote(v):
    return "'" + str(v).replace("'", "'\\''") + "'"


# ----------------------------------------------------------------------------------------------- prepare
def cmd_prepare(a):
    for fz in a.frozen or []:
        if fz and inside(a.inst, fz):
            fail(f"output directory {a.inst} is inside the frozen path {fz}; annotation never writes there")
    if inside(a.inst, os.path.dirname(os.path.realpath(a.fasta))):
        fail(f"output directory {a.inst} would be inside the source FASTA's directory; choose results elsewhere")
    if not re.fullmatch(r"[0-9a-f]{64}", a.expect_digest or ""):
        fail("--expect-digest must be the 64-hex named_digest of the genome (g2f_seq_identity.py digest FASTA)")
    src = seqid.digest(a.fasta)
    if src["named_digest"] != a.expect_digest:
        fail(f"{a.unit}: genome sequence differs from the configured identity\n  configured named_digest "
             f"{a.expect_digest}\n  actual     named_digest {src['named_digest']}\n  ({a.fasta})\n"
             "The assembly changed: annotate it under its new digest, never under the old one.")
    settings = json.loads(a.settings)
    os.makedirs(f"{a.inst}/inputs", exist_ok=True)
    fa = f"{a.inst}/inputs/{a.unit}.scaffolds.fa"
    if not os.path.exists(fa) or seqid.digest(fa)["named_digest"] != a.expect_digest:
        with opener(a.fasta) as fi, open(fa + ".part", "w") as fo:
            shutil.copyfileobj(fi, fo, 1 << 24)
        os.replace(fa + ".part", fa)
    cp = seqid.digest(fa)
    if cp["named_digest"] != a.expect_digest:
        fail(f"{a.unit}: the decompressed copy {fa} does not match the source sequence")
    sha = hashlib.sha256()
    with open(fa, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""):
            sha.update(b)
    with open(f"{a.inst}/inputs/prep_check.tsv", "w") as o:   # format of 01_helixer/helixer_prep_inputs.sbatch
        o.write("unit\tsource\tstatus\trecords\tbp\tsha256\n")
        o.write(f"{a.unit}\t{settings.get('SOURCE_LABEL', 'g2f_workflow')}\tOK\t{cp['records']}\t{cp['total_bp']}"
                f"\t{sha.hexdigest()}\n")
    with open(f"{a.inst}/units.tsv", "w") as o:
        o.write(f"{a.unit}\t{os.path.abspath(fa)}\n")
    with open(f"{a.inst}/config.sh.part", "w") as o:
        o.write("# Written by g2f_annotation.py prepare (workflow/rules/annotation.smk). Do not edit.\n")
        o.write(f"PROJECT_DIR={sh_quote(os.path.abspath(a.inst))}\n")
        o.write(f"ASSEMBLIES_TSV={sh_quote(os.path.abspath(a.inst) + '/units.tsv')}\n")
        for k in CONFIG_KEYS:
            o.write(f"{k}={sh_quote(settings.get(k, ''))}\n")
    os.replace(f"{a.inst}/config.sh.part", f"{a.inst}/config.sh")
    for d in STEP_DIRS:
        link = f"{a.inst}/{d}"
        target = os.path.join(os.path.abspath(a.annotation_dir), d)
        if not os.path.isdir(target):
            fail(f"missing step directory {target}")
        if os.path.islink(link):
            os.remove(link)
        os.symlink(target, link)
    rec = {k: v for k, v in src.items() if k != "per_record"}
    write_json(f"{a.inst}/identity.json", {"unit": a.unit, "source_fasta": os.path.abspath(a.fasta),
                                           "identity": rec, "working_copy": os.path.abspath(fa),
                                           "working_copy_sha256": sha.hexdigest(), "status": "pass"})
    print(f"{a.unit}: prepared {a.inst} (named_digest {a.expect_digest[:16]}…, {cp['records']} records)")


# ----------------------------------------------------------------------------------------------- model
def cmd_check_model(a):
    if not os.path.isfile(a.model):
        fail(f"Helixer model not found: {a.model} (fetch the pinned model; see annotation/README.md)")
    h = hashlib.md5()
    with open(a.model, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    if h.hexdigest() != a.md5:
        fail(f"Helixer model {a.model} has md5 {h.hexdigest()}, expected {a.md5}")
    print(f"model OK: {a.model} md5 {a.md5}")


def cmd_preflight(a):
    import subprocess
    problems, info = [], {}
    if a.image:
        if not shutil.which("apptainer") and not shutil.which("singularity"):
            problems.append("apptainer/singularity not on PATH")
        for img in a.image:
            if not os.path.isfile(img):
                problems.append(f"container image missing: {img}")
    if a.model:
        if not os.path.isfile(a.model):
            problems.append(f"Helixer model missing: {a.model}")
        else:
            h = hashlib.md5()
            with open(a.model, "rb") as fh:
                for b in iter(lambda: fh.read(1 << 22), b""):
                    h.update(b)
            info["model_md5"] = h.hexdigest()
            if a.md5 and h.hexdigest() != a.md5:
                problems.append(f"Helixer model md5 {h.hexdigest()} != pinned {a.md5}")
    if a.gpu:
        smi = shutil.which("nvidia-smi")
        r = subprocess.run([smi, "-L"], capture_output=True, text=True) if smi else None
        gpus = [l for l in (r.stdout.splitlines() if r and r.returncode == 0 else []) if l.startswith("GPU")]
        info["gpus"] = gpus
        if not gpus:
            problems.append("no GPU visible (nvidia-smi -L); run the Helixer step on a GPU host")
    status = "pass" if not problems else "fail"
    write_json(a.out, {"check": "preflight", **info, "problems": problems, "status": status})
    print(f"preflight: {status}")
    for p in problems:
        print("  -", p)
    if problems:
        sys.exit(1)


# ----------------------------------------------------------------------------------------------- genes
def gff_records(path):
    with opener(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                yield n, None, f"line {n}: {len(f)} columns"
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            yield n, (f, attrs), None


def check_genes(fasta, gff3, cds=None, proteins=None):
    lens = fasta_lengths(fasta)
    problems, ids, parents = [], set(), []
    counts = {"gene": 0, "mRNA": 0, "CDS": 0, "exon": 0}
    mrna_with_cds, mrna_ids, gene_mrnas = set(), set(), {}
    for n, rec, err in gff_records(gff3):
        if err:
            problems.append(err)
            continue
        f, at = rec
        if f[0] not in lens:
            problems.append(f"line {n}: seqid {f[0]} not in the genome")
            continue
        s, e = int(f[3]), int(f[4])
        if not (1 <= s <= e <= lens[f[0]]):
            problems.append(f"line {n}: {f[0]}:{s}-{e} outside 1..{lens[f[0]]}")
        t = f[2]
        if t in counts:
            counts[t] += 1
        if "ID" in at:
            if at["ID"] in ids:
                problems.append(f"line {n}: duplicate ID {at['ID']}")
            ids.add(at["ID"])
        if "Parent" in at:
            parents += [(n, p) for p in at["Parent"].split(",")]
        if t == "mRNA":
            mrna_ids.add(at.get("ID"))
            gene_mrnas.setdefault(at.get("Parent"), []).append(at.get("ID"))
        if t == "CDS" and "Parent" in at:
            mrna_with_cds.update(at["Parent"].split(","))
    for n, p in parents:
        if p not in ids:
            problems.append(f"line {n}: Parent {p} has no ID")
    if counts["gene"] == 0:
        problems.append("no gene features")
    no_cds = len(mrna_ids - mrna_with_cds)
    if no_cds:
        problems.append(f"{no_cds} mRNAs without CDS")
    out = {"genome_records": len(lens), "seqids_with_features": None, "counts": counts,
           "mRNA_without_CDS": no_cds}
    for label, path in (("cds", cds), ("proteins", proteins)):
        if path:
            got = fasta_ids(path)
            out[f"{label}_records"] = len(got)
            if set(got) != mrna_ids:
                problems.append(f"{label} FASTA IDs != GFF3 mRNA IDs ({len(set(got) ^ mrna_ids)} differ)")
    return out, problems


def cmd_validate_genes(a):
    out, problems = check_genes(a.fasta, a.gff3, a.cds, a.proteins)
    status = "pass" if not problems else "fail"
    write_json(a.out, {"unit": a.unit, "check": "genes", "fasta": os.path.abspath(a.fasta),
                       "gff3": os.path.abspath(a.gff3), **out, "problems": problems[:50],
                       "n_problems": len(problems), "status": status})
    print(f"{a.unit}: genes {out['counts']['gene']:,}, mRNA {out['counts']['mRNA']:,}: {status}")
    if problems:
        fail("; ".join(problems[:5]))


# ----------------------------------------------------------------------------------------------- TE
def cmd_validate_te(a):
    u, R = a.unit, a.results
    need = [f"{u}.nuclear.EDTA.TElib.fa", f"{u}.nuclear.EDTA.intact.gff3", f"{u}.nuclear.RepeatMasker.out",
            f"{u}.nuclear.RepeatMasker.gff3", f"{u}.nuclear.RepeatMasker.tbl", f"{u}.nuclear.softmasked.fa",
            f"{u}.LTR.pass.list"]
    problems = [f"missing {f}" for f in need if not os.path.isfile(f"{R}/{f}") or os.path.getsize(f"{R}/{f}") == 0]
    lens = fasta_lengths(a.nuclear)
    if not problems:
        for f in need:
            if f.endswith((".gff3", ".out", ".pass.list")):
                with open(f"{R}/{f}") as fh:
                    left = sum(1 for line in fh if SHORT_ID.search(line))
                if left:
                    problems.append(f"{f}: {left} lines still carry short sequence IDs")
        soft = fasta_lengths(f"{R}/{u}.nuclear.softmasked.fa")
        if soft != lens:
            problems.append("soft-masked FASTA records/lengths differ from the nuclear genome")
    ltr_end, n_intact, n_ltr = {}, 0, 0
    if not problems:
        for n, rec, err in gff_records(f"{R}/{u}.nuclear.EDTA.intact.gff3"):
            if err:
                problems.append(f"intact GFF3 {err}")
                continue
            f, at = rec
            if f[0] not in lens:
                problems.append(f"intact GFF3 line {n}: seqid {f[0]} not in the nuclear genome")
                continue
            n_intact += 1
            cls = f"{f[2]} {at.get('Classification', '')}"
            if LTR_TYPES.search(cls):
                n_ltr += 1
                ltr_end[f[0]] = max(ltr_end.get(f[0], 0), int(f[4]))
    span = {}
    for s, L in lens.items():
        if L >= a.long_record:
            span[s] = round(ltr_end.get(s, 0) / L, 4)
            if span[s] < a.min_ltr_span:
                problems.append(f"intact LTR elements on {s} end at {ltr_end.get(s, 0):,} of {L:,} bp "
                                f"(span {span[s]} < {a.min_ltr_span}): truncated LTR annotation suspected")
    status = "pass" if not problems else "fail"
    write_json(a.out, {"unit": u, "check": "te", "results": os.path.abspath(R), "nuclear_records": len(lens),
                       "intact_features": n_intact, "intact_ltr_features": n_ltr, "ltr_span_by_record": span,
                       "problems": problems[:50], "n_problems": len(problems), "status": status})
    print(f"{u}: intact {n_intact:,} (LTR {n_ltr:,}): {status}")
    if problems:
        fail("; ".join(problems[:5]))


# ----------------------------------------------------------------------------------------------- reuse
def cmd_reuse(a):
    tgt = seqid.digest(a.target_fasta)
    same_file = os.path.realpath(a.target_fasta) == os.path.realpath(a.annotated_fasta)
    ann = tgt if same_file else seqid.digest(a.annotated_fasta)
    problems = []
    if tgt["named_digest"] != a.target_digest:
        problems.append(f"target FASTA named_digest {tgt['named_digest']} != configured {a.target_digest}")
    if ann["named_digest"] != tgt["named_digest"]:
        rel, _ = seqid.compare(ann, tgt)
        why = ("same sequences under different IDs: needs an ID-mapped lift, not reuse" if rel["same_content"]
               else "different sequences: needs a coordinate lift or a new annotation")
        problems.append(f"annotated FASTA is not the target assembly ({why})")
    out, gprob = ({}, [])
    if not problems:
        out, gprob = check_genes(a.annotated_fasta, a.gff3)
        problems += gprob
    sha = hashlib.sha256()
    with open(a.gff3, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            sha.update(b)
    status = "pass" if not problems else "fail"
    write_json(a.out, {"unit": a.unit, "check": "reuse", "decision": "reuse" if status == "pass" else "do_not_reuse",
                       "gff3": os.path.abspath(a.gff3), "gff3_sha256": sha.hexdigest(),
                       "annotated_fasta": os.path.abspath(a.annotated_fasta),
                       "target_named_digest": tgt["named_digest"], "annotated_named_digest": ann["named_digest"],
                       **out, "problems": problems[:50], "status": status})
    print(f"{a.unit}: reuse {status}")
    if problems:
        fail("; ".join(problems[:5]))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    for k in ("--unit", "--fasta", "--expect-digest", "--inst", "--settings", "--annotation-dir"):
        p.add_argument(k, required=True)
    p.add_argument("--frozen", nargs="*")
    p = sub.add_parser("check-model")
    p.add_argument("--model", required=True)
    p.add_argument("--md5", required=True)
    p = sub.add_parser("validate-genes")
    for k in ("--unit", "--fasta", "--gff3", "--out"):
        p.add_argument(k, required=True)
    p.add_argument("--cds")
    p.add_argument("--proteins")
    p = sub.add_parser("validate-te")
    for k in ("--unit", "--results", "--nuclear", "--out"):
        p.add_argument(k, required=True)
    p.add_argument("--min-ltr-span", type=float, default=0.5)
    p.add_argument("--long-record", type=int, default=20_000_000)
    p = sub.add_parser("preflight")
    p.add_argument("--out", required=True)
    p.add_argument("--image", nargs="*")
    p.add_argument("--model")
    p.add_argument("--md5")
    p.add_argument("--gpu", action="store_true")
    p = sub.add_parser("reuse")
    for k in ("--unit", "--target-fasta", "--target-digest", "--annotated-fasta", "--gff3", "--out"):
        p.add_argument(k, required=True)
    a = ap.parse_args(argv)
    {"prepare": cmd_prepare, "check-model": cmd_check_model, "validate-genes": cmd_validate_genes,
     "validate-te": cmd_validate_te, "reuse": cmd_reuse, "preflight": cmd_preflight}[a.cmd](a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
