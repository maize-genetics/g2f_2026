# Optional annotation stage: Helixer gene models and EDTA/RepeatMasker TE annotation of validated genome FASTAs.
#
# Opt-in. Nothing here runs unless the top-level configuration names an annotation configuration
# (`annotation: config/local/annotation.yaml`; template config/annotation.example.yaml) AND one of the targets
# below is requested; `all`, `per_sample` and the other assembly targets are unchanged.
#
#   snakemake --profile profiles/local annotate_helixer      gene models (+ CDS/proteins, PSAURON) and their checks
#   snakemake --profile profiles/local annotate_edta         TE annotation (needs the gene models: EDTA --cds)
#   snakemake --profile profiles/local annotate_all          both, plus the optional steps switched on
#
# Inputs are genome FASTAs declared in the annotation configuration together with their sequence identity
# (named_digest, scripts/g2f_seq_identity.py). Any FASTA can be annotated: an external one, or a selected and
# validated workflow candidate (optionally gated by its validation marker). Results are keyed by that identity and
# by the scientific method (config/annotation_science.yaml):
#     <results>/<UNIT>/annotation/<named_digest[:16]>/<method_id>/
# so a changed assembly or method can never pick up stale annotation. A target with a `reuse:` block registers an
# existing annotation instead of running anything (allowed only for an identical assembly).
# The work is done by the step scripts in annotation/0*/ (also usable on their own with Slurm), called unchanged
# with a generated per-assembly config.sh.
import hashlib as _hl

import yaml as _yaml

ANN_TARGETS, ANN_SCI, ANN_SET, ANN_OPT, ANN_FROZEN = {}, {}, {}, {}, []
ANN_RES = RES
ANN_DIR = os.path.join(PIPELINE_DIR, "annotation")
ANN_TOOL = f"{shlex.quote(PY)} {shlex.quote(os.path.join(PIPELINE_DIR, 'scripts', 'g2f_annotation.py'))}"


def _ann_path(p, base=PIPELINE_DIR):
    return p if (not p or os.path.isabs(p)) else os.path.normpath(os.path.join(base, p))


_ann_cfg_file = config.get("annotation")
if _ann_cfg_file:
    _ann_cfg_file = _ann_path(_ann_cfg_file)
    with open(_ann_cfg_file) as _fh:
        _ac = _yaml.safe_load(_fh) or {}
    with open(_ann_path(_ac.get("science", "config/annotation_science.yaml"))) as _fh:
        ANN_SCI = _yaml.safe_load(_fh)
    ANN_SCI_FP = _hl.sha256(json.dumps(ANN_SCI, sort_keys=True).encode()).hexdigest()[:12]
    ANN_RES = _ann_path(_ac.get("results_dir")) or RES
    ANN_FROZEN = [_ann_path(p) for p in (_ac.get("frozen_paths") or [])] + list(CFG["legacy_dirs"])
    ANN_OPT = {"busco": False, "b73_synteny": False, "lai": False, **(_ac.get("optional_steps") or {})}
    _t = _ac.get("tools") or {}
    _models = _ann_path(_t.get("helixer_models_dir", ""))
    ANN_MODEL = os.path.join(_models, ANN_SCI["helixer"]["model_file"]) if _models else ""
    ANN_SET = {
        "HELIXER": (f"{_t.get('helixer', 'Helixer.py')} --model-filepath {ANN_MODEL} "
                    f"--subsequence-length {ANN_SCI['helixer']['subsequence_length']}"),
        "MINIMAP2": _t.get("minimap2", "minimap2"), "GFFREAD": _t.get("gffread", "gffread"),
        "PSAURON": _t.get("psauron", "psauron"), "BUSCO": _t.get("busco", "busco"),
        "BUSCO_LINEAGE": _ann_path(_t.get("busco_lineage", "")), "JCVI_PYTHON": _t.get("jcvi_python", ""),
        "EDTA230_SIF": _ann_path(_t.get("edta230_sif", "")), "EDTA222_SIF": _ann_path(_t.get("edta222_sif", "")),
        "REPEATMASKER_SIF": _ann_path(_t.get("repeatmasker_sif", "")),
        "ORGANELLE_FASTA": _ann_path(_t.get("organelle_fasta", "")),
        "B73_GFF3": _ann_path(_t.get("b73_gff3", "")), "B73_CDS": _ann_path(_t.get("b73_cds", "")),
        "B73_CANONICAL": _ann_path(_t.get("b73_canonical", "")),
    }
    ANN_VERSION = {k: _t.get(f"{k}_version_cmd") for k in ("helixer", "edta230", "edta222", "repeatmasker",
                                                            "psauron", "gffread", "minimap2")}
    for _u, _r in (_ac.get("targets") or {}).items():
        if not re.match(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$", str(_u)):
            raise WorkflowError(f"annotation target name {_u!r}: use letters, digits, '_', '.', '-'")
        if not re.fullmatch(r"[0-9a-f]{64}", str(_r.get("named_digest", ""))):
            raise WorkflowError(f"annotation target {_u}: named_digest must be the 64-hex value of "
                                f"`python3 scripts/g2f_seq_identity.py digest FASTA`")
        _r = dict(_r, fasta=_ann_path(_r["fasta"]))
        if _r.get("reuse"):
            _r["reuse"] = {k: (_ann_path(v) if k in ("gff3", "annotated_fasta") else v) for k, v in _r["reuse"].items()}
            if set(_r["reuse"]) - {"gff3", "annotated_fasta", "te"}:
                raise WorkflowError(f"annotation target {_u}: reuse accepts gff3, annotated_fasta and te only")
        ANN_TARGETS[str(_u)] = _r
    for _p in [ANN_RES]:
        for _fz in ANN_FROZEN:
            if _fz and (os.path.realpath(_p) + "/").startswith(os.path.realpath(_fz).rstrip("/") + "/"):
                raise WorkflowError(f"annotation results_dir {_p} is inside the frozen path {_fz}")
ANN_MID = ANN_SCI.get("method_id", "none")


def ann_inst(u):
    return f"{ANN_RES}/{u}/annotation/{ANN_TARGETS[u]['named_digest'][:16]}/{ANN_MID}"


INST = f"{ANN_RES}/{{unit}}/annotation/{{did}}/{{amethod}}"

# An annotation directory belongs to exactly one scientific configuration.
for _u in ANN_TARGETS:
    _mp = f"{ann_inst(_u)}/method.json"
    if os.path.exists(_mp):
        with open(_mp) as _fh:
            _rec = json.load(_fh)
        if _rec.get("science_fingerprint") != ANN_SCI_FP:
            raise WorkflowError(
                f"{_mp} was produced with annotation science fingerprint {_rec.get('science_fingerprint')}, "
                f"the current configuration is {ANN_SCI_FP}. A changed method needs a new method_id in "
                "config/annotation_science.yaml.")

wildcard_constraints:
    unit="|".join(map(re.escape, sorted(ANN_TARGETS))) or "(?!)",
    did=r"[0-9a-f]{16}",
    amethod=re.escape(ANN_MID),
    tetype="ltr|tir|helitron|line|sine",


def _w(step, wc, cmd, outputs=(), inputs=(), tools=(), expect=None):
    """Provenance-wrapped command for an annotation step."""
    prov = f"{ANN_RES}/{wc.unit}/annotation/{wc.did}/{wc.amethod}/provenance/{step}.json"
    parts = [TOOL, "run", "--prov", q(prov), "--step", f"annotation_{step}", "--sample", wc.unit,
             "--method", ANN_MID]
    for t in tools:
        if ANN_VERSION.get(t):
            parts += ["--version", q(f"{t}={ANN_VERSION[t]}")]
    for t, v in (expect or {}).items():
        if ANN_VERSION.get(t):
            parts += ["--expect", q(f"{t}={v}")]
    if inputs:
        parts += ["--inputs"] + [q(p) for p in inputs]
    if outputs:
        parts += ["--outputs"] + [q(p) for p in outputs]
    return " ".join(parts + ["--", q(cmd)])


def _sh(cmd):
    """Run a fully formatted command from a run: block (shell() would otherwise format its braces again)."""
    shell(cmd.replace("{", "{{").replace("}", "}}"))


def _step(wc, script, extra_env=""):
    """Run an annotation/0*/ step script for one assembly (array task 1 of a one-line units.tsv)."""
    inst = f"{ANN_RES}/{wc.unit}/annotation/{wc.did}/{wc.amethod}"
    return (f"cd {q(inst)} && SLURM_SUBMIT_DIR={q(inst)} SLURM_ARRAY_TASK_ID=1 SLURM_ARRAY_JOB_ID=snakemake "
            f"SLURM_CPUS_PER_TASK=$G2F_THREADS {extra_env} bash {script}")


def _te_env(wc):
    inst = f"{ANN_RES}/{wc.unit}/annotation/{wc.did}/{wc.amethod}"
    te = ANN_SCI["te"]
    return (f"GENOME={q(inst + '/te_annotation/inputs/' + wc.unit + '.nuclear.fa')} NAME={q(wc.unit)} "
            f"SPECIES={q(te['species'])} SENSITIVE={q(te['sensitive'])} "
            f"EDTA230_SIF={q(ANN_SET['EDTA230_SIF'])} EDTA222_SIF={q(ANN_SET['EDTA222_SIF'])} "
            f"RM_SIF={q(ANN_SET['REPEATMASKER_SIF'])} WORKDIR={q(inst + '/te_annotation/runs/' + wc.unit)} "
            f"BIND={q(os.path.dirname(ANN_SET['EDTA230_SIF']) if ANN_SET['EDTA230_SIF'] else '')}")


# ------------------------------------------------------------------------------------------------ input
rule annotation_prepare:
    """Verify the genome's sequence identity and write the per-assembly project directory (cheap; I/O only)."""
    input:
        fasta=lambda wc: ANN_TARGETS[wc.unit]["fasta"],
        marker=lambda wc: ANN_TARGETS[wc.unit].get("validated_marker") or [],
    output:
        identity=f"{INST}/identity.json",
        fa=f"{INST}/inputs/{{unit}}.scaffolds.fa",
        cfg=f"{INST}/config.sh",
        method=f"{INST}/method.json",
    params:
        inst=INST,
        settings=lambda wc: q(json.dumps({**ANN_SET, "SOURCE_LABEL": ANN_TARGETS[wc.unit].get("origin", "external")})),
        frozen=" ".join(q(p) for p in ANN_FROZEN),
    resources:
        mem_mb=4000,
    run:
        if input.marker:
            with open(input.marker) as fh:
                mk = json.load(fh)
            if str(mk.get("status", mk.get("validated", ""))).lower() not in ("pass", "validated", "true"):
                raise WorkflowError(f"{wildcards.unit}: validation marker {input.marker} does not record a pass")
        inst = params.inst.format(**wildcards)
        _sh(_w("prepare", wildcards,
                 f"{ANN_TOOL} prepare --unit {wildcards.unit} --fasta {q(input.fasta)} "
                 f"--expect-digest {ANN_TARGETS[wildcards.unit]['named_digest']} --inst {q(inst)} "
                 f"--settings {params.settings} --annotation-dir {q(ANN_DIR)} --frozen {params.frozen}",
                 inputs=[input.fasta], outputs=[output.identity]))
        with open(output.method, "w") as fh:
            json.dump({"method_id": ANN_MID, "science_fingerprint": ANN_SCI_FP, "science": ANN_SCI}, fh, indent=1)


# ------------------------------------------------------------------------------------------------ genes
rule annotation_helixer_model:
    output:
        f"{INST}/checks/helixer_model.ok",
    params:
        md5=lambda wc: ANN_SCI["helixer"]["model_md5"],
    shell:
        "{ANN_TOOL} check-model --model {ANN_MODEL:q} --md5 {params.md5} > {output:q}"


rule annotation_preflight:
    """Containers, GPU and model present before any heavy annotation step. Target: annotation_preflight (no
    wildcards: checks this host)."""
    output:
        f"{ANN_RES}/.annotation_preflight/{ANN_MID}.{{host}}.json",
    params:
        images=lambda wc: " ".join(q(ANN_SET[k]) for k in ("EDTA230_SIF", "EDTA222_SIF", "REPEATMASKER_SIF")
                                   if ANN_SET.get(k)),
        gpu="--gpu" if os.environ.get("G2F_REQUIRE_GPU", "1") == "1" else "",
        md5=ANN_SCI.get("helixer", {}).get("model_md5", ""),
    shell:
        "{ANN_TOOL} preflight --out {output:q} --image {params.images} --model {ANN_MODEL:q} --md5 {params.md5} "
        "{params.gpu}"


rule annotation_helixer:
    """Helixer on the whole genome (GPU). 01_helixer/helixer_array.sbatch, unchanged."""
    input:
        cfg=ancient(f"{INST}/config.sh"),
        fa=f"{INST}/inputs/{{unit}}.scaffolds.fa",
        model=f"{INST}/checks/helixer_model.ok",
    output:
        gff=f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.raw.gff3",
        info=f"{INST}/raw/{{unit}}/{{unit}}.run_info.txt",
    benchmark:
        f"{INST}/benchmarks/helixer.tsv"
    log:
        f"{INST}/logs/helixer.log",
    threads: lambda wc: R("annotation_helixer")["threads"]
    resources:
        mem_mb=lambda wc: R("annotation_helixer")["mem_mb"],
        gpu=lambda wc: R("annotation_helixer").get("gpu", 1),
    run:
        _sh(f"export G2F_THREADS={threads}; " + _w(
            "helixer", wildcards, _step(wildcards, "01_helixer/helixer_array.sbatch") + f" > {q(log[0])} 2>&1",
            inputs=[input.fa], outputs=[output.gff], tools=("helixer",),
            expect={"helixer": ANN_SCI["helixer"]["version"]}))


rule annotation_extract:
    """CDS and protein FASTAs from the gene models (02_busco/busco_extract_seqs.sbatch, gffread)."""
    input:
        cfg=ancient(f"{INST}/config.sh"),
        gff=f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.raw.gff3",
    output:
        cds=f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.cds.fa",
        prot=f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.proteins.fa",
        summary=f"{INST}/busco/extract_summary.tsv",
    log:
        f"{INST}/logs/extract.log",
    run:
        _sh("export G2F_THREADS=1; " + _w("extract", wildcards, _step(
            wildcards, "02_busco/busco_extract_seqs.sbatch") + f" > {q(log[0])} 2>&1",
            outputs=[output.cds, output.prot], tools=("gffread",)))


rule annotation_psauron:
    """PSAURON scores, added to the gene and mRNA lines (03_psauron)."""
    input:
        cfg=ancient(f"{INST}/config.sh"),
        gff=f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.raw.gff3",
        cds=f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.cds.fa",
    output:
        csv=f"{INST}/psauron/{{unit}}.helixer.cds.psauron.csv",
        gff=f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.psauron.gff3",
    benchmark:
        f"{INST}/benchmarks/psauron.tsv"
    log:
        f"{INST}/logs/psauron.log",
    threads: lambda wc: R("annotation_psauron")["threads"]
    resources:
        mem_mb=lambda wc: R("annotation_psauron")["mem_mb"],
    run:
        inst = f"{ANN_RES}/{wildcards.unit}/annotation/{wildcards.did}/{wildcards.amethod}"
        _sh(f"export G2F_THREADS={threads}; " + _w("psauron", wildcards, _step(
            wildcards, "03_psauron/psauron_run.sbatch") + f" > {q(log[0])} 2>&1 && cd {q(inst)} && "
            f"python3 03_psauron/psauron_add_to_gff3.py --project {q(inst)} >> {q(log[0])} 2>&1",
            outputs=[output.csv, output.gff], tools=("psauron",)))


rule annotation_validate_genes:
    input:
        fa=f"{INST}/inputs/{{unit}}.scaffolds.fa",
        gff=f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.psauron.gff3",
        cds=f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.cds.fa",
        prot=f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.proteins.fa",
    output:
        f"{INST}/checks/{{unit}}.genes.validated.json",
    log:
        report=f"{INST}/checks/{{unit}}.genes.report.json",    # kept when the check fails
    shell:
        "{ANN_TOOL} validate-genes --unit {wildcards.unit} --fasta {input.fa:q} --gff3 {input.gff:q} "
        "--cds {input.cds:q} --proteins {input.prot:q} --out {log.report:q} && cp {log.report:q} {output:q}"


rule annotation_nuclear_split:
    """Organelle screen of every record, then the nuclear genome and nuclear gene set (04_nuclear_split)."""
    input:
        cfg=ancient(f"{INST}/config.sh"),
        fa=f"{INST}/inputs/{{unit}}.scaffolds.fa",
        gff=f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.psauron.gff3",
        ok=f"{INST}/checks/{{unit}}.genes.validated.json",
    output:
        cls=f"{INST}/scaffold_classes/{{unit}}.scaffold_classification.tsv",
        fa=f"{INST}/nuclear_genome/{{unit}}/{{unit}}.nuclear.fa",
        cds=f"{INST}/nuclear_genome/{{unit}}/{{unit}}.nuclear.helixer.cds.fa",
        gff=f"{INST}/nuclear_genome/{{unit}}/{{unit}}.nuclear.helixer.gff3",
        classes=f"{INST}/raw/{{unit}}/{{unit}}.gene_classes.tsv",
    benchmark:
        f"{INST}/benchmarks/nuclear_split.tsv"
    log:
        f"{INST}/logs/nuclear_split.log",
    threads: lambda wc: R("annotation_nuclear_split")["threads"]
    run:
        inst = f"{ANN_RES}/{wildcards.unit}/annotation/{wildcards.did}/{wildcards.amethod}"
        _sh(f"export G2F_THREADS={threads}; " + _w("nuclear_split", wildcards, _step(
            wildcards, "04_nuclear_split/organelle_screen.sbatch") + f" > {q(log[0])} 2>&1 && cd {q(inst)} && "
            f"python3 04_nuclear_split/split_nuclear.py --project {q(inst)} >> {q(log[0])} 2>&1",
            outputs=[output.cls, output.fa, output.gff], tools=("minimap2",)))


# ------------------------------------------------------------------------------------------------ TEs
rule annotation_te_prep:
    input:
        fa=f"{INST}/nuclear_genome/{{unit}}/{{unit}}.nuclear.fa",
    output:
        fa=f"{INST}/te_annotation/inputs/{{unit}}.nuclear.fa",
        idmap=f"{INST}/te_annotation/inputs/{{unit}}.nuclear.idmap.tsv",
    run:
        inst = f"{ANN_RES}/{wildcards.unit}/annotation/{wildcards.did}/{wildcards.amethod}"
        _sh(f"cd {q(inst)} && python3 06_te_annotation/te_prep_inputs.py --project {q(inst)} {wildcards.unit}")


rule annotation_edta_raw:
    """One EDTA_raw.pl detection type (LTR, TIR with EDTA 2.2.2, Helitron, LINE, SINE)."""
    input:
        fa=f"{INST}/te_annotation/inputs/{{unit}}.nuclear.fa",
    output:
        f"{INST}/te_annotation/runs/{{unit}}/edta_raw/{{unit}}.{{tetype}}.tar",
    benchmark:
        f"{INST}/benchmarks/edta_raw_{{tetype}}.tsv"
    log:
        f"{INST}/logs/edta_raw_{{tetype}}.log",
    threads: lambda wc: R(f"annotation_edta_raw_{wc.tetype}")["threads"]
    resources:
        mem_mb=lambda wc: R(f"annotation_edta_raw_{wc.tetype}")["mem_mb"],
    run:
        inst = f"{ANN_RES}/{wildcards.unit}/annotation/{wildcards.did}/{wildcards.amethod}"
        _sh(_w(f"edta_raw_{wildcards.tetype}", wildcards,
                 f"cd {q(inst)} && SLURM_CPUS_PER_TASK={threads} {_te_env(wildcards)} "
                 f"bash 06_te_annotation/te_edta_{wildcards.tetype}.sbatch > {q(log[0])} 2>&1",
                 outputs=[output[0]], tools=("edta222",) if wildcards.tetype == "tir" else ("edta230",)))


rule annotation_edta_combine:
    input:
        raw=lambda wc: [f"{ANN_RES}/{wc.unit}/annotation/{wc.did}/{wc.amethod}/te_annotation/runs/{wc.unit}/"
                        f"edta_raw/{wc.unit}.{t}.tar" for t in ("ltr", "tir", "helitron", "line", "sine")],
        cds=f"{INST}/nuclear_genome/{{unit}}/{{unit}}.nuclear.helixer.cds.fa",
    output:
        lib=f"{INST}/te_annotation/runs/{{unit}}/{{unit}}.nuclear.fa.mod.EDTA.TElib.fa",
        intact=f"{INST}/te_annotation/runs/{{unit}}/{{unit}}.nuclear.fa.mod.EDTA.intact.gff3",
    benchmark:
        f"{INST}/benchmarks/edta_combine.tsv"
    log:
        f"{INST}/logs/edta_combine.log",
    threads: lambda wc: R("annotation_edta_combine")["threads"]
    resources:
        mem_mb=lambda wc: R("annotation_edta_combine")["mem_mb"],
    run:
        inst = f"{ANN_RES}/{wildcards.unit}/annotation/{wildcards.did}/{wildcards.amethod}"
        cds = q(input.cds) if ANN_SCI["te"].get("cds_filter") == "helixer_nuclear" else "''"
        _sh(_w("edta_combine", wildcards,
                 f"cd {q(inst)} && SLURM_CPUS_PER_TASK={threads} {_te_env(wildcards)} CDS={cds} "
                 f"bash 06_te_annotation/te_edta_combine.sbatch > {q(log[0])} 2>&1",
                 outputs=[output.lib, output.intact], tools=("edta230",)))


rule annotation_repeatmasker:
    input:
        lib=f"{INST}/te_annotation/runs/{{unit}}/{{unit}}.nuclear.fa.mod.EDTA.TElib.fa",
    output:
        tar=f"{INST}/te_annotation/runs/{{unit}}/repeatmasker/{{unit}}.tar",
        soft=f"{INST}/te_annotation/runs/{{unit}}/{{unit}}.softmasked.fa",
    benchmark:
        f"{INST}/benchmarks/repeatmasker.tsv"
    log:
        f"{INST}/logs/repeatmasker.log",
    threads: lambda wc: R("annotation_repeatmasker")["threads"]
    resources:
        mem_mb=lambda wc: R("annotation_repeatmasker")["mem_mb"],
    run:
        inst = f"{ANN_RES}/{wildcards.unit}/annotation/{wildcards.did}/{wildcards.amethod}"
        _sh(_w("repeatmasker", wildcards,
                 f"cd {q(inst)} && SLURM_CPUS_PER_TASK={threads} {_te_env(wildcards)} "
                 f"bash 06_te_annotation/te_repeatmasker.sbatch > {q(log[0])} 2>&1",
                 outputs=[output.tar, output.soft], tools=("repeatmasker",)))


TE_RESULTS = ["{unit}.nuclear.EDTA.TElib.fa", "{unit}.nuclear.EDTA.intact.gff3", "{unit}.nuclear.RepeatMasker.out",
              "{unit}.nuclear.RepeatMasker.gff3", "{unit}.nuclear.RepeatMasker.tbl",
              "{unit}.nuclear.softmasked.fa", "{unit}.LTR.pass.list"]


rule annotation_te_restore:
    """Original sequence IDs back into the TE results (06_te_annotation/te_restore_ids.py)."""
    input:
        lib=f"{INST}/te_annotation/runs/{{unit}}/{{unit}}.nuclear.fa.mod.EDTA.TElib.fa",
        intact=f"{INST}/te_annotation/runs/{{unit}}/{{unit}}.nuclear.fa.mod.EDTA.intact.gff3",
        rm=f"{INST}/te_annotation/runs/{{unit}}/repeatmasker/{{unit}}.tar",
        soft=f"{INST}/te_annotation/runs/{{unit}}/{{unit}}.softmasked.fa",
        idmap=f"{INST}/te_annotation/inputs/{{unit}}.nuclear.idmap.tsv",
    output:
        [f"{INST}/te_annotation/runs/{{unit}}/results/{f}" for f in TE_RESULTS],
    run:
        inst = f"{ANN_RES}/{wildcards.unit}/annotation/{wildcards.did}/{wildcards.amethod}"
        _sh(f"python3 {q(ANN_DIR + '/06_te_annotation/te_restore_ids.py')} --te {q(inst + '/te_annotation')} "
              f"{wildcards.unit}")


rule annotation_validate_te:
    input:
        res=[f"{INST}/te_annotation/runs/{{unit}}/results/{f}" for f in TE_RESULTS],
        nuclear=f"{INST}/nuclear_genome/{{unit}}/{{unit}}.nuclear.fa",
    output:
        f"{INST}/checks/{{unit}}.te.validated.json",
    params:
        res=f"{INST}/te_annotation/runs/{{unit}}/results",
        span=ANN_SCI.get("validation", {}).get("te_min_ltr_span", 0.5),
        long=ANN_SCI.get("validation", {}).get("te_long_record_bp", 20000000),
    log:
        report=f"{INST}/checks/{{unit}}.te.report.json",       # kept when the check fails
    shell:
        "{ANN_TOOL} validate-te --unit {wildcards.unit} --results {params.res:q} --nuclear {input.nuclear:q} "
        "--min-ltr-span {params.span} --long-record {params.long} --out {log.report:q} && "
        "cp {log.report:q} {output:q}"


# ------------------------------------------------------------------------------------------------ optional
rule annotation_busco:
    input:
        cfg=ancient(f"{INST}/config.sh"),
        prot=f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.proteins.fa",
    output:
        f"{INST}/checks/{{unit}}.busco.done",
    benchmark:
        f"{INST}/benchmarks/busco.tsv"
    log:
        f"{INST}/logs/busco.log",
    threads: lambda wc: R("annotation_busco")["threads"]
    run:
        _sh(f"export G2F_THREADS={threads}; " + _w("busco", wildcards, _step(
            wildcards, "02_busco/busco_run.sbatch") + f" > {q(log[0])} 2>&1 && touch {q(output[0])}"))


rule annotation_lai:
    input:
        cfg=ancient(f"{INST}/config.sh"),
        ok=f"{INST}/checks/{{unit}}.te.validated.json",
    output:
        f"{INST}/checks/{{unit}}.lai.done",
    benchmark:
        f"{INST}/benchmarks/lai.tsv"
    log:
        f"{INST}/logs/lai.log",
    threads: lambda wc: R("annotation_lai")["threads"]
    run:
        _sh(f"export G2F_THREADS={threads}; " + _w("lai", wildcards, _step(
            wildcards, "06_te_annotation/te_lai.sbatch") + f" > {q(log[0])} 2>&1 && touch {q(output[0])}"))


rule annotation_b73_synteny:
    input:
        cfg=ancient(f"{INST}/config.sh"),
        gff=f"{INST}/nuclear_genome/{{unit}}/{{unit}}.nuclear.helixer.gff3",
    output:
        f"{INST}/checks/{{unit}}.b73_synteny.done",
    log:
        f"{INST}/logs/b73_synteny.log",
    threads: lambda wc: R("annotation_b73_synteny")["threads"]
    run:
        inst = f"{ANN_RES}/{wildcards.unit}/annotation/{wildcards.did}/{wildcards.amethod}"
        s = ANN_SET
        _sh(f"export G2F_THREADS={threads}; " + _w("b73_synteny", wildcards,
              f"cd {q(inst)} && python3 05_b73_synteny/b73_prep.py --project {q(inst)} --b73-gff3 "
              f"{q(s['B73_GFF3'])} --b73-cds {q(s['B73_CDS'])} --b73-canonical {q(s['B73_CANONICAL'])} "
              f"> {q(log[0])} 2>&1 && " + _step(wildcards, "05_b73_synteny/b73_mcscan.sbatch")
              + f" >> {q(log[0])} 2>&1 && touch {q(output[0])}"))


# ------------------------------------------------------------------------------------------------ reuse
rule annotation_reuse:
    """Register an existing annotation for an identical assembly (nothing is copied or rerun)."""
    input:
        fasta=lambda wc: ANN_TARGETS[wc.unit]["fasta"],
        gff=lambda wc: ANN_TARGETS[wc.unit]["reuse"]["gff3"],
        annotated=lambda wc: ANN_TARGETS[wc.unit]["reuse"]["annotated_fasta"],
    output:
        f"{INST}/reuse/{{unit}}.reuse.validated.json",
    log:
        report=f"{INST}/reuse/{{unit}}.reuse.report.json",     # kept when reuse is refused
    params:
        digest=lambda wc: ANN_TARGETS[wc.unit]["named_digest"],
    shell:
        "{ANN_TOOL} reuse --unit {wildcards.unit} --target-fasta {input.fasta:q} --target-digest {params.digest} "
        "--annotated-fasta {input.annotated:q} --gff3 {input.gff:q} --out {log.report:q} && "
        "cp {log.report:q} {output:q}"


# A reuse target with `te: true` gets TE annotation on its registered gene models: the reused GFF3 (already checked by
# annotation_reuse to be on this exact sequence) stands in for the Helixer and PSAURON outputs, so no Helixer run is
# needed; CDS extraction, the gene checks, the nuclear split and EDTA run as for any target.
ANN_REUSE_TE = sorted(u for u, r in ANN_TARGETS.items() if r.get("reuse") and r["reuse"].get("te"))


rule annotation_reuse_genes_raw:
    input:
        ok=f"{INST}/reuse/{{unit}}.reuse.validated.json",
        gff=lambda wc: ANN_TARGETS[wc.unit]["reuse"]["gff3"],
    output:
        f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.raw.gff3",
    wildcard_constraints:
        unit="|".join(map(re.escape, ANN_REUSE_TE)) or "(?!)",
    shell:
        "cp {input.gff:q} {output:q}"


rule annotation_reuse_genes_scored:
    input:
        ok=f"{INST}/reuse/{{unit}}.reuse.validated.json",
        gff=lambda wc: ANN_TARGETS[wc.unit]["reuse"]["gff3"],
    output:
        f"{INST}/raw/{{unit}}/{{unit}}.scaffolds.helixer.psauron.gff3",
    wildcard_constraints:
        unit="|".join(map(re.escape, ANN_REUSE_TE)) or "(?!)",
    shell:
        "grep -q 'psauron_score=' {input.gff:q} || "
        "{{ echo 'reused GFF3 has no PSAURON scores (psauron_score=); it cannot stand in for annotation_psauron' >&2;"
        " exit 1; }}; cp {input.gff:q} {output:q}"


ruleorder: annotation_reuse_genes_raw > annotation_helixer
ruleorder: annotation_reuse_genes_scored > annotation_psauron


# ------------------------------------------------------------------------------------------------ targets
def ann_gene_targets():
    return [f"{ann_inst(u)}/reuse/{u}.reuse.validated.json" if r.get("reuse")
            else f"{ann_inst(u)}/checks/{u}.genes.validated.json" for u, r in ANN_TARGETS.items()]


def ann_te_targets():
    return [f"{ann_inst(u)}/checks/{u}.te.validated.json" for u, r in ANN_TARGETS.items()
            if not r.get("reuse") or r["reuse"].get("te")]


def ann_optional_targets():
    out = []
    for u, r in ANN_TARGETS.items():
        if r.get("reuse"):
            if r["reuse"].get("te") and ANN_OPT.get("lai"):        # LAI belongs to the TE annotation
                out.append(f"{ann_inst(u)}/checks/{u}.lai.done")
            continue
        for k in ("busco", "lai", "b73_synteny"):
            if ANN_OPT.get(k):
                out.append(f"{ann_inst(u)}/checks/{u}.{k}.done")
    return out


import socket as _socket


rule annotation_preflight_here:
    input:
        f"{ANN_RES}/.annotation_preflight/{ANN_MID}.{_socket.gethostname().split('.')[0]}.json" if ANN_TARGETS else [],


rule annotate_helixer:
    """Gene models (Helixer, CDS/proteins, PSAURON) and their checks, or registered reuse."""
    input:
        ann_gene_targets(),


rule annotate_edta:
    """TE annotation (EDTA + RepeatMasker) and its checks."""
    input:
        ann_te_targets(),


rule annotate_all:
    input:
        ann_gene_targets(),
        ann_te_targets(),
        ann_optional_targets(),
