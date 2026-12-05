# Maize genome annotation

Scripts for gene and transposable element (TE) annotation of maize genome assemblies on a Slurm
cluster: gene prediction with Helixer, completeness with BUSCO, gene-model scores with PSAURON,
separation of the nuclear genome, syntenic orthologs to B73 with MCScan, and TE annotation with
EDTA and RepeatMasker.

Gene prediction and BUSCO are run on the whole genome; the later steps use the nuclear genome.

```
01 Helixer ─► 02 BUSCO ─► 03 PSAURON ─► 04 nuclear split ─┬─► 05 B73 synteny
   (whole genome)                                         └─► 06 TE annotation + LAI
```

| Step | Folder | What it does | Main tools |
|---|---|---|---|
| 01 | [`01_helixer/`](01_helixer/) | gene prediction on the whole genome | Helixer 0.3.3 (`land_plant_v0.3_a_0080`) |
| 02 | [`02_busco/`](02_busco/) | protein and CDS sequences; gene-space completeness | gffread, BUSCO 6.1.0 (`poales_odb12`) |
| 03 | [`03_psauron/`](03_psauron/) | scores every gene model and adds the score to the GFF3 | PSAURON 1.1.3 |
| 04 | [`04_nuclear_split/`](04_nuclear_split/) | labels scaffolds as nuclear, plastid or mitochondrion; writes the nuclear genome and its gene models | minimap2 |
| 05 | [`05_b73_synteny/`](05_b73_synteny/) | one-to-one syntenic orthologs to B73 (Zm00001eb.1) | MCScan (JCVI 1.6.8), LAST |
| 06 | [`06_te_annotation/`](06_te_annotation/) | TE annotation and LTR Assembly Index | EDTA 2.3.0 / 2.2.2, RepeatMasker 4.2.3, LTR_retriever 3.0.4 |

Each folder has its own README with the settings used, the commands to run, and the files written.

There are two ways to run these steps:
- **with the Snakemake workflow** (recommended): resumable, keyed by sequence identity, with provenance and checks
  (below);
- **on a Slurm cluster by hand**, step by step, as described in each folder's README. Both run the same scripts.

## Running with the Snakemake workflow

Annotation is opt-in: assembly commands are unchanged unless you ask for an annotation target.

**1. Containers and model.** Separate images per tool avoid dependency conflicts. Pin them by tag and record their
sha256 next to the image (`sha256sum *.sif > SHA256SUMS`).

| tool | image (tag) | note |
|---|---|---|
| Helixer 0.3.3 | `docker://gglyptodon/helixer-docker:helixer_v0.3.3_cuda_11.8.0-cudnn8` | GPU: run with `apptainer exec --nv` |
| EDTA 2.3.0 | `docker://quay.io/biocontainers/edta:2.3.0--hdfd78af_0` | also provides LAI and bedtools |
| EDTA 2.2.2 | `docker://quay.io/biocontainers/edta:2.2.2--hdfd78af_0` | TIR step only |
| RepeatMasker 4.2.3 | `docker://quay.io/biocontainers/repeatmasker:4.2.3--pl5321hdfd78af_0` | |
| PSAURON 1.1.3 | any image or environment providing `psauron` 1.1.3 | |

```bash
apptainer pull edta_2.3.0--hdfd78af_0.sif docker://quay.io/biocontainers/edta:2.3.0--hdfd78af_0
```

The Helixer image does not contain model weights. Download `land_plant_v0.3_a_0080.h5` into a models folder (for
example with Helixer's `fetch_helixer_models.py --lineage land_plant`). The workflow checks its md5 against
`config/annotation_science.yaml` before Helixer runs. It passes the file with `--model-filepath` and
`--subsequence-length 64152`, which is what `--lineage land_plant` selects in Helixer 0.3.3. This keeps the model
fixed even if newer models are released or downloaded.

**2. Configure.**
1. Copy `config/annotation.example.yaml` to `config/local/annotation.yaml` and fill in the tool paths.
2. List each genome under `targets:` with its sequence identity:
   ```bash
   python3 scripts/g2f_seq_identity.py digest /path/to/SAMPLE.scaffolds.fa.gz    # -> "named_digest"
   ```
3. Add `annotation: config/local/annotation.yaml` to the top-level configuration.

A target can be:
- an external, already validated FASTA;
- a selected workflow candidate, with `validated_marker:` naming its validation record;
- an unchanged assembly whose existing annotation should be reused (`reuse:`, see below).

**3. Run.**
```bash
snakemake --profile profiles/local -n annotate_all                      # dry run: every job and command
snakemake --profile profiles/local --cores 8 --resources gpu=1 annotation_preflight_here   # on the GPU host
snakemake --profile profiles/local --cores 8 --resources gpu=1 annotate_helixer   # gene models (GPU)
snakemake --profile profiles/local --cores 64 annotate_edta              # TE annotation (CPU)
snakemake --profile profiles/local --cores 64 annotate_all               # both, plus optional steps switched on
```
- `annotation_preflight_here` checks the containers, the model md5 and a visible GPU.
- Helixer needs a GPU; EDTA and RepeatMasker do not. Run the two targets on different hosts if needed. The results
  directory must be shared, or copied between the runs.
- Set the threads and memory per step in the resources file:
  - `annotation_helixer`: 8 threads, 128 GB, 1 GPU;
  - `annotation_edta_raw_<type>`: 32–48 threads, 300–500 GB;
  - `annotation_edta_combine`, `annotation_repeatmasker`: 48 threads.
- A maize genome takes about 2–6 GPU-hours for Helixer and about 1–3 days of CPU for EDTA in sensitive mode.
- A rerun resumes: finished steps are not repeated.

**4. Optional steps.** Under `optional_steps:` switch on:
- `busco` (02_busco);
- `b73_synteny` (05_b73_synteny);
- `lai` (06_te_annotation/te_lai.sbatch).

All three are off by default.

### Identity, reuse and checks

- **Identity.** Results go to `<results>/<SAMPLE>/annotation/<named_digest[:16]>/<method_id>/`.
  - `named_digest` is the sha256 of the genome's record IDs and sequences, independent of file format.
  - If the FASTA changes, the configured digest no longer matches and the run stops. With the new digest it goes to
    a new directory, so stale annotation is never reused.
  - Changing `config/annotation_science.yaml` without a new `method_id` is refused.
- **Reuse.** A target with `reuse: {gff3: ..., annotated_fasta: ...}` registers an existing annotation instead of
  running anything (`reuse/<SAMPLE>.reuse.validated.json`). It is accepted only if the annotated FASTA has the
  target's `named_digest` and the GFF3 validates against it.
  - Renamed records are not reused (they need an ID-mapped lift).
  - Changed sequences are not reused (they need a coordinate lift or a new run).
  - `te: true` in the `reuse:` block adds TE annotation on the registered gene models: the reused GFF3 (it must
    carry PSAURON scores) stands in for the Helixer and PSAURON outputs, so `annotate_edta` runs CDS extraction,
    the gene checks, the nuclear split and EDTA without a GPU or a Helixer run.
- **Resources and benchmarks.** Threads and memory hints of the annotation rules are in `config/resources/*.yaml`
  (the requests of the step scripts' `#SBATCH` lines). Heavy steps write Snakemake benchmarks (wall time, peak
  memory, CPU time) to `benchmarks/` in the annotation directory. The EDTA step scripts put their scratch under
  `$TMPDIR`: give Snakemake an absolute `--default-resources "tmpdir='/abs/scratch'"` (the steps `cd` into the
  annotation directory, so a relative tmpdir would not resolve).
- **Sequence IDs for EDTA.** `06_te_annotation/te_prep_inputs.py` renames records to `s01`… before EDTA (EDTA 2.3.0
  rewrites longer names, and LTR_retriever's BLAST step silently loses LTR candidates whose name exceeds the BLAST+
  50-character local-id limit; see `06_te_annotation/README.md`); `te_restore_ids.py` restores them. The check fails
  if any short ID remains, and the intact-LTR span check fails if intact LTRs stop part-way along a chromosome.
- **Checks** (`checks/`; a failed check keeps its `*.report.json`):
  - `genes.validated.json`:
    - seqids exist in the genome and coordinates are in bounds;
    - IDs are unique and every Parent resolves;
    - every mRNA has a CDS;
    - CDS and protein FASTA IDs equal the mRNA IDs.
  - `te.validated.json`:
    - all results are present, with original IDs;
    - the soft-masked genome has the same records and lengths as the nuclear genome;
    - intact LTR elements reach at least half of every record of 20 Mb or more. This detects an intact-element
      annotation that stops early.
- **Raw and final outputs.** Every step's output is kept:
  - the raw Helixer GFF3;
  - the GFF3 with PSAURON scores;
  - CDS and proteins;
  - the nuclear genome and genes;
  - the EDTA and RepeatMasker results.

  Provenance is written per step: `provenance/<step>.json` with tool versions, inputs, outputs and the git commit.

### Scope conventions

- Gene prediction runs on the whole genome, organelle sequence included. Genes are labelled by scaffold class
  (`raw/<unit>/<unit>.gene_classes.tsv`).
- TE annotation runs on the nuclear chromosomes only (04_nuclear_split).
- EDTA uses the nuclear Helixer CDS to remove gene sequence from the TE library (`--cds`), so `annotate_edta`
  needs the gene models. Set `te: cds_filter:` in a new method file to change this.

## Outputs

Everything is written under `PROJECT_DIR`:

| Folder | Contents |
|---|---|
| `inputs/` | the assemblies, one FASTA per unit, and their checks |
| `raw/<unit>/` | whole-genome Helixer GFF3 (also with PSAURON scores), proteins, CDS, gene labels |
| `busco/` | BUSCO results |
| `psauron/` | PSAURON scores and summary |
| `scaffold_classes/` | scaffold labels from the organelle screen |
| `nuclear_genome/<unit>/` | nuclear genome FASTA, GFF3 (with PSAURON scores), CDS, proteins, B73 orthologs |
| `b73_synteny/` | MCScan runs and ortholog tables |
| `te_annotation/` | TE annotation per unit (`runs/<unit>/results/`) and LAI |
