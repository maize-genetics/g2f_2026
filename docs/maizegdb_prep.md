# MaizeGDB submission review

`maizegdb-prep` is a small standalone prototype for turning finalized files and metadata into a MaizeGDB review package. It uses the existing metadata workbook editing approach and delivery manifest conventions. It accepts arbitrary assembly names, paths, and assembly or annotation methods.

Use Python 3.9 or later and a blank official MaizeGDB v7 template. The single script uses the Python standard library and can be used outside this repository. [MaizeGDB contribution instructions and template](https://www.maizegdb.org/contribute_data)

```bash
python3 scripts/maizegdb_prep.py --help
python3 scripts/maizegdb_prep.py \
  --manifest submission.json \
  --template Genome_metadata_template.v7.xlsx \
  --output review-r1
```

## Input manifest

Use paths relative to the JSON file or absolute paths. The example values are synthetic. Replace file paths and SHA-256 values with those in your validated artifact inventory.

```json
{
  "schema": "maizegdb-prep/1",
  "metadata": {
    "BioProject": [
      {"project_title": "Example assembly project"}
    ],
    "BioSample": [
      {"project_title": "Example assembly project", "sample_name": "SAMPLE_A", "organism_name": "Zea mays"}
    ],
    "WGS": [
      {"project_title": "Example assembly project", "sample_name": "SAMPLE_A", "assembly_name": "EXAMPLE_ASSEMBLY"}
    ],
    "Annotation": [
      {"project_title": "Example assembly project", "assembly_name": "EXAMPLE_ASSEMBLY", "annotation_name": "EXAMPLE_MODELS"}
    ]
  },
  "assets": [
    {
      "id": "assembly-a",
      "assembly": "EXAMPLE_ASSEMBLY",
      "role": "assembly_fasta",
      "path": "inputs/assembly.fa.gz",
      "delivery_path": "EXAMPLE_ASSEMBLY/assembly.fa.gz",
      "sha256": "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
      "fai": {
        "path": "inputs/assembly.fa.gz.fai",
        "sha256": "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb"
      }
    },
    {
      "id": "gene-models-a",
      "assembly": "EXAMPLE_ASSEMBLY",
      "role": "gff3",
      "coordinate_fasta": "assembly-a",
      "path": "inputs/models.gff3",
      "delivery_path": "EXAMPLE_ASSEMBLY/models.gff3",
      "sha256": "cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc"
    }
  ]
}
```

The six worksheet names come from the v7 template. Each object makes one workbook column. Use the exact field labels in column B without the leading `*` or `^`. Copy statistics and method details from the relevant validated QC and provenance records. Leave missing values blank or supply an approved term in the manifest. Use a new directory for each review revision.

| Metadata source | Typical fields |
| --- | --- |
| Finalized files and verified QC | Assembly and annotation filenames, assembly span, gap and chromosome counts, contig and scaffold N50, model counts and checksums. The tool calculates record count and span for each pinned FAI in the technical receipt. Import workbook assembly statistics with the correct contig or scaffold definition. |
| Existing project records | Study title and description, biological sample and haplotype relationships, sequencing technologies and depth, assembly and annotation versions, software and parameters, and assigned accessions tied to the exact releases. |
| Project lead or curator | Submitter authorization, source details absent from records, official assembly and annotation identifiers, approved missing-value terms, and release conditions. |

Asset IDs may be any unique strings. Tie each asset to its WGS `assembly_name`. Supply a checksummed FAI for every `assembly_fasta` asset, including any additional coordinate representation used by a GFF3. A GFF3 must point to the ID of its actual coordinate FASTA. CDS, proteins, transcripts, AGPs and supplementary reports can be listed as additional roles. Delivery paths are relative to the eventual transfer root.

## Checks and cost

- The default reads and checks the small FASTA indexes, validates GFF3 sequence IDs and bounds, checks the workbook relationships, and re-reads written workbook cells. GFF3 coordinate checking also accepts gzip-compressed input. It stops at any embedded FASTA section. CDS, protein and transcript consistency relies on the supplied upstream validation for those supplementary files. The delivery ledger carries their expected checksums.
- To reuse prior pair validation, add an optional `pair_receipt` object with `path` and `sha256` to a GFF3 asset. This pins an existing trusted receipt to the assembly, FAI and GFF3. Supply an adapter from your validated records if those records use a different format. Require an actual prior check of GFF3 identifiers and bounds before creating that adapter. This mode checks file modes and requires read-only inputs when used without a full rehash.

  ```json
  {
    "schema": "maizegdb-prep/pair-check/1",
    "state": "validated",
    "fasta_sha256": "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
    "fai_sha256": "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb",
    "gff3_sha256": "cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc",
    "features": 123
  }
  ```

- Add `--rehash` to explicitly read and verify every input asset byte. The default relies on the manifest's expected payload hashes. Coordinate checks establish compatibility with the supplied index. Exact pairing of sequence content depends on the upstream validation and the pinned hashes. The tool leaves input files in place and writes no genome copy, index, or derived annotation.

## Review and delivery

The output has a populated `Genome_metadata.xlsx`, local `DELIVERY.tsv`, receiver-side `PAYLOAD.sha256`, `MISSING_METADATA.tsv`, and a scoped `VALIDATED.json`. The delivery ledger includes the generated workbook. Use the ledger to arrange transfer after the curator and project approval. Keep its local source paths internal. Run `sha256sum -c PAYLOAD.sha256` from the assembled transfer root to verify the delivered bytes.

Use the missing-field report to review outstanding official identifiers, dates and source metadata. It preserves the template's `*` mark for MaizeGDB and `^` mark for GenBank. The validation marker records technical checks and whether payload hashes were re-read. Review of required metadata, the underlying scientific QC, and permission to submit are separate project and curator decisions.

For future projects, keep import adapters small. Map an existing sample sheet, assembly manifest, QC summary and provenance table into this JSON. Cache validation receipts by input digest and reuse exact finalized assets across metadata revisions. Add a format adapter when a project brings a new validated ledger. Expose compression, indexing, or new sequence extraction as separate operations with resource estimates when they are needed.
