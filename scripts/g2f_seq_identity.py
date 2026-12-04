#!/usr/bin/env python3
"""Sequence identity of a genome FASTA, independent of file bytes (compression, line width, headers' descriptions).

For every record: ID (first word of the header), length, and sha256 of the uppercase sequence (soft-masking does not
change identity). Two assembly-level digests are derived:

  content_digest  sha256 over the sorted lines "<seq_sha256>\\t<length>". Independent of record names and order:
                  equal digests mean the same set of sequences.
  named_digest    sha256 over the lines "<id>\\t<seq_sha256>" sorted by ID. Equal digests mean the same ID ->
                  sequence mapping, i.e. coordinates on every record are interchangeable. A rename changes this
                  digest but not content_digest.

Annotation reuse requires an equal named_digest (or an equal content_digest plus an explicit, bijective ID map).

Subcommands:
  digest  FASTA [--tsv OUT.tsv] [--json OUT.json]   per-record table and digests (JSON to stdout)
  compare A.json B.json                             same_content / same_coordinates / renamed-only, with ID map
                                                    (exit 0 if same content, 1 otherwise)
"""
import argparse
import gzip
import hashlib
import json
import sys

UPPER = bytes.maketrans(b"acgtnrykmswbdhv", b"ACGTNRYKMSWBDHV")
SCHEMA = "g2f-seq-identity/1"


def opener(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rb") if magic == b"\x1f\x8b" else open(path, "rb")


def records(path):
    """Yield (id, length, sha256 of uppercase sequence) in file order."""
    rid, h, n = None, None, 0
    with opener(path) as fh:
        for line in fh:
            if line.startswith(b">"):
                if rid is not None:
                    yield rid, n, h.hexdigest()
                words = line[1:].split()
                if not words:
                    raise ValueError(f"{path}: empty FASTA header")
                rid, h, n = words[0].decode(), hashlib.sha256(), 0
            else:
                s = line.strip().translate(UPPER)
                if s and rid is None:
                    raise ValueError(f"{path}: sequence before the first header")
                h.update(s)
                n += len(s)
    if rid is not None:
        yield rid, n, h.hexdigest()


def digest(path):
    recs = list(records(path))
    ids = [r[0] for r in recs]
    if len(set(ids)) != len(ids):
        dup = sorted({i for i in ids if ids.count(i) > 1})[:5]
        raise ValueError(f"{path}: duplicate record IDs {dup}")
    content = hashlib.sha256("".join(f"{s}\t{n}\n" for _, n, s in sorted(recs, key=lambda r: (r[2], r[1])))
                             .encode()).hexdigest()
    named = hashlib.sha256("".join(f"{i}\t{s}\n" for i, _, s in sorted(recs)).encode()).hexdigest()
    return {"schema": SCHEMA, "fasta": path, "records": len(recs), "total_bp": sum(r[1] for r in recs),
            "content_digest": content, "named_digest": named,
            "per_record": [{"id": i, "length": n, "seq_sha256": s} for i, n, s in recs]}


def compare(a, b):
    """Relation between two digest records; returns (report dict, same_content bool)."""
    same_content = a["content_digest"] == b["content_digest"]
    same_coords = a["named_digest"] == b["named_digest"]
    rep = {"same_content": same_content, "same_coordinates": same_coords, "id_map": None, "problems": []}
    if same_content and not same_coords:
        by_hash_a, by_hash_b = {}, {}
        for r in a["per_record"]:
            by_hash_a.setdefault(r["seq_sha256"], []).append(r["id"])
        for r in b["per_record"]:
            by_hash_b.setdefault(r["seq_sha256"], []).append(r["id"])
        amb = [h for h, v in by_hash_a.items() if len(v) > 1]
        if amb:  # identical sequences under several IDs: a rename cannot be derived unambiguously
            rep["problems"].append(f"{len(amb)} sequences occur under more than one ID; ID map is ambiguous")
        else:
            rep["id_map"] = {by_hash_a[h][0]: by_hash_b[h][0] for h in by_hash_a}
    return rep, same_content


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("digest")
    d.add_argument("fasta")
    d.add_argument("--tsv")
    d.add_argument("--json")
    c = sub.add_parser("compare")
    c.add_argument("a")
    c.add_argument("b")
    a = ap.parse_args(argv)
    if a.cmd == "digest":
        rec = digest(a.fasta)
        if a.tsv:
            with open(a.tsv, "w") as o:
                o.write("id\tlength\tseq_sha256\n")
                for r in rec["per_record"]:
                    o.write(f"{r['id']}\t{r['length']}\t{r['seq_sha256']}\n")
        if a.json:
            with open(a.json, "w") as o:
                json.dump(rec, o, indent=1)
        summary = {k: v for k, v in rec.items() if k != "per_record"}
        json.dump(summary, sys.stdout, indent=1)
        print()
        return 0
    with open(a.a) as fa, open(a.b) as fb:
        rep, same = compare(json.load(fa), json.load(fb))
    json.dump(rep, sys.stdout, indent=1)
    print()
    return 0 if same else 1


if __name__ == "__main__":
    sys.exit(main())
