#!/usr/bin/env python3
"""
Step 06a: copy each nuclear genome (from step 04) into the TE folder with short sequence
names s01, s02, ... (zero-padded to the width the record count needs), and write the name map.

Why short names:
- EDTA 2.3.0 re-codes sequence names longer than 8 characters, while EDTA 2.2.2 (used for TIRs)
  does not, so with the original names the two versions would label the same chromosome differently.
- LTR_retriever self-aligns every LTR candidate with `blastn -parse_deflines`, naming it
  "<seq>:<start>..<end>|<seq>:<start>..<end>". BLAST+ refuses local ids longer than 50 characters
  ("the local id is too long"); LTR_retriever ignores the error, the candidate gets no LTR boundary
  lengths, and EDTA then drops it from the intact annotation. With the former 6-character names
  (s00001) this removed every intact LTR starting at or after 10,000,000 bp. The name length is
  therefore checked here against the longest record: 2 * (len(name) + 1 + 2 * digits + 2) + 1 <= 50.
te_restore_ids.py puts the real names back at the end.

Reads   PROJECT_DIR/units.tsv
        PROJECT_DIR/nuclear_genome/<unit>/<unit>.nuclear.fa
Writes  PROJECT_DIR/te_annotation/inputs/<unit>.nuclear.fa          short names
        PROJECT_DIR/te_annotation/inputs/<unit>.nuclear.idmap.tsv   short_id, original name, length
        PROJECT_DIR/te_annotation/inputs/prep_summary.tsv

Usage (from the repository folder):
  source config.sh && python3 06_te_annotation/te_prep_inputs.py --project "$PROJECT_DIR"
"""
import argparse
import os
import sys

BLAST_LOCAL_ID_MAX = 50  # BLAST+ (2.14.1 in the EDTA 2.3.0 image) refuses longer local ids with -parse_deflines


def blast_id_length(name_len, longest_bp):
    """length of LTR_retriever's candidate name "<seq>:<s>..<e>|<seq>:<s>..<e>" for the worst case"""
    d = len(str(longest_bp))
    return 2 * (name_len + 1 + 2 * d + 2) + 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--project", required=True, help="PROJECT_DIR from config.sh")
    ap.add_argument("units", nargs="*", help="units to prepare (default: all in units.tsv)")
    a = ap.parse_args()
    B = a.project
    out = f"{B}/te_annotation/inputs"
    os.makedirs(out, exist_ok=True)
    units = a.units or [l.split("\t")[0].strip() for l in open(f"{B}/units.tsv") if l.strip()]

    with open(f"{out}/prep_summary.tsv", "w") as summ:
        summ.write("unit\tsequences\tbp\n")
        for u in units:
            src = f"{B}/nuclear_genome/{u}/{u}.nuclear.fa"
            if not os.path.exists(src):
                sys.exit(f"{u}: missing {src}; run step 04 first")
            fa, mp = f"{out}/{u}.nuclear.fa", f"{out}/{u}.nuclear.idmap.tsv"
            with open(src) as fi:
                nrec = sum(1 for line in fi if line.startswith(">"))
            width = max(2, len(str(nrec)))
            n, lens, order, name = 0, {}, [], None
            with open(src) as fi, open(fa + ".part", "w") as fo:
                for line in fi:
                    if line.startswith(">"):
                        n += 1
                        name = line[1:].split()[0]
                        if name in lens:
                            sys.exit(f"{u}: duplicate sequence name {name}")
                        lens[name] = 0
                        order.append((f"s{n:0{width}d}", name))
                        fo.write(f">s{n:0{width}d}\n")
                    else:
                        lens[name] += len(line.strip())
                        fo.write(line)
            longest = max(lens.values()) if lens else 0
            if blast_id_length(1 + width, longest) > BLAST_LOCAL_ID_MAX:
                os.remove(fa + ".part")
                sys.exit(f"{u}: {nrec} records with names of {1 + width} characters and a {longest:,} bp record give "
                         f"LTR candidate names of {blast_id_length(1 + width, longest)} characters, over the BLAST+ "
                         f"limit of {BLAST_LOCAL_ID_MAX}: LTR_retriever would silently lose intact LTRs. "
                         "Annotate fewer records per run (for example chromosomes only).")
            with open(mp + ".part", "w") as fm:
                fm.write("short_id\toriginal_name\tlength\n")
                for s, o in order:
                    fm.write(f"{s}\t{o}\t{lens[o]}\n")
            os.replace(fa + ".part", fa)
            os.replace(mp + ".part", mp)
            summ.write(f"{u}\t{n}\t{sum(lens.values())}\n")
            print(f"{u}: {n} sequences, {sum(lens.values()):,} bp")


if __name__ == "__main__":
    main()
