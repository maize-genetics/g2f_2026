#!/usr/bin/env python3
"""Prepare a MaizeGDB v7 review workbook and delivery manifest from finalized files."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import posixpath
import re
from pathlib import Path, PurePosixPath
from urllib.parse import unquote
from xml.dom.minidom import parseString
from xml.parsers.expat import ExpatError
from xml.etree import ElementTree as ET
from zipfile import BadZipFile, ZipFile


MAIN_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
X = "{" + MAIN_NS + "}"
R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
HEADER_ROWS = {
    "BioProject": 3,
    "BioSample": 3,
    "WGS": 3,
    "Chromosomes": 2,
    "Assembly_stats": 4,
    "Annotation": 3,
}
SHA256 = re.compile("[0-9a-f]{64}")
WORKBOOK_NAME = "Genome_metadata.xlsx"


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            sha.update(block)
    return sha.hexdigest()


def input_file(root, value):
    if not isinstance(value, str) or not value:
        raise ValueError("Input file path must be a nonempty string")
    path = (root / value).resolve()
    if not path.is_file():
        raise ValueError(f"Input is not a regular file: {path}")
    return path


def file_sha(entry):
    sha = entry["sha256"]
    if not isinstance(sha, str) or SHA256.fullmatch(sha) is None:
        raise ValueError("Expected a lowercase hexadecimal SHA-256")
    return sha


def fasta_lengths(index):
    lengths = {}
    with index.open(encoding="utf-8") as stream:
        for line in stream:
            name, bp, *_ = line.rstrip("\r\n").split("\t")
            if not name or name in lengths or int(bp) <= 0:
                raise ValueError(f"Invalid or duplicate FAI record {name!r} in {index}")
            lengths[name] = int(bp)
    if not lengths:
        raise ValueError(f"No FASTA records in {index}")
    return lengths


def check_gff(path, lengths):
    """Check feature and sequence-region coordinates against the paired index."""
    opener = gzip.open if path.name.endswith(".gz") else open
    count = 0
    with opener(path, "rt", encoding="utf-8") as source:
        for number, line in enumerate(source, 1):
            if line.rstrip() == "##FASTA":
                break
            if line.startswith("##sequence-region "):
                _, seqid, start, end = line.split()
            elif line.startswith("#") or not line.strip():
                continue
            else:
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != 9:
                    raise ValueError(f"{path}:{number}: expected nine GFF3 columns")
                seqid, _, _, start, end, *_ = fields
                count += 1
            length = lengths.get(unquote(seqid, errors="strict"), 0)
            if not 1 <= int(start) <= int(end) <= length:
                raise ValueError(f"{path}:{number}: {seqid} coordinates outside the paired FASTA index")
    if not count:
        raise ValueError(f"No features in {path}")
    return count


def check_pair_receipt(root, evidence, fasta, gff, index_sha, rehash):
    path = input_file(root, evidence["path"])
    if digest(path) != file_sha(evidence):
        raise ValueError(f"Pair receipt checksum mismatch: {path}")
    if not rehash and any(item["source"].stat().st_mode & 0o222 for item in (fasta, gff)):
        raise ValueError("Pair receipt reuse requires read-only inputs or --rehash")
    receipt = json.loads(path.read_text(encoding="utf-8"))
    expected = {
        "schema": "maizegdb-prep/pair-check/1",
        "state": "validated",
        "fasta_sha256": fasta["sha256"],
        "fai_sha256": index_sha,
        "gff3_sha256": gff["sha256"],
    }
    if any(receipt.get(key) != value for key, value in expected.items()):
        raise ValueError(f"Pair receipt does not validate these exact inputs: {path}")
    if type(receipt.get("features")) is not int or receipt["features"] <= 0:
        raise ValueError(f"Missing validated GFF3 feature count in {path}")
    return receipt["features"]


def assets_and_checks(manifest, root, rehash):
    assets = {}
    destinations = {PurePosixPath(WORKBOOK_NAME)}
    indexes = {}
    for entry in manifest["assets"]:
        key = entry["id"]
        if not isinstance(key, str) or not key.strip() or key in assets or key == "metadata_workbook":
            raise ValueError(f"Missing or repeated asset ID: {key!r}")
        source = input_file(root, entry["path"])
        delivery = PurePosixPath(entry["delivery_path"])
        if (delivery.is_absolute() or ".." in delivery.parts or str(delivery) == "."
                or any(c in str(delivery) for c in "\t\r\n\\") or delivery in destinations):
            raise ValueError(f"Invalid or repeated delivery path: {delivery}")
        destinations.add(delivery)
        sha = file_sha(entry)
        if rehash and digest(source) != sha:
            raise ValueError(f"File checksum mismatch: {source}")
        assets[key] = {**entry, "source": source, "sha256": sha, "delivery_path": str(delivery)}
        if entry["role"] == "assembly_fasta":
            spec = entry["fai"]
            index = input_file(root, spec["path"])
            index_sha = file_sha(spec)
            if digest(index) != index_sha:
                raise ValueError(f"FASTA index checksum mismatch: {index}")
            indexes[key] = (fasta_lengths(index), index_sha)
    if any(parent in destinations for path in destinations for parent in path.parents):
        raise ValueError("A delivery file path cannot also be a delivery directory")
    assemblies = {assets[key]["assembly"] for key in indexes}
    if not assemblies or any(asset["assembly"] not in assemblies for asset in assets.values()):
        raise ValueError("Each assembly must have an assembly_fasta asset and FAI")

    pairs = []
    for key, asset in assets.items():
        if asset["role"] != "gff3":
            continue
        target = asset["coordinate_fasta"]
        if target not in indexes or assets[target]["assembly"] != asset["assembly"]:
            raise ValueError(f"GFF3 {key} must point to a FASTA asset of the same assembly")
        lengths, index_sha = indexes[target]
        if "pair_receipt" in asset:
            count = check_pair_receipt(root, asset["pair_receipt"], assets[target], asset, index_sha, rehash)
            basis = "pinned pair receipt"
        else:
            count = check_gff(asset["source"], lengths)
            basis = "GFF3 coordinates checked against pinned FAI"
        pairs.append({"gff3": key, "fasta": target, "features": count, "basis": basis})
    return assets, indexes, pairs


def colname(column):
    result = ""
    while column:
        column, remainder = divmod(column - 1, 26)
        result = chr(65 + remainder) + result
    return result


def colnum(address):
    number = 0
    for char in re.match("[A-Z]+", address)[0]:
        number = 26 * number + ord(char) - 64
    return number


def cell_value(cell, shared):
    if cell is None:
        return None
    value = cell.findtext(X + "v")
    if cell.get("t") == "s":
        return shared[int(value)]
    if cell.get("t") == "inlineStr":
        return "".join(t.text or "" for t in cell.iter(X + "t"))
    return value


def element(parent, name):
    prefix = parent.prefix
    return parent.ownerDocument.createElementNS(MAIN_NS, f"{prefix}:{name}" if prefix else name)


def put(row, col, value):
    address = colname(col) + row.getAttribute("r")
    cells = row.getElementsByTagNameNS(MAIN_NS, "c")
    cell = next((c for c in cells if c.getAttribute("r") == address), None)
    if cell is None:
        cell = element(row, "c")
        cell.setAttribute("r", address)
        style = next((c.getAttribute("s") for c in reversed(cells)
                      if 3 <= colnum(c.getAttribute("r")) < col and c.hasAttribute("s")), None)
        if style:
            cell.setAttribute("s", style)
        after = next((c for c in cells if colnum(c.getAttribute("r")) > col), None)
        row.insertBefore(cell, after)
    for child in list(cell.childNodes):
        cell.removeChild(child)
    if type(value) in (int, float) and math.isfinite(value):
        cell.setAttribute("t", "n")
        text = cell.appendChild(element(cell, "v"))
    elif isinstance(value, str):
        cell.setAttribute("t", "inlineStr")
        inline = cell.appendChild(element(cell, "is"))
        text = inline.appendChild(element(inline, "t"))
    else:
        raise ValueError(f"Expected a text or numeric workbook value at {address}")
    text.appendChild(row.ownerDocument.createTextNode(str(value)))
    return address


def fill_workbook(template, output, metadata):
    replacements = {}
    written = {}
    missing = []
    if set(metadata) - set(HEADER_ROWS):
        raise ValueError("Unknown MaizeGDB v7 worksheet in metadata")
    with ZipFile(template) as source:
        workbook = ET.fromstring(source.read("xl/workbook.xml"))
        rels = ET.fromstring(source.read("xl/_rels/workbook.xml.rels"))
        targets = {rel.get("Id"): rel.get("Target") for rel in rels}
        sheets = {item.get("name"): targets[item.get(R + "id")] for item in workbook.find(X + "sheets")}
        if set(sheets) != set(HEADER_ROWS):
            raise ValueError("Expected the six worksheets of the MaizeGDB v7 template")
        shared = []
        if "xl/sharedStrings.xml" in source.namelist():
            shared = ["".join(t.text or "" for t in si.iter(X + "t"))
                      for si in ET.fromstring(source.read("xl/sharedStrings.xml"))]
        for sheet, target in sheets.items():
            if not metadata.get(sheet):
                missing.append({"sheet": sheet, "record": "", "field": "(no metadata records supplied)", "required_by": ""})
                continue
            member = target.lstrip("/") if target.startswith("/") else posixpath.normpath(posixpath.join("xl", target))
            original = source.read(member)
            document = parseString(original)
            rows = {int(row.getAttribute("r")): row for row in document.getElementsByTagNameNS(MAIN_NS, "row")}
            header = HEADER_ROWS[sheet]
            fields = {}
            for row in ET.fromstring(original).find(X + "sheetData"):
                i = int(row.get("r"))
                label = cell_value(row.find(f"{X}c[@r='B{i}']"), shared)
                if i > header and label and label.strip() != "Field Name":
                    label = label.strip()
                    field = label.lstrip("^*").strip()
                    if field in fields:
                        raise ValueError(f"Duplicate template field in {sheet}: {field}")
                    fields[field] = (rows[i], label[:len(label) - len(label.lstrip("^*"))])
            if not fields or header not in rows:
                raise ValueError(f"Missing v7 field labels in {sheet}")
            written[member] = {}
            for col, record in enumerate(metadata[sheet], 3):
                label = record.get("assembly_name") or record.get("sample_name") or record.get("project_title") or str(col - 2)
                written[member][put(rows[header], col, str(label))] = str(label)
                for field, value in record.items():
                    if field not in fields:
                        raise ValueError(f"Unknown {sheet} metadata field: {field}")
                    if value is not None and value != "":
                        written[member][put(fields[field][0], col, value)] = str(value)
                for field, (_, required) in fields.items():
                    if required and (record.get(field) is None or record[field] == ""):
                        missing.append({"sheet": sheet, "record": label, "field": field, "required_by": required})
            dimensions = document.getElementsByTagNameNS(MAIN_NS, "dimension")
            if dimensions:
                dim = dimensions[0]
                first, _, end = dim.getAttribute("ref").partition(":")
                end = end or first
                if col > colnum(end):
                    dim.setAttribute("ref", first + ":" + colname(col) + re.search(r"\d+$", end)[0])
            replacements[member] = document.toxml(encoding="UTF-8")
            document.unlink()
        with ZipFile(output, "x") as dest:
            for part in source.infolist():
                dest.writestr(part, replacements[part.filename] if part.filename in replacements else source.read(part.filename))
    with ZipFile(output) as saved, ZipFile(template) as source:
        if saved.testzip() is not None or set(saved.namelist()) != set(source.namelist()):
            raise ValueError("Generated workbook failed ZIP integrity check")
        for name in source.namelist():
            if name not in replacements and saved.read(name) != source.read(name):
                raise ValueError(f"Unrelated workbook part changed: {name}")
        for member, expected in written.items():
            cells = {c.get("r"): c for c in ET.fromstring(saved.read(member)).iter(X + "c")}
            for address, value in expected.items():
                if cell_value(cells[address], shared) != value:
                    raise ValueError(f"Workbook re-read differs at {member}:{address}")
    return missing


def write_tsv(path, rows, fields):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def check_metadata_links(metadata, assemblies):
    if not isinstance(metadata, dict) or not metadata.get("WGS"):
        raise ValueError("metadata.WGS must list one entry per assembly")
    wgs = [row.get("assembly_name") for row in metadata["WGS"]]
    if (any(not isinstance(name, str) or not name.strip() for name in wgs)
            or len(wgs) != len(set(wgs)) or set(wgs) != assemblies):
        raise ValueError("WGS assembly_name entries must match the assembly FASTA assets")
    projects = {row.get("project_title") for row in metadata.get("BioProject", [])}
    samples = {row.get("sample_name") for row in metadata.get("BioSample", [])}
    for sheet, rows in metadata.items():
        for row in rows:
            if sheet != "BioProject" and projects and row.get("project_title") and row["project_title"] not in projects:
                raise ValueError(f"{sheet} project_title has no matching BioProject entry")
            if sheet == "WGS" and samples and row.get("sample_name") and row["sample_name"] not in samples:
                raise ValueError("WGS sample_name has no matching BioSample entry")
            if (sheet in ("Chromosomes", "Assembly_stats", "Annotation") and row.get("assembly_name")
                    and row["assembly_name"] not in assemblies):
                raise ValueError(f"{sheet} assembly_name has no matching WGS entry")


def prepare(manifest_path, template, output, rehash):
    if output.exists() or output.is_symlink():
        raise ValueError(f"Choose a new review directory: {output}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest["schema"] != "maizegdb-prep/1":
        raise ValueError("Expected maizegdb-prep/1 manifest")
    assets, indexes, pairs = assets_and_checks(manifest, manifest_path.parent, rehash)
    check_metadata_links(manifest["metadata"], {assets[key]["assembly"] for key in indexes})
    output.mkdir()
    workbook = output / WORKBOOK_NAME
    try:
        missing = fill_workbook(template, workbook, manifest["metadata"])
    except Exception:
        (output / "FAILED").write_text("workbook generation failed; use a new review directory\n", encoding="utf-8")
        raise
    delivery = [
        {"id": key, "assembly": row["assembly"], "role": row["role"], "source": str(row["source"]),
         "delivery_path": row["delivery_path"], "bytes": row["source"].stat().st_size, "sha256": row["sha256"],
         "coordinate_fasta": row.get("coordinate_fasta", "")}
        for key, row in assets.items()
    ]
    delivery.append({"id": "metadata_workbook", "assembly": "", "role": "metadata",
                     "source": str(workbook.resolve()), "delivery_path": WORKBOOK_NAME,
                     "bytes": workbook.stat().st_size, "sha256": digest(workbook), "coordinate_fasta": ""})
    write_tsv(output / "DELIVERY.tsv", delivery, tuple(delivery[0]))
    write_tsv(output / "MISSING_METADATA.tsv", missing, ("sheet", "record", "field", "required_by"))
    with (output / "PAYLOAD.sha256").open("x", encoding="utf-8") as handle:
        for row in sorted(delivery, key=lambda r: r["delivery_path"]):
            handle.write(f"{row['sha256']}  {row['delivery_path']}\n")
    result = {
        "state": "validated",
        "scope": "local review metadata, file inventory, and GFF3 coordinate compatibility",
        "manifest_sha256": digest(manifest_path),
        "template_sha256": digest(template),
        "payload_checksum_basis": "rehashed" if rehash else "expected hashes supplied by manifest",
        "assemblies": {k: {"records": len(v), "bp": sum(v.values()), "fai_sha256": sha}
                        for k, (v, sha) in indexes.items()},
        "gff3_pairs": pairs,
        "missing_metadata_rows": len(missing),
        "review_file_sha256": {p.name: digest(p) for p in output.iterdir()},
    }
    with (output / "VALIDATED.json").open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--template", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--rehash", action="store_true", help="read and verify every payload byte")
    args = parser.parse_args()
    try:
        prepare(args.manifest, args.template, args.output, args.rehash)
    except (OSError, ValueError, TypeError, KeyError, BadZipFile, ET.ParseError, ExpatError) as exc:
        parser.exit(1, f"maizegdb-prep: {exc}\n")


if __name__ == "__main__":
    main()
