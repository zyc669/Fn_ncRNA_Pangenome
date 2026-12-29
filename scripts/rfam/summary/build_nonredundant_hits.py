#!/usr/bin/env python3
"""Build coordinate-level Rfam loci while retaining every accepted hit.

The input is the project-level cmscan ``hits.tsv``.  No hit is filtered by
truncation or overlap.  Overlapping rows are grouped into a genomic locus for
coordinate-level summaries, while family presence and copy counts retain the
individual Rfam accessions.
"""
from __future__ import annotations

import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_HITS = ROOT / "results/rfam/cmscan/hits.tsv"
DEFAULT_OUT = ROOT / "results/rfam/processed"


def evalue(value: str) -> float:
    try:
        return float(value)
    except ValueError:
        return math.inf


def score(value: str) -> float:
    try:
        return float(value)
    except ValueError:
        return -math.inf


def accepted_row(row: dict[str, str]) -> bool:
    # The project used --cut_ga.  Keep a guard here so a future input with
    # non-inclusion rows cannot silently enter the discovery summaries.
    return row.get("inc", "") == "!"


def write_tsv(path: Path, header: list[str], rows: list[list[object]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main() -> None:
    hits_path = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_HITS
    out_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_OUT
    out_dir.mkdir(parents=True, exist_ok=True)

    with hits_path.open(newline="") as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t") if accepted_row(r)]
    if not rows:
        raise SystemExit("No inclusion hits found in " + str(hits_path))

    manifest = ROOT / "metadata/genome/rfam_inputs.tsv"
    species: dict[str, str] = {}
    if manifest.exists():
        with manifest.open(newline="") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                species[r["refseq_accession"]] = r.get("species_ncbi", "")
    assembly_qc: dict[str, dict[str, str]] = {}
    qc_path = ROOT / "metadata/genome/assembly_qc.tsv"
    if qc_path.exists():
        with qc_path.open(newline="") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                assembly_qc[r["refseq_accession"]] = r

    # A locus is a connected component of overlapping intervals on one
    # assembly, contig and strand.  This merges models that describe the same
    # genomic region, including the expected Rfam clan-overlap cases.
    by_sequence: dict[tuple[str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row_index, row in enumerate(rows):
        row = dict(row)
        row["_row_id"] = str(row_index)
        rows[row_index] = row
        row["start_i"] = str(min(int(row["seq_from"]), int(row["seq_to"])))
        row["end_i"] = str(max(int(row["seq_from"]), int(row["seq_to"])))
        by_sequence[(row["assembly"], row["contig"], row["strand"])].append(row)

    clusters: list[list[dict[str, str]]] = []
    for key in sorted(by_sequence):
        interval_rows = sorted(
            by_sequence[key],
            key=lambda r: (int(r["start_i"]), int(r["end_i"]), -score(r["score"])),
        )
        current: list[dict[str, str]] = []
        current_end = -1
        for row in interval_rows:
            start, end = int(row["start_i"]), int(row["end_i"])
            if current and start > current_end:
                clusters.append(current)
                current = []
            current.append(row)
            current_end = max(current_end, end)
        if current:
            clusters.append(current)

    # Stable IDs make downstream joins and plots reproducible.
    clusters.sort(key=lambda c: (c[0]["assembly"], c[0]["contig"], c[0]["strand"], int(c[0]["start_i"])))
    locus_rows: list[list[object]] = []
    hit_to_locus: dict[int, str] = {}
    for number, cluster in enumerate(clusters, 1):
        first = cluster[0]
        assembly, contig, strand = first["assembly"], first["contig"], first["strand"]
        start = min(int(r["start_i"]) for r in cluster)
        end = max(int(r["end_i"]) for r in cluster)
        locus_id = f"{assembly}|{contig}|{start}-{end}|{strand}|L{number:06d}"
        best = max(cluster, key=lambda r: (score(r["score"]), -evalue(r["E-value"]), r["accession"]))
        accessions = sorted({r["accession"] for r in cluster})
        families = sorted({r["family"] for r in cluster})
        clans = sorted({r["clan"] for r in cluster if r["clan"] != "-"})
        trunc_states = sorted({r["trunc"] for r in cluster}, key=("no", "5'", "3'", "5'&3'").index)
        olp_states = sorted({r["olp"] for r in cluster})
        for r in cluster:
            hit_to_locus[int(r["_row_id"])] = locus_id
        locus_rows.append([
            locus_id, assembly, species.get(assembly, ""), contig, strand, start, end, end - start + 1,
            len(cluster), len(accessions), ";".join(accessions), ";".join(families), ";".join(clans),
            best["accession"], best["family"], best["score"], best["E-value"],
            ";".join(trunc_states), ";".join(olp_states),
            sum(r["trunc"] == "no" for r in cluster),
            sum(r["trunc"] != "no" for r in cluster),
        ])

    locus_header = [
        "locus_id", "assembly", "species_ncbi", "contig", "strand", "start", "end", "locus_length",
        "raw_hit_count", "family_count", "accessions", "families", "clans", "best_accession",
        "best_family", "best_score", "best_E-value", "trunc_states", "olp_states", "full_hit_count",
        "truncated_hit_count",
    ]
    write_tsv(out_dir / "rfam_hits_nonredundant.tsv", locus_header, locus_rows)

    # Add the stable locus ID to every accepted row for auditability.
    enriched_header = list(rows[0])
    # Internal helper fields are intentionally excluded from the exported raw-hit view.
    enriched_header = [h for h in enriched_header if h not in ("start_i", "end_i", "_row_id")]
    enriched_header += ["locus_id", "species_ncbi", "contig_edge"]
    enriched_rows: list[list[object]] = []
    truncated_rows: list[list[object]] = []
    for row in rows:
        locus_id = hit_to_locus[int(row["_row_id"])]
        seq_len = int(row["seq_len"])
        start, end = int(row["start_i"]), int(row["end_i"])
        edge = "start" if start <= 1 else ""
        if end >= seq_len:
            edge = "both" if edge else "end"
        values = [row.get(h, "") for h in enriched_header[:-3]] + [locus_id, species.get(row["assembly"], ""), edge]
        enriched_rows.append(values)
        if row["trunc"] != "no":
            truncated_rows.append(values)
    write_tsv(out_dir / "rfam_hits_with_locus.tsv", enriched_header, enriched_rows)
    write_tsv(out_dir / "rfam_truncated_hits.tsv", enriched_header, truncated_rows)

    # Family-by-assembly summaries use every accepted hit.  A family is present
    # once per assembly, while copy number is the number of non-overlapping
    # loci containing that accession.
    family_assembly: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        family_assembly[(row["assembly"], row["accession"])].append(row)
    fam_rows: list[list[object]] = []
    all_accessions = sorted({r["accession"] for r in rows})
    fam_name = {r["accession"]: r["family"] for r in rows}
    for (assembly, accession), hit_group in sorted(family_assembly.items()):
        loci = {hit_to_locus[int(r["_row_id"])] for r in hit_group}
        trunc = Counter(r["trunc"] for r in hit_group)
        states = sorted(trunc, key=("no", "5'", "3'", "5'&3'").index)
        fam_rows.append([
            assembly, species.get(assembly, ""), accession, fam_name[accession],
            len(hit_group), len(loci), trunc["no"], sum(v for k, v in trunc.items() if k != "no"),
            ";".join(states),
        ])
    write_tsv(out_dir / "rfam_family_assembly_long.tsv",
              ["assembly", "species_ncbi", "accession", "family", "accepted_hit_count", "locus_count",
               "full_hit_count", "truncated_hit_count", "trunc_states"], fam_rows)

    # One row per assembly and one row per family are convenient for QC plots
    # and keep raw-hit counts separate from coordinate-level locus counts.
    assembly_loci: dict[str, set[str]] = defaultdict(set)
    for locus in locus_rows:
        assembly_loci[str(locus[1])].add(str(locus[0]))
    assembly_groups: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        assembly_groups[row["assembly"]].append(row)
    assembly_rows: list[list[object]] = []
    for assembly in sorted(assembly_groups):
        group = assembly_groups[assembly]
        assembly_rows.append([
            assembly, species.get(assembly, ""), assembly_qc.get(assembly, {}).get("assembly_level", ""),
            len(group), len(assembly_loci[assembly]), len({r["accession"] for r in group}),
            sum(r["trunc"] == "no" for r in group), sum(r["trunc"] != "no" for r in group),
            sum(r["olp"] != "*" for r in group),
        ])
    write_tsv(out_dir / "rfam_assembly_summary.tsv",
              ["assembly", "species_ncbi", "assembly_level", "accepted_hit_count", "nonredundant_locus_count", "family_count",
               "full_hit_count", "truncated_hit_count", "overlapping_hit_count"], assembly_rows)

    family_groups: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        family_groups[row["accession"]].append(row)
    family_rows: list[list[object]] = []
    for accession in sorted(family_groups):
        group = family_groups[accession]
        family_rows.append([
            accession, group[0]["family"], group[0]["clan"], len(group),
            len({r["assembly"] for r in group}), len({hit_to_locus[int(r["_row_id"])] for r in group}),
            sum(r["trunc"] == "no" for r in group), sum(r["trunc"] != "no" for r in group),
        ])
    write_tsv(out_dir / "rfam_family_summary.tsv",
              ["accession", "family", "clan", "accepted_hit_count", "assembly_count", "locus_count",
               "full_hit_count", "truncated_hit_count"], family_rows)

    matrix_rows: list[list[object]] = []
    assemblies = sorted({r["assembly"] for r in rows})
    present = {(r["assembly"], r["accession"]) for r in rows}
    for assembly in assemblies:
        matrix_rows.append([assembly, species.get(assembly, "")] + [1 if (assembly, a) in present else 0 for a in all_accessions])
    write_tsv(out_dir / "rfam_family_presence_absence.tsv", ["assembly", "species_ncbi"] + all_accessions, matrix_rows)

    # BED is built from the coordinate-level loci, which is useful as a known-
    # RNA mask and avoids repeated overlapping rows.
    bed_rows: list[list[object]] = []
    for row in locus_rows:
        locus_id, assembly, _, contig, strand, start, end, _, _, _, accessions, _, _, _, _, best_score, _, trunc_states, _, _, _ = row
        bed_score = max(0, min(1000, int(round(float(best_score)))))
        bed_rows.append([contig, int(start) - 1, int(end), locus_id, bed_score, strand, assembly, accessions, trunc_states])
    write_tsv(out_dir / "rfam_known_regions.bed",
              ["contig", "start0", "end", "locus_id", "score", "strand", "assembly", "accessions", "trunc_states"], bed_rows)

    # Compact counts for the report and plots.
    trunc_counts = Counter(r["trunc"] for r in rows)
    olp_counts = Counter(r["olp"] for r in rows)
    summary = [
        ["input_hits", len(rows)],
        ["nonredundant_loci", len(locus_rows)],
        ["assemblies", len(assemblies)],
        ["families", len(all_accessions)],
        ["full_hits", trunc_counts["no"]],
        ["truncated_hits", sum(v for k, v in trunc_counts.items() if k != "no")],
        ["trunc_no", trunc_counts["no"]],
        ["trunc_5prime", trunc_counts["5'"]],
        ["trunc_3prime", trunc_counts["3'"]],
        ["trunc_both", trunc_counts["5'&3'"]],
        ["olp_none", olp_counts["*"]],
        ["olp_any", sum(v for k, v in olp_counts.items() if k != "*")],
    ]
    write_tsv(out_dir / "rfam_nonredundant_summary.tsv", ["metric", "value"], summary)
    print(f"accepted hits={len(rows)} nonredundant loci={len(locus_rows)} assemblies={len(assemblies)} families={len(all_accessions)}")


if __name__ == "__main__":
    main()
