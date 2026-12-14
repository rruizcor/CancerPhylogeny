#!/usr/bin/env python3
"""Compute research-only GI from supplied WES copy-number segments.

This is a file adapter, not a WES/WTS CNV caller or atlas projection. The
calculation belongs exclusively to cbio-refkb's shared genomic_index module.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import asdict
import hashlib
import json
import os
from pathlib import Path
import tempfile

import refkb.genomic_index as gi_core
from refkb.genomic_index import GIConfig, MaskInterval, Segment, compute_genomic_index


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_masks(path: Path) -> list[MaskInterval]:
    result = []
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                raise ValueError("mask must be a BED with at least three columns")
            result.append(MaskInterval(f[0], int(f[1]), int(f[2])))
    if not result:
        raise ValueError("mask BED is empty")
    return result


def read_segments(path: Path, args: argparse.Namespace) -> list[Segment]:
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        required = {"sample", "chrom", "start", "end"}
        required.add("total_cn" if args.mode == "absolute_cn" else "segment_mean")
        if args.min_probes is not None:
            required.add("num_probes")
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError("missing required columns: " + ", ".join(sorted(required - set(reader.fieldnames or []))))
        segments = []
        for row in reader:
            if row["sample"] != args.sample:
                raise ValueError("all segment sample values must equal --sample")
            start, end = int(row["start"]), int(row["end"])
            if args.coordinates == "1-based-inclusive":
                start -= 1
            probes = int(row["num_probes"]) if args.min_probes is not None else None
            if args.mode == "absolute_cn":
                segments.append(Segment(row["chrom"], start, end, total_cn=float(row["total_cn"]), probes=probes))
            else:
                segments.append(Segment(row["chrom"], start, end, log2_ratio=float(row["segment_mean"]), probes=probes))
    if not segments:
        raise ValueError("segment table is empty")
    return segments


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--segments", type=Path, required=True)
    parser.add_argument("--mask-bed", type=Path, required=True)
    parser.add_argument("--genome-build", choices=("GRCh37", "GRCh38"), required=True)
    parser.add_argument("--mask-build", choices=("GRCh37", "GRCh38"), required=True)
    parser.add_argument("--coordinates", choices=("1-based-inclusive", "0-based-half-open"), required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--mode", choices=("log2", "log2_purity_adjusted", "absolute_cn"), default="log2")
    parser.add_argument("--purity", type=float)
    parser.add_argument("--ploidy", type=float)
    parser.add_argument("--gain-threshold", type=float, default=0.25)
    parser.add_argument("--loss-threshold", type=float, default=-0.25)
    probes = parser.add_mutually_exclusive_group(required=True)
    probes.add_argument("--min-probes", type=int)
    probes.add_argument("--no-probe-filter", action="store_true")
    parser.add_argument("--min-size", type=int, default=0)
    parser.add_argument("--no-merge", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        if args.genome_build != args.mask_build:
            raise ValueError("segment and mask genome builds do not match")
        if args.out.resolve() in {args.segments.resolve(), args.mask_bed.resolve()}:
            raise ValueError("output cannot overwrite an input")
        cfg = GIConfig(mode=args.mode, gain_threshold=args.gain_threshold,
                       loss_threshold=args.loss_threshold, min_probes=args.min_probes,
                       min_size=args.min_size, merge=not args.no_merge, autosomes_only=True)
        result = asdict(compute_genomic_index(read_segments(args.segments, args), read_masks(args.mask_bed),
                                              cfg, purity=args.purity, ploidy=args.ploidy))
        # Exome coverage does not establish a genome-wide callable denominator.
        result["fraction_genome_altered"] = None
        result["covered_bases"] = None
        result["altered_bases"] = None
        result["qc_flags"] = list(result["qc_flags"]) + ["research_only", "exome_fga_unavailable",
                                                           "array_cutoffs_not_validated_for_wes"]
        payload = {"sample": args.sample, "research_only": True, "genome_build": args.genome_build,
                   "mask_build": args.mask_build, "input_coordinates": args.coordinates,
                   "mask_coordinates": "0-based-half-open", "parameters": asdict(cfg),
                   "purity": args.purity, "ploidy": args.ploidy,
                   "segments_sha256": digest(args.segments), "mask_sha256": digest(args.mask_bed),
                   "gi_core_sha256": digest(Path(gi_core.__file__)), **result}
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(mode="w", dir=args.out.parent, delete=False, encoding="utf-8") as stream:
            temp = Path(stream.name)
            json.dump(payload, stream, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n")
        os.replace(temp, args.out)
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(2, f"GI not produced: {exc}\n")


if __name__ == "__main__":
    main()
