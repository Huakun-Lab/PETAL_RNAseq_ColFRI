#!/usr/bin/env python3
"""Per-base sense-strand coverage across the VIN3 (AT5G57380) locus.

Writes the table Figure 5a reads. One row per sample and covered position;
positions with zero depth are omitted, which removes about 90% of the rows.

The window is 2.5 kb wider than the annotation on either side. The annotated
span of AT5G57380.1 is 23,246,395-23,249,504, so a window matching the
annotation would leave no margin and any transcription start or end lying
outside the annotation would be invisible.

Counting conventions
  * the libraries are reverse-stranded (ISR, dUTP / fr-firststrand): the
    fragment strand is the alignment strand of read 2, with read 1 reversed
  * primary alignments only, MAPQ 255 (uniquely mapping by STAR); secondary,
    supplementary, duplicate, QC-failed and unmapped records are excluded
  * counting is per fragment: the aligned blocks of the two mates of one
    read name are unioned before they are added, so a position covered by
    both mates is counted once
  * only fragments on the sense strand of VIN3 (the minus strand) are kept

Input BAMs are the cleaned ones written by remove_foreign_reads.py, not the
raw alignments, because the shipped table was produced that way.

Usage:
  python lib/vin3_coverage.py --samples samples.tsv --bamdir <cleaned bam dir> \
      --outdir <dir> [--keep-genotype Col-FRI]
"""
import argparse
import collections
import csv
import gzip
import os
import sys

import pysam

CHROM = "Chr5"
WIN_START = 23_243_000          # 1-based inclusive
WIN_END = 23_252_000            # 1-based inclusive
GENE_STRAND = "-"               # AT5G57380 is on the minus strand


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--samples", required=True, help="samples.tsv")
    p.add_argument("--bamdir", required=True,
                   help="directory of cleaned, indexed BAMs, one per sample")
    p.add_argument("--outdir", required=True)
    p.add_argument("--keep-genotype", default="Col-FRI",
                   help="keep only samples of this genotype; '' keeps all")
    return p.parse_args()


def load_samples(path, keep_genotype):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if keep_genotype:
        rows = [r for r in rows if r["genotype"] == keep_genotype]
    return rows


def frag_strand(read):
    """ISR: the fragment strand is read 2's alignment strand, read 1 reversed."""
    if read.is_read2:
        return "-" if read.is_reverse else "+"
    return "+" if read.is_reverse else "-"


def keep(read):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        return False
    if read.is_duplicate or read.is_qcfail:
        return False
    if read.mapping_quality != 255:
        return False
    return True


def scan(bam_path):
    """Per-base fragment-level depth over the window, as a Counter."""
    depth = collections.Counter()
    # read name -> set of positions this fragment covers, so that mates
    # overlapping each other are not counted twice
    frag_blocks = collections.defaultdict(set)

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(CHROM, WIN_START - 1, WIN_END):
            if not keep(read):
                continue
            if frag_strand(read) != GENE_STRAND:
                continue
            qn = read.query_name
            for bstart, bend in read.get_blocks():          # 0-based half-open
                for pos in range(bstart + 1, bend + 1):     # to 1-based
                    if WIN_START <= pos <= WIN_END:
                        frag_blocks[qn].add(pos)

    for positions in frag_blocks.values():
        for pos in positions:
            depth[pos] += 1
    return depth


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    samples = load_samples(args.samples, args.keep_genotype)
    print("[INFO] window %s:%s-%s (%s bp), %d samples"
          % (CHROM, format(WIN_START, ","), format(WIN_END, ","),
             format(WIN_END - WIN_START + 1, ","), len(samples)), flush=True)

    rows = []
    for s in samples:
        samp = s["sample"]
        bam = os.path.join(args.bamdir, "%s.bam" % samp)
        if not os.path.exists(bam):
            print("[WARN] missing BAM: %s" % bam, file=sys.stderr)
            continue
        depth = scan(bam)
        covered = sum(1 for d in depth.values() if d > 0)
        print("[OK] %-8s covered_bases=%6d max_depth=%6d"
              % (samp, covered, max(depth.values()) if depth else 0), flush=True)

        for pos in range(WIN_START, WIN_END + 1):
            d = depth.get(pos, 0)
            if d:
                rows.append({"sample": samp, "compartment": s["compartment"],
                             "genotype": s["genotype"], "treatment": s["treatment"],
                             "rep": s["rep"], "pos": pos, "depth": d})

    if not rows:
        sys.exit("[FATAL] no coverage collected")

    out = os.path.join(args.outdir, "VIN3_locus_coverage_per_sample.tsv.gz")
    with gzip.open(out, "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print("[OK] %s  (%d rows)" % (out, len(rows)))


if __name__ == "__main__":
    main()
