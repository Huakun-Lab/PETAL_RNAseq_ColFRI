#!/usr/bin/env python3
"""Drop whole fragments that carry T-DNA sequence, and write cleaned locus BAMs.

A fragment is dropped, together with its mate, if either test fires:

  1. The read SEQ, soft-clipped bases included, contains any 20-mer of the
     foreign 99-mer, on either strand, matched exactly.

  2. A soft-clipped segment of at least 8 nt matches the foreign sequence,
     allowing mismatches up to the threshold in tol():

     2a Anchored: the clip is on the left and the alignment starts exactly at
        the junction base, 23,248,624. The last base of such a segment must
        abut the junction, so there is only one candidate placement, the last
        L bases of the plus-strand foreign sequence. Nothing slides, so even
        an 8-11 nt tail can be matched with mismatches allowed and still be
        safe: the chance of a random hit is about 0.04%.

     2b Unanchored: a clip anywhere else. The segment is allowed to slide
        along the foreign sequence, but L must then be at least 12. At L = 8,
        sliding with one mismatch allowed hits at random about 7% of the time,
        which is far too high; at L >= 12 it falls to about 0.04%. Unanchored
        segments of 8-11 nt are therefore only accepted on an exact substring.

This filter can only remove fragments that prove they carry foreign sequence.
A fragment of a chimeric transcript that lies entirely upstream of the
breakpoint and never crosses the junction is indistinguishable in sequence
from an ordinary unspliced precursor, so it cannot be removed. Some residue
is expected and is not evidence against the filter.

The filter is a safeguard against transgene-derived reads at this locus. For
the Col-FRI libraries deposited here it removes essentially no reads; it is
kept because the coverage tables in data/ were produced through it.
"""
import argparse, csv, os
import pysam

CHROM = "Chr5"
WIN_LO, WIN_HI = 23_240_000, 23_255_000
K = 20
MIN_CLIP = 8
BP = 23_248_624                      # the known junction base; left clips anchor here

FOREIGN = ("AAAGAAAACGGGAAACCTCAGAACTGTCACTTCATGTCCGGGAAATCTACATGGATCAGCAA"
           "TGAGTATGATGGTCAATATGGAGGAAAAGAAAGAGTA")   # transcript orientation

COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
rc = lambda s: "".join(COMP.get(c, "N") for c in reversed(s))

FOREIGN_RC = rc(FOREIGN)             # plus-strand orientation; its last base abuts BP

KMERS = set()
for i in range(len(FOREIGN) - K + 1):
    KMERS.add(FOREIGN[i:i + K])
    KMERS.add(rc(FOREIGN[i:i + K]))


def tol(L):
    """Mismatches allowed: about 15% of the length, floor 1, ceiling 3."""
    return min(3, max(1, int(round(L * 0.15))))


def has_foreign(seq):
    if not seq:
        return False
    seq = seq.upper()
    for i in range(len(seq) - K + 1):
        if seq[i:i + K] in KMERS:
            return True
    return False


def best_mm(g, ref):
    """Slide g along ref, return the fewest mismatches over placements of g
    that lie entirely inside ref."""
    L = len(g)
    if L > len(ref):
        return 10 ** 6
    best = 10 ** 6
    for i in range(len(ref) - L + 1):
        mm = 0
        for x, y in zip(g, ref[i:i + L]):
            if x != y:
                mm += 1
                if mm >= best:
                    break
        if mm < best:
            best = mm
            if best == 0:
                break
    return best


def clip_is_foreign(r):
    c = r.cigartuples
    seq = r.query_sequence
    if not c or not seq:
        return False
    seq = seq.upper()
    segs = []
    if c[0][0] == 4 and c[0][1] >= MIN_CLIP:
        anchored = (r.reference_start + 1 == BP)
        segs.append((seq[:c[0][1]], anchored))
    if c[-1][0] == 4 and c[-1][1] >= MIN_CLIP:
        segs.append((seq[-c[-1][1]:], False))

    for g, anchored in segs:
        L = len(g)
        if anchored and L <= len(FOREIGN_RC):
            # the only candidate placement: the last L bases of the plus strand
            ref = FOREIGN_RC[-L:]
            if sum(1 for x, y in zip(g, ref) if x != y) <= tol(L):
                return True
        if L >= 12:
            if best_mm(g, FOREIGN) <= tol(L) or best_mm(g, FOREIGN_RC) <= tol(L):
                return True
        else:
            if g in FOREIGN or g in FOREIGN_RC:
                return True
    return False


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--samples", required=True)
    p.add_argument("--bamdir", required=True)
    p.add_argument("--outdir", required=True)
    a = p.parse_args()

    bamout = os.path.join(a.outdir, "bam")
    os.makedirs(bamout, exist_ok=True)

    rows = list(csv.DictReader(open(a.samples), delimiter="\t"))
    for s in rows:
        src = os.path.join(a.bamdir, s["sample"] + ".bam")
        if not os.path.exists(src):
            continue
        bad = set()
        n_reads = 0
        with pysam.AlignmentFile(src, "rb") as bam:
            for r in bam.fetch(CHROM, WIN_LO - 1, WIN_HI):
                n_reads += 1
                if has_foreign(r.query_sequence) or clip_is_foreign(r):
                    bad.add(r.query_name)

        dst = os.path.join(bamout, s["sample"] + ".bam")
        dropped = 0
        with pysam.AlignmentFile(src, "rb") as bam:
            hdr = bam.header.to_dict()
            with pysam.AlignmentFile(dst, "wb", header=hdr) as out:
                for r in bam.fetch(CHROM, WIN_LO - 1, WIN_HI):
                    if r.query_name in bad:
                        dropped += 1
                        continue
                    out.write(r)
        pysam.index(dst)
        print("  %-9s %-11s %-4s %-10s  reads %6d  foreign-fragments %4d  "
              "reads dropped %4d (%.3f%%)"
              % (s["sample"], s["genotype"], s["treatment"], s["compartment"],
                 n_reads, len(bad), dropped,
                 100.0 * dropped / n_reads if n_reads else 0))

    print("[OK] cleaned BAMs in", bamout)


if __name__ == "__main__":
    main()
