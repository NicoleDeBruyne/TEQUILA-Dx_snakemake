# 11A - positions in panel genes where many reads are soft-clipped at the same base with the same sequence
#
# One pass over the BAM:
#   1. soft clips of at least --min-clip bases on primary reads
#   2. a clip with oligo(dT) or TSO priming (real or artifact, we don't care which) within the --min-clip bases
#      next to the alignment is dropped: an insertion needs at least --min-clip bases of its own sequence
#   3. a site (chrom, base, side) needs at least --min-reads remaining clips, making up at least --min-fraction of
#      the reads covering that base
#   4. the clips at a site have to share a sequence: median identity of the --clip-len bases next to the
#      breakpoint to the most typical clip (medoid) of at least --min-identity
#   (rule _11B then drops sites that too many other samples of the same type have; --present-outfile lists the
#   weaker positions it uses for that)
# Every site that passes 1-3 is written, with pass_identity saying whether it also passes 4.
# Timings for each stage go to --timing-outfile.

import argparse
import os
import time
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
import pysam

SITE_COLS = ["sample", "gene", "chrom", "pos", "side", "n_clipped", "depth", "clip_fraction", "n_terminating",
             "terminating_fraction",
             "median_clip_len", "max_clip_len", "median_identity", "pass_identity", "medoid_clip",
             "repeat_score", "repeat_unit", "simple_repeat",
             "n_clip_unaligned", "n_clip_local", "n_clip_distal", "local_fraction"]
MEDOID_MAX = 20  # the medoid is picked from at most this many clips (the first ones at the site)


def parse_args():
    p = argparse.ArgumentParser(description="Find positions with recurrent soft clips in panel genes.")
    p.add_argument("--sample", required=True)
    p.add_argument("--bam", required=True, help="Untrimmed long-read BAM (TSO and poly(A) still soft-clipped).")
    p.add_argument("--bed", required=True, help="Panel BED; column 4 is the gene symbol.")
    p.add_argument("--genes", nargs="*", default=[], help="Only these genes (default: every gene in --bed).")
    p.add_argument("--min-clip", type=int, default=50)
    p.add_argument("--adapter-window", type=int, default=50,
                   help="A clip is priming if oligo(dT) or TSO occurs in this many clipped bases next to the alignment.")
    p.add_argument("--min-terminating-fraction", type=float, default=0.9,
                   help="Of the reads whose alignment ends at the base (on that side), at least this fraction must have a "
                        "qualifying clip; otherwise the base is mostly a normal read end (e.g. a transcript end).")
    p.add_argument("--min-reads", type=int, default=10)
    p.add_argument("--min-fraction", type=float, default=0.2)
    p.add_argument("--min-identity", type=float, default=0.75)
    p.add_argument("--present-min-reads", type=int, default=2)
    p.add_argument("--present-fraction", type=float, default=0.05,
                   help="Positions with at least --present-min-reads clips and this clipped fraction go to "
                        "--present-outfile; rule _11B uses them to count how many other samples have a site.")
    p.add_argument("--repeat-score", type=float, default=0.75,
                   help="Sites whose medoid clip is at least this repetitive are annotated simple_repeat=True "
                        "(annotation only; nothing is removed).")
    p.add_argument("--clip-len", type=int, default=50, help="Clipped bases next to the breakpoint compared.")
    p.add_argument("--nta-nuc", default="G")
    p.add_argument("--fwd-tso-seq", default="AAGCAGTGGTATCAACGCAGAGTACAT")
    p.add_argument("--sites-outfile", required=True)
    p.add_argument("--present-outfile", required=True)
    p.add_argument("--timing-outfile", required=True)
    return p.parse_args()


def load_regions(bed, genes):
    """merged intervals per chrom, each tagged with the gene name(s) in it"""
    by_chrom = defaultdict(list)
    with open(bed) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if genes and f[3] not in genes:
                continue
            by_chrom[f[0]].append((int(f[1]), int(f[2]), f[3]))
    regions = []
    for chrom, ivs in by_chrom.items():
        cur = None
        for s, e, g in sorted(ivs):
            if cur and s <= cur[2]:
                cur[2] = max(cur[2], e)
                if g not in cur[3]:
                    cur[3].append(g)
                continue
            if cur:
                regions.append((cur[0], cur[1], cur[2], ",".join(cur[3])))
            cur = [chrom, s, e, [g]]
        if cur:
            regions.append((cur[0], cur[1], cur[2], ",".join(cur[3])))
    return regions


# ---- priming check, from the old read-end classifier (without the real / artifact split) ----
def _complement(s):
    return s.translate(str.maketrans("ATCGatcg", "TAGCtagc"))


def _variants_1mm(m):
    """m with up to one substitution, deletion or insertion (nanopore reads aren't that clean)"""
    b = "ATCG"
    n = len(m)
    return ([m[:i] + x + m[i + 1:] for i in range(n) for x in b if x != m[i]] +
            [m[:i] + m[i + 1:] for i in range(1, n - 1)] +
            [m[:i] + x + m[i:] for i in range(1, n) for x in b] + [m])


def build_tso_patterns(nta, tso):
    """In reference orientation a read is TSO + GGG + cDNA + poly(A), or the reverse complement of that, so the
    TSO next to an alignment is either TSO + GGG at the end of a left clip, or CCC + revcomp(TSO) at the start of a
    right clip. (The old classifier also tried the reversed-only and complemented-only TSO, which no read
    contains; with one edit allowed those matched ordinary sequence such as ASPA's SVA clip, GGTACTG.)"""
    cnta, rc = _complement(nta), _complement(tso)[::-1]
    P = {"exact_fwd": tso + nta * 3, "exact_rcmp": cnta * 3 + rc}
    lead = {s + nta * k for s in _variants_1mm(tso[-6:]) for k in range(2, 6)}
    trail = {cnta * k + s for s in _variants_1mm(rc[:6]) for k in range(2, 6)}
    P["lead"], P["trail"] = defaultdict(set), defaultdict(set)
    for p in lead:
        P["lead"][len(p)].add(p)
    for p in trail:
        P["trail"][len(p)].add(p)
    # left clips are read outward from the alignment (reversed), so their patterns are reversed too
    P["lead_out"] = defaultdict(set)
    for p in lead:
        P["lead_out"][len(p)].add(p[::-1])
    # any exact 12-base piece of the TSO, in either orientation, anywhere in the window (chimeric and
    # concatenated reads put a TSO in the "wrong" orientation inside clips; 12-mers essentially never occur by chance)
    P["tso_kmers"] = {x[i:i + 12] for x in (tso, rc) for i in range(len(x) - 11)}
    return P


def is_priming(sc, left, P, max_offset):
    """sc = the whole soft clip in read orientation; left = clip before the alignment. The adapter may start up to
    max_offset bases from the alignment (the aligner often leaves a few read bases unaligned before it)"""
    # read outward from the alignment, so the bases next to it come first
    out = sc[::-1] if left else sc
    for k in range(max_offset + 1):
        # oligo(dT): 8 of 10 bases are A, or are T
        frag = out[k:k + 10]
        if len(frag) == 10 and (frag.count("A") >= 8 or frag.count("T") >= 8):
            return True
        # TSO: the end of the TSO (+ non-templated G's), up to one edit
        for n, pats in (P["lead_out"] if left else P["trail"]).items():
            if len(out) >= k + n and out[k:k + n] in pats:
                return True
    # TSO in either orientation anywhere in the window (read orientation; the window is the bases next to the
    # alignment)
    window = (sc[-(max_offset + 10):] if left else sc[:max_offset + 10])
    if any(window[i:i + 12] in P["tso_kmers"] for i in range(len(window) - 11)):
        return True
    # the old classifier's TSO artifacts: the 6 bases right next to the alignment are a stretch of TSO + GGG
    # (only at offset 0: a 6-mer anywhere in the first 10 bases would match genomic sequence too often)
    if len(sc) >= 6:
        anchor = sc[-6:] if left else sc[:6]
        keys = ("exact_fwd",) if left else ("exact_rcmp",)
        if any(anchor in P[k] for k in keys):
            return True
    return False


# ---- simple-repeat annotation (not a filter) ----
REPEAT_MAX_PERIOD = 25  # unit lengths tried: microsatellites (1-6 bp) up to short tandem repeats
REPEAT_WINDOW = 24      # bases that have to be repetitive


def repeat_score(seq, min_score):
    """how repetitive the clip is: for each unit length k, the fraction of bases equal to the base k further on,
    in the most repetitive REPEAT_WINDOW-base stretch. Returns (best score, the shortest unit reaching min_score,
    or the best unit if none does, and that unit's sequence). Random 50-bp clips score at most ~0.7, a CA
    repeat 1.0"""
    best, best_k = 0.0, 0
    first_k = None
    for k in range(1, REPEAT_MAX_PERIOD + 1):
        m = [seq[i] == seq[i + k] for i in range(len(seq) - k)]
        if len(m) < REPEAT_WINDOW:
            break
        run = sum(m[:REPEAT_WINDOW])
        top, top_at = run, 0
        for i in range(REPEAT_WINDOW, len(m)):
            run += m[i] - m[i - REPEAT_WINDOW]
            if run > top:
                top, top_at = run, i - REPEAT_WINDOW + 1
        sc = top / REPEAT_WINDOW
        if sc > best:
            best, best_k, best_at = sc, k, top_at
        if first_k is None and sc >= min_score:
            first_k, first_at = k, top_at
    k, at = (first_k, first_at) if first_k else (best_k, best_at if best_k else 0)
    return round(best, 3), k, seq[at:at + k] if k else ""


# ---- recurrence ----
def levenshtein(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i] + [0] * len(b)
        for j, cb in enumerate(b, 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb))
        prev = cur
    return prev[-1]


LOCAL_BP = 100_000  # a clip whose supplementary alignment is this close (same chromosome) is "local"


def sa_class(r, chrom, pos):
    """where the clipped part of read r aligns, from minimap2's SA tag: unaligned (no SA), local (same chromosome,
    within LOCAL_BP: an unannotated junction, deletion or duplication nearby) or distal (anywhere else)"""
    if not r.has_tag("SA"):
        return "unaligned"
    for sa in str(r.get_tag("SA")).rstrip(";").split(";"):
        f = sa.split(",")
        if len(f) > 1 and f[0] == chrom and abs(int(f[1]) - pos) <= LOCAL_BP:
            return "local"
    return "distal"


def identity(a, b):
    return 1 - levenshtein(a, b) / max(len(a), len(b), 1)


def recurrence(clips):
    """median identity of every clip to the medoid (the clip, among the first MEDOID_MAX, most similar to the
    others). Two noisy reads compared with each other score lower than a read against a consensus"""
    ref = clips[:MEDOID_MAX]
    sims = np.zeros((len(ref), len(ref)))
    for i in range(len(ref)):
        for j in range(i + 1, len(ref)):
            sims[i, j] = sims[j, i] = identity(ref[i], ref[j])
    m = int(np.argmax(sims.sum(axis=1)))
    medoid = ref[m]
    return round(float(np.median([1.0 if k == m else identity(medoid, c) for k, c in enumerate(clips)])), 4), medoid


def main():
    a = parse_args()
    t0 = time.time()
    timing = Counter()
    regions = load_regions(a.bed, set(a.genes))
    P = build_tso_patterns(a.nta_nuc, a.fwd_tso_seq)
    # a clip is priming if oligo(dT) or TSO occurs in the --min-clip bases next to the alignment: a 10-base
    # poly(A) window or a TSO pattern may start up to min_clip - 10 bases out, so it lies within those bases
    adapter_offset = max(a.adapter_window - 10, 0)
    timing["setup"] = time.time() - t0

    rows, present = [], []
    n = Counter()
    with pysam.AlignmentFile(a.bam, "rb") as bam:
        refs = set(bam.references)
        for chrom, start, end, gene in regions:
            if chrom not in refs:
                continue
            t = t_region = time.time()
            starts, ends = [], []
            clips = defaultdict(list)  # (base, side) -> [(clip next to the breakpoint, full clip length)]
            for r in bam.fetch(chrom, start, end):
                if r.flag & 0x904 or not r.cigartuples:
                    continue
                rs, re_ = r.reference_start, r.reference_end
                starts.append(rs)
                ends.append(re_)
                c0, c1 = r.cigartuples[0], r.cigartuples[-1]
                lclip = c0[1] if c0[0] == 4 else 0
                rclip = c1[1] if c1[0] == 4 else 0
                if lclip < a.min_clip and rclip < a.min_clip:
                    continue
                q = r.query_sequence
                if q is None:
                    continue
                tp = time.time()
                # a site belongs to the region holding its base, so reads spanning two regions aren't counted twice.
                # clips are kept reading outward from the breakpoint (left clips reversed)
                if lclip >= a.min_clip and start <= rs < end:
                    sc = q[:lclip]
                    n["clips_ge_min"] += 1
                    if is_priming(sc, True, P, adapter_offset):
                        n["priming_dropped"] += 1
                    else:
                        clips[(rs, "left")].append((sc[::-1][:a.clip_len], lclip, sa_class(r, chrom, rs + 1)))
                if rclip >= a.min_clip and start <= re_ - 1 < end:
                    sc = q[len(q) - rclip:]
                    n["clips_ge_min"] += 1
                    if is_priming(sc, False, P, adapter_offset):
                        n["priming_dropped"] += 1
                    else:
                        clips[(re_ - 1, "right")].append((sc[:a.clip_len], rclip, sa_class(r, chrom, re_)))
                timing["priming_check"] += time.time() - tp
            n["reads"] += len(starts)
            timing["read_bam"] += time.time() - t  # includes priming_check

            t = time.time()
            s_arr, e_arr = np.sort(starts), np.sort(ends)
            for (base, side), group in clips.items():
                if len(group) < min(a.min_reads, a.present_min_reads):
                    continue
                depth = int(np.searchsorted(s_arr, base, side="right") - np.searchsorted(e_arr, base, side="right"))
                frac = len(group) / max(depth, 1)
                if len(group) >= a.present_min_reads and frac >= a.present_fraction:
                    present.append((a.sample, chrom, base + 1, side, len(group), depth, round(frac, 4)))
                if len(group) < a.min_reads or frac < a.min_fraction:
                    continue
                # reads whose alignment ends at this base on this side, clipped or not
                arr, key = (s_arr, base) if side == "left" else (e_arr, base + 1)
                n_term = int(np.searchsorted(arr, key, side="right") - np.searchsorted(arr, key, side="left"))
                term_frac = len(group) / max(n_term, 1)
                if term_frac < a.min_terminating_fraction:
                    n["sites_mostly_read_ends"] += 1
                    continue
                n["sites_reads_fraction"] += 1
                ti = time.time()
                seqs = [g[0] for g in group]
                ident, medoid = recurrence(seqs)
                timing["identity"] += time.time() - ti
                lens = [g[1] for g in group]
                sa = Counter(g[2] for g in group)
                rsc, _, unit = repeat_score(medoid, a.repeat_score)
                rows.append(dict(sample=a.sample, gene=gene, chrom=chrom, pos=base + 1, side=side,
                                 n_clipped=len(group), depth=depth, clip_fraction=round(frac, 4),
                                 n_terminating=n_term, terminating_fraction=round(term_frac, 4),
                                 median_clip_len=int(np.median(lens)), max_clip_len=max(lens),
                                 median_identity=ident, pass_identity=ident >= a.min_identity,
                                 medoid_clip=medoid[::-1] if side == "left" else medoid,
                                 repeat_score=rsc, repeat_unit=unit[::-1] if side == "left" else unit,
                                 simple_repeat=rsc >= a.repeat_score,
                                 n_clip_unaligned=sa["unaligned"], n_clip_local=sa["local"],
                                 n_clip_distal=sa["distal"],
                                 local_fraction=round(sa["local"] / len(group), 4)))
            timing["find_sites"] += time.time() - t  # includes identity
            print(f"  {chrom}:{start}-{end} {gene}: {len(starts):,} reads, "
                  f"{sum(map(len, clips.values())):,} clips kept, {time.time() - t_region:.1f}s", flush=True)

    out = pd.DataFrame(rows, columns=SITE_COLS).sort_values(["pass_identity", "n_clipped"], ascending=False)
    os.makedirs(os.path.dirname(a.sites_outfile) or ".", exist_ok=True)
    out.to_csv(a.sites_outfile, sep="\t", index=False)
    pd.DataFrame(present, columns=["sample", "chrom", "pos", "side", "n_clipped", "depth", "clip_fraction"]) \
        .to_csv(a.present_outfile, sep="\t", index=False)
    timing["total"] = time.time() - t0
    tm = dict(sample=a.sample, regions=len(regions), reads=n["reads"], clips_ge_min=n["clips_ge_min"],
              priming_dropped=n["priming_dropped"],
              sites_reads_fraction=n["sites_reads_fraction"] + n["sites_mostly_read_ends"],
              sites_terminating=n["sites_reads_fraction"],
              sites=int(out["pass_identity"].sum()) if len(out) else 0,
              **{f"sec_{k}": round(v, 1) for k, v in timing.items()})
    pd.DataFrame([tm]).to_csv(a.timing_outfile, sep="\t", index=False)
    print("\n".join(f"  {k}: {v}" for k, v in tm.items()))


if __name__ == "__main__":
    main()