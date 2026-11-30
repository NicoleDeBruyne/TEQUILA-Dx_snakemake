# 11A - mobile element insertions (MEIs), per sample
#
#   1. in panel genes, every primary read's inserted sequence of at least --min-len bases: insertions in the
#      alignment (CIGAR I) and soft clips at either end
#   2. all of them are aligned with minimap2 to a library of mobile-element consensus sequences (--library,
#      built by make_mei_library.py: Alu, L1, SVA, HERV-K)
#   3. a sequence is an MEI read if its best alignment has at least --min-identity identity over at least --min-aln
#      bases of it
#   4. sites: MEI reads with the same breakpoint (chrom, base), kind (insertion / left clip / right clip) and family.
#      No clustering of nearby breakpoints.
# Per site: family and subfamily, orientation on the genome, where in the element the reads' sequence aligns
# (start / end), supporting reads, the fraction of the reads covering the breakpoint they make up, and record-keeping
# columns (priming next to the alignment, poly(A)/poly(T) at the far end, supplementary alignments, read strand) so
# later filters can be chosen from the data. --reads-outfile keeps one row per MEI read.

import argparse
from array import array
import os
import re
import subprocess
import tempfile
import time
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
import pysam

SITE_COLS = ["sample", "gene", "chrom", "pos", "kind", "family", "subfamily", "orientation", "orientation_fraction",
             "element_start", "element_end", "element_length", "median_identity", "median_seq_len",
             "n_support", "est_support", "bin_reads", "depth", "support_fraction",
             "n_priming", "n_far_polyA", "n_unaligned", "n_local", "n_distal", "n_fwd_reads", "n_rev_reads"]



# ---------- panel regions, oligo(dT)/TSO priming and supplementary-alignment classes ----------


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


LOCAL_BP = 100_000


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


def parse_args():
    p = argparse.ArgumentParser(description="Reads carrying mobile-element sequence (insertions and soft clips).")
    p.add_argument("--sample", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--bed", required=True)
    p.add_argument("--genes", nargs="*", default=[])
    p.add_argument("--library", required=True, help="mobile-element consensus FASTA (>NAME#FAMILY ...)")
    p.add_argument("--min-len", type=int, default=50, help="insertions and soft clips at least this long")
    p.add_argument("--min-identity", type=float, default=0.8)
    p.add_argument("--min-aln", type=int, default=50, help="aligned bases of the read's sequence, at least")
    p.add_argument("--priming-window", type=int, default=50,
                   help="record whether oligo(dT)/TSO priming occurs within this many clip bases next to the alignment")
    p.add_argument("--polya-len", type=int, default=20, help="far-end poly(A)/(T): this many bases, >= 80%% A or T")
    p.add_argument("--nta-nuc", default="G")
    p.add_argument("--fwd-tso-seq", default="AAGCAGTGGTATCAACGCAGAGTACAT")
    p.add_argument("--min-site-reads", type=int, default=3,
                   help="align only events in breakpoint bins with at least this many reads")
    p.add_argument("--site-bin", type=int, default=10, help="breakpoint bin size for --min-site-reads (bases)")
    p.add_argument("--max-reads-per-site", type=int, default=200,
                   help="align at most this many reads per bin; n_support is then scaled up (est_support)")
    p.add_argument("--minimap2", default="minimap2")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--sites-outfile", required=True)
    p.add_argument("--reads-outfile", required=True)
    p.add_argument("--timing-outfile", required=True)
    return p.parse_args()


def far_polya(seq, n):
    """poly(A) or poly(T) at the end of the inserted sequence away from the breakpoint (insertions: either end)"""
    if len(seq) < n:
        return False
    tail = seq[-n:]
    return tail.count("A") >= 0.8 * n or tail.count("T") >= 0.8 * n


def merge_regions(regions):
    """overlapping panel regions merged (genes joined with ','), so no read event is seen twice"""
    out = []
    for chrom, start, end, gene in sorted(regions, key=lambda r: (r[0], r[1])):
        if out and out[-1][0] == chrom and start <= out[-1][2]:
            c, s_, e_, g = out[-1]
            out[-1] = (c, s_, max(e_, end), g if gene in g.split(",") else g + "," + gene)
        else:
            out.append((chrom, start, end, gene))
    return out


def events(r, min_len):
    """(kind, pos, query start, query end) of each soft clip / insertion of at least min_len bases in read r.
    pos: left clip = reference base where the alignment starts (1-based); right clip = last aligned base;
    insertion = reference base before the inserted sequence"""
    cig = r.cigartuples
    qlen = r.query_length
    if cig[0][0] == 4 and cig[0][1] >= min_len:
        yield "left_clip", r.reference_start + 1, 0, cig[0][1]
    if cig[-1][0] == 4 and cig[-1][1] >= min_len:
        yield "right_clip", r.reference_end, qlen - cig[-1][1], qlen
    rp, qp = r.reference_start, 0
    for op, n in cig:
        if op == 1 and n >= min_len:
            yield "insertion", rp, qp, qp + n
        if op in (0, 1, 4, 7, 8):
            qp += n
        if op in (0, 2, 3, 7, 8):
            rp += n


def usable(r):
    return not (r.is_unmapped or r.is_secondary or r.is_supplementary) and r.cigartuples


def collect(a, regions, P):
    """two passes over the panel regions. 1: count reads with a clip/insertion >= --min-len per breakpoint bin
    (--site-bin bases, per kind) and record read spans for depth. 2: keep the events in bins with at least
    --min-site-reads reads (a breakpoint seen in fewer reads can't be called), at most --max-reads-per-site per bin.
    Holding and aligning every clipped read (10-20 million in deep samples) is what made this step take hours."""
    regions = merge_regions(regions)
    b = a.site_bin
    counts = Counter()
    spans = defaultdict(lambda: (array("q"), array("q"), array("q")))
    n_events = 0
    with pysam.AlignmentFile(a.bam) as bam:
        for k_, (chrom, start, end, gene) in enumerate(regions, 1):
            if k_ % 50 == 0:
                print(f"  pass 1: {k_}/{len(regions)} regions, {n_events:,} insertions/soft clips", flush=True)
            for r in bam.fetch(chrom, start, end):
                if not usable(r):
                    continue
                if not (r.is_duplicate or r.is_qcfail):
                    st_, en_, h_ = spans[chrom]
                    st_.append(r.reference_start)
                    en_.append(r.reference_end)
                    h_.append(hash(r.query_name))
                for kind, pos, _, _ in events(r, a.min_len):
                    if start < pos <= end:
                        counts[(chrom, kind, pos // b)] += 1
                        n_events += 1
    keep = {k: n for k, n in counts.items() if n >= a.min_site_reads}
    print(f"{a.sample}: {n_events:,} insertions/soft clips >= {a.min_len} bp in {len(regions)} regions; "
          f"{len(keep):,} of {len(counts):,} {b}-bp breakpoint bins have >= {a.min_site_reads} reads "
          f"({sum(keep.values()):,} events)", flush=True)
    del counts
    recs, taken = [], Counter()
    adapter_offset = max(a.priming_window - 10, 0)
    with pysam.AlignmentFile(a.bam) as bam:
        for chrom, start, end, gene in regions:
            for r in bam.fetch(chrom, start, end):
                if not usable(r):
                    continue
                q = None
                for kind, pos, qs, qe in events(r, a.min_len):
                    key = (chrom, kind, pos // b)
                    if not (start < pos <= end) or key not in keep or taken[key] >= a.max_reads_per_site:
                        continue
                    if q is None:
                        q = r.query_sequence
                        if not q:
                            break
                    taken[key] += 1
                    seq = q[qs:qe]
                    left = kind == "left_clip"
                    rec = dict(read=r.query_name, gene=gene, chrom=chrom, pos=pos, kind=kind, seq=seq,
                               bin_reads=keep[key], _key=key, read_fwd=not r.is_reverse)
                    if kind == "insertion":
                        rec.update(priming=False, sa="",
                                   far_polyA=far_polya(seq, a.polya_len) or far_polya(seq[::-1], a.polya_len))
                    else:
                        rec.update(priming=is_priming(seq, left, P, adapter_offset),
                                   far_polyA=far_polya(seq[::-1] if left else seq, a.polya_len),
                                   sa=sa_class(r, chrom, pos))
                    recs.append(rec)
    for rec in recs:  # reads aligned from the bin, to scale capped bins' support back up
        rec["bin_aligned"] = taken[rec.pop("_key")]
    depth = {}
    for c, (st_, en_, h_) in spans.items():
        st_, en_, h_ = np.frombuffer(st_, np.int64), np.frombuffer(en_, np.int64), np.frombuffer(h_, np.int64)
        _, keep = np.unique(np.stack([h_, st_]), axis=1, return_index=True)
        depth[c] = (np.sort(st_[keep]), np.sort(en_[keep]))
    return recs, depth


def depth_at(depth, chrom, pos):
    """primary, non-duplicate reads whose alignment spans base pos (1-based), introns included as in samtools"""
    if chrom not in depth:
        return 0
    st, en = depth[chrom]
    return int(np.searchsorted(st, pos - 1, "right") - np.searchsorted(en, pos - 1, "right"))


HEAD_RUN = re.compile(r"[AT]{0,2}(?:A{10,}|T{10,})")


def _strip_head(seq):
    """strip poly(A)/poly(T) runs (>= 10, allowing up to 2 other A/T bases between runs) from the start; linear time"""
    while True:
        m = HEAD_RUN.match(seq)
        if not m:
            return seq
        seq = seq[m.end():]


def trim_poly(seq):
    """drop poly(A)/poly(T) runs at either end: they seed everywhere in A-rich element tails (slow) and say nothing
    about which element it is. (The earlier single regex with a $-anchored nested repeat backtracked badly on long
    A-rich clips and stalled the step for hours.)"""
    return _strip_head(_strip_head(seq)[::-1])[::-1]


def align(recs, a, tmp):
    """best minimap2 alignment of each sequence to the library: {index: (subfamily, family, strand, t_start, t_end,
    t_len, identity, aligned bases)}"""
    # library without its poly(A) tails; queries trimmed the same way, too-short ones skipped, identical ones aligned once
    lib = os.path.join(tmp, "lib.fa")
    with pysam.FastxFile(a.library) as fin, open(lib, "w") as f:
        for e in fin:
            f.write(f">{e.name}\n{trim_poly(e.sequence.upper())}\n")
    uniq, members = {}, defaultdict(list)
    t0_ = time.time()
    for i, r in enumerate(recs):
        if i and i % 500000 == 0:
            print(f"  trimmed {i:,}/{len(recs):,} sequences ({time.time() - t0_:.0f}s)", flush=True)
        t = trim_poly(r["seq"])
        if len(t) >= a.min_aln:
            members[uniq.setdefault(t, len(uniq))].append(i)
    print(f"  {len(uniq):,} distinct sequences >= {a.min_aln} bp after poly(A)/(T) trimming go to minimap2", flush=True)
    fa = os.path.join(tmp, "seqs.fa")
    with open(fa, "w") as f:
        for t, u in uniq.items():
            f.write(f">{u}\n{t}\n")
    # -k 11 -w 5: sensitive enough for 50-base sequences; -c: base-level alignment for identity
    cmd = [a.minimap2, "-c", "-x", "map-ont", "-k", "11", "-w", "5", "--secondary=no", "-t", str(a.threads),
           lib, fa]
    print(f"  minimap2 started {time.strftime('%H:%M:%S')}: {' '.join(cmd)}", flush=True)
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    print(f"  minimap2 finished {time.strftime('%H:%M:%S')}", flush=True)
    best = {}
    for line in out.splitlines():
        f = line.split("\t")
        qi, qs, qe, strand, tname, tlen, ts, te, nmatch, blen = (int(f[0]), int(f[2]), int(f[3]), f[4], f[5],
                                                                int(f[6]), int(f[7]), int(f[8]), int(f[9]), int(f[10]))
        ident = nmatch / max(blen, 1)
        aligned = qe - qs
        if ident < a.min_identity or aligned < a.min_aln:
            continue
        sub, _, fam = tname.partition("#")
        score = nmatch
        if qi not in best or score > best[qi][-1]:
            best[qi] = (sub, fam or sub, strand, ts, te, tlen, ident, aligned, score)
    return {i: h for u, h in best.items() for i in members[u]}


def main():
    a = parse_args()
    t0 = time.time()
    timing = Counter()
    regions = load_regions(a.bed, set(a.genes))
    P = build_tso_patterns(a.nta_nuc, a.fwd_tso_seq)
    t = time.time()
    recs, depth_idx = collect(a, regions, P)
    timing["collect"] = time.time() - t
    print(f"{a.sample}: {len(recs):,} sequences to align", flush=True)  # next: trimming, then minimap2

    t = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        best = align(recs, a, tmp) if recs else {}
    timing["minimap2"] = time.time() - t
    reads = []
    for i, h in best.items():
        r = recs[i]
        sub, fam, strand, ts, te, tlen, ident, aligned, _ = h
        reads.append(dict(sample=a.sample, read=r["read"], gene=r["gene"], chrom=r["chrom"], pos=r["pos"],
                          kind=r["kind"], seq_len=len(r["seq"]), family=fam, subfamily=sub,
                          orientation=strand, element_start=ts + 1, element_end=te, element_length=tlen,
                          identity=round(ident, 4), aligned=aligned, priming=r["priming"], far_polyA=r["far_polyA"],
                          sa=r["sa"], read_fwd=r["read_fwd"], bin_reads=r["bin_reads"],
                          bin_aligned=r["bin_aligned"]))
    rd = pd.DataFrame(reads)
    print(f"{a.sample}: {len(rd):,} match a mobile element (>= {a.min_identity:.0%} identity over >= {a.min_aln} bp)",
          flush=True)

    t = time.time()
    rows = []
    if not rd.empty:
        for _ in [0]:
            for (chrom, pos, kind, fam), d in rd.groupby(["chrom", "pos", "kind", "family"], sort=True):
                depth = depth_at(depth_idx, chrom, int(pos))
                # bins with more than --max-reads-per-site reads were sampled: scale the support back up
                scale = float((d["bin_reads"] / d["bin_aligned"]).max())
                est = int(round(d["read"].nunique() * scale))
                ori = d["orientation"].value_counts()
                rows.append(dict(sample=a.sample, gene=",".join(sorted(set(d["gene"]))), chrom=chrom, pos=int(pos),
                                 kind=kind, family=fam, subfamily=d["subfamily"].mode().iloc[0],
                                 orientation=ori.index[0], orientation_fraction=round(ori.iloc[0] / len(d), 3),
                                 element_start=int(d["element_start"].median()),
                                 element_end=int(d["element_end"].median()),
                                 element_length=int(d["element_length"].iloc[0]),
                                 median_identity=round(float(d["identity"].median()), 4),
                                 median_seq_len=int(d["seq_len"].median()),
                                 n_support=d["read"].nunique(), est_support=est, bin_reads=int(d["bin_reads"].max()),
                                 depth=int(depth), support_fraction=round(min(est / max(depth, 1), 1.0), 4),
                                 n_priming=int(d["priming"].sum()), n_far_polyA=int(d["far_polyA"].sum()),
                                 n_unaligned=int((d["sa"] == "unaligned").sum()),
                                 n_local=int((d["sa"] == "local").sum()), n_distal=int((d["sa"] == "distal").sum()),
                                 n_fwd_reads=int(d["read_fwd"].sum()), n_rev_reads=int((~d["read_fwd"]).sum())))
    timing["sites"] = time.time() - t
    sites = pd.DataFrame(rows, columns=SITE_COLS)
    sites = sites.sort_values(["n_support", "support_fraction"], ascending=False)
    sites.to_csv(a.sites_outfile, sep="\t", index=False)
    (rd if not rd.empty else pd.DataFrame(columns=["sample", "read"])).to_csv(a.reads_outfile, sep="\t", index=False)
    timing["total"] = time.time() - t0
    pd.DataFrame([dict(sample=a.sample, regions=len(regions), sequences=len(recs), mei_reads=len(rd),
                       sites=len(sites), **{f"t_{k}": round(v, 1) for k, v in timing.items()})]) \
        .to_csv(a.timing_outfile, sep="\t", index=False)
    print(f"{a.sample}: {len(sites):,} sites; " + ", ".join(f"{k} {v:.1f}s" for k, v in timing.items()))


if __name__ == "__main__":
    main()
