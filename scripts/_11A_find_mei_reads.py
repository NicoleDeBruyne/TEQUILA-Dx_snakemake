# 11A - find reads carrying mobile element sequence (soft clips and insertions) in one sample
#
# events are soft clips and insertions >= min-len in the panel genes. an event only goes on if 3+ reads have
# an event within +/- 5 bp. ones with the cDNA adapter next to the alignment are library artifacts. the rest
# get aligned to the MEI library, and each breakpoint with an MEI read gets a row counting that family's MEI
# reads within +/- 5 bp (nearby rows share reads, 11B chains them back together)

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

SITE_COLS = ["sample", "gene", "chrom", "pos", "family", "subfamily", "orientation", "orientation_fraction",
             "n_left_clip", "n_right_clip", "n_insertion", "n_support", "depth", "support_fraction",
             "n_sa_unaligned", "n_sa_local", "n_sa_distal", "median_identity", "element_start", "element_end",
             "element_length"]
READ_COLS = ["sample", "read", "gene", "chrom", "pos", "kind", "seq_len", "family", "subfamily", "orientation",
             "element_start", "element_end", "element_length", "identity", "aligned", "sa", "read_fwd"]
LOCAL_BP = 100_000
COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def parse_args():
    p = argparse.ArgumentParser(description="Reads carrying mobile-element sequence (insertions and soft clips).")
    p.add_argument("--sample", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--bed", required=True)
    p.add_argument("--genes", nargs="*", default=[])
    p.add_argument("--library", required=True, help="mobile-element consensus FASTA (>NAME#FAMILY ...)")
    p.add_argument("--min-len", type=int, default=50, help="insertions and soft clips at least this long")
    p.add_argument("--min-site-reads", type=int, default=3,
                   help="an event goes on only if this many reads have an event within +/- --site-window bases")
    p.add_argument("--site-window", type=int, default=5)
    p.add_argument("--adapter", default="AAGCAGTGGTATCAACGCAGAGTAC",
                   help="the cDNA adapter shared by the oligo(dT) primer and the TSO")
    p.add_argument("--adapter-k", type=int, default=12)
    p.add_argument("--adapter-mismatches", type=int, default=1)
    p.add_argument("--adapter-window", type=int, default=50, help="bases next to the alignment searched for it")
    p.add_argument("--min-identity", type=float, default=0.8)
    p.add_argument("--min-aln", type=int, default=50, help="aligned bases of the read's sequence, at least")
    p.add_argument("--minimap2", default="minimap2")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--sites-outfile", required=True)
    p.add_argument("--reads-outfile", required=True)
    p.add_argument("--timing-outfile", required=True)
    return p.parse_args()


def load_regions(bed, genes):
    # overlapping panel regions are merged so no event gets counted twice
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


def usable(r):
    # primary reads only, no duplicates or QC fails
    return not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail) \
        and r.cigartuples


def events(r, min_len):
    # breakpoints: left clip = first aligned base, right clip = last aligned base, insertion = base before it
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


def adapter_kmers(adapter, k, mismatches):
    # all adapter k-mers (both strands) with up to `mismatches` substitutions, so checking is just set lookups
    rc = adapter.translate(COMP)[::-1]
    base = {x[i:i + k] for x in (adapter, rc) for i in range(len(x) - k + 1)}
    out = set(base)
    for _ in range(mismatches):
        out |= {m[:i] + c + m[i + 1:] for m in out for i in range(k) for c in "ACGT" if c != m[i]}
    return out


def has_adapter(seq, kind, kmers, k, window):
    # only look next to the alignment: end of a left clip, start of a right clip, both ends of an insertion
    if kind == "left_clip":
        parts = [seq[-window:]]
    elif kind == "right_clip":
        parts = [seq[:window]]
    else:
        parts = [seq[:window], seq[-window:]]
    return any(p[i:i + k] in kmers for p in parts for i in range(len(p) - k + 1))


def sa_class(r, chrom, pos):
    # where the clipped part aligns: unaligned (no SA), local (same chrom, within 100 kb) or distal.
    # not filtered on, a real insertion's clip often aligns to a reference copy of the element elsewhere
    if not r.has_tag("SA"):
        return "unaligned"
    for sa in str(r.get_tag("SA")).rstrip(";").split(";"):
        f = sa.split(",")
        if len(f) > 1 and f[0] == chrom and abs(int(f[1]) - pos) <= LOCAL_BP:
            return "local"
    return "distal"


def window_counts(pos, rid, w, min_reads):
    # distinct reads with an event within +/- w bp of each event. only worth counting exactly when
    # it could matter, with 50+ events in the window there are obviously 3+ reads
    order = np.argsort(pos, kind="stable")
    p, r = pos[order], rid[order]
    lo = np.searchsorted(p, p - w, "left")
    hi = np.searchsorted(p, p + w, "right")
    out = hi - lo
    for i in np.where((out >= min_reads) & (out < 50))[0]:
        out[i] = len(set(r[lo[i]:hi[i]].tolist()))
    res = np.empty_like(out)
    res[order] = out
    return res


def collect(a, regions):
    # pass 1 just records breakpoints and read spans (cheap), pass 2 pulls sequences for the events that survive
    spans = defaultdict(lambda: (array("q"), array("q"), array("q")))
    ev_pos, ev_rid = defaultdict(lambda: array("q")), defaultdict(lambda: array("q"))
    n_events = 0
    with pysam.AlignmentFile(a.bam) as bam:
        for k_, (chrom, start, end, gene) in enumerate(regions, 1):
            if k_ % 50 == 0:
                print(f"  pass 1: {k_}/{len(regions)} regions, {n_events:,} events", flush=True)
            for r in bam.fetch(chrom, start, end):
                if not usable(r):
                    continue
                h = hash(r.query_name)
                st_, en_, h_ = spans[chrom]
                st_.append(r.reference_start)
                en_.append(r.reference_end)
                h_.append(h)
                for kind, pos, _, _ in events(r, a.min_len):
                    if start < pos <= end:
                        ev_pos[chrom].append(pos)
                        ev_rid[chrom].append(h)
                        n_events += 1
    keep = set()
    for chrom in ev_pos:
        pos = np.frombuffer(ev_pos[chrom], np.int64)
        rid = np.frombuffer(ev_rid[chrom], np.int64)
        cnt = window_counts(pos, rid, a.site_window, a.min_site_reads)
        keep |= {(chrom, int(p)) for p in np.unique(pos[cnt >= a.min_site_reads])}
    print(f"{a.sample}: {n_events:,} events (soft clips / insertions >= {a.min_len} bp) in {len(regions)} regions; "
          f"{len(keep):,} breakpoints have >= {a.min_site_reads} reads within +/- {a.site_window} bp", flush=True)
    del ev_pos, ev_rid

    kmers = adapter_kmers(a.adapter.upper(), a.adapter_k, a.adapter_mismatches)
    recs, stats = [], Counter()
    with pysam.AlignmentFile(a.bam) as bam:
        for chrom, start, end, gene in regions:
            for r in bam.fetch(chrom, start, end):
                if not usable(r):
                    continue
                q = None
                for kind, pos, qs, qe in events(r, a.min_len):
                    if not (start < pos <= end) or (chrom, pos) not in keep:
                        continue
                    if q is None:
                        q = r.query_sequence
                        if not q:
                            break
                    seq = q[qs:qe].upper()
                    stats["passed_prefilter"] += 1
                    if has_adapter(seq, kind, kmers, a.adapter_k, a.adapter_window):
                        stats["adapter"] += 1
                        continue
                    recs.append(dict(read=r.query_name, rid=hash(r.query_name), gene=gene, chrom=chrom, pos=pos,
                                     kind=kind, seq=seq, sa="" if kind == "insertion" else sa_class(r, chrom, pos),
                                     read_fwd=not r.is_reverse, ref_start=r.reference_start,
                                     ref_end=r.reference_end))
    print(f"{a.sample}: {stats['passed_prefilter']:,} events pass the prefilter; {stats['adapter']:,} dropped as "
          f"adapter artifacts; {len(recs):,} go to alignment", flush=True)
    depth = {}
    for c, (st_, en_, h_) in spans.items():  # a read pulled from two regions only counts once
        st_, en_, h_ = np.frombuffer(st_, np.int64), np.frombuffer(en_, np.int64), np.frombuffer(h_, np.int64)
        _, u = np.unique(np.stack([h_, st_]), axis=1, return_index=True)
        depth[c] = (np.sort(st_[u]), np.sort(en_[u]))
    return recs, depth, n_events, stats


def n_spanning(depth, chrom, pos):
    # reads aligned on both sides of the breakpoint (pos and pos + 1), splicing over it counts
    if chrom not in depth:
        return 0
    st, en = depth[chrom]
    return int(np.searchsorted(st, pos - 1, "right") - np.searchsorted(en, pos + 1, "left"))


HEAD_RUN = re.compile(r"[AT]{0,2}(?:A{10,}|T{10,})")


def _strip_head(seq):
    # strip poly(A)/(T) runs off the start
    while True:
        m = HEAD_RUN.match(seq)
        if not m:
            return seq
        seq = seq[m.end():]


def trim_poly(seq):
    # poly(A) seeds all over the A-rich element tails (slow) and doesn't tell you the element anyway
    return _strip_head(_strip_head(seq)[::-1])[::-1]


def align(recs, a, tmp):
    # best hit for each sequence; identical sequences only get aligned once
    lib = os.path.join(tmp, "lib.fa")
    with pysam.FastxFile(a.library) as fin, open(lib, "w") as f:
        for e in fin:
            f.write(f">{e.name}\n{trim_poly(e.sequence.upper())}\n")
    uniq, members = {}, defaultdict(list)
    for i, r in enumerate(recs):
        t = trim_poly(r["seq"])
        if len(t) >= a.min_aln:
            members[uniq.setdefault(t, len(uniq))].append(i)
    print(f"  {len(uniq):,} distinct sequences >= {a.min_aln} bp after poly(A)/(T) trimming go to minimap2", flush=True)
    if not uniq:
        return {}
    fa = os.path.join(tmp, "seqs.fa")
    with open(fa, "w") as f:
        for t, u in uniq.items():
            f.write(f">{u}\n{t}\n")
    # small k and w so 50 bp sequences still seed, -c so we get identity
    cmd = [a.minimap2, "-c", "-x", "map-ont", "-k", "11", "-w", "5", "--secondary=no", "-t", str(a.threads), lib, fa]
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
        if qi not in best or nmatch > best[qi][-1]:
            best[qi] = (sub, fam or sub, strand, ts, te, tlen, ident, aligned, nmatch)
    return {i: h[:-1] for u, h in best.items() for i in members[u]}


def sites_from_reads(rd, depth, a):
    # one row per breakpoint (and family) with an MEI read, counting that family's MEI reads within +/- w bp
    rows = []
    w = a.site_window
    for (chrom, fam), d in rd.groupby(["chrom", "family"], sort=True):
        d = d.sort_values("pos")
        p = d["pos"].to_numpy()
        for pos in np.unique(p):
            lo, hi = np.searchsorted(p, pos - w, "left"), np.searchsorted(p, pos + w, "right")
            s = d.iloc[lo:hi]
            first = s.drop_duplicates("read")  # a read counts once per row
            n_kind = s.groupby("kind")["read"].nunique()
            # depth = spanning reads + supporting reads (clipped reads stop at the breakpoint)
            spanning = (first["ref_start"] <= pos - 1) & (first["ref_end"] >= pos + 1)
            dep = n_spanning(depth, chrom, int(pos)) + int((~spanning).sum())
            ori = first["orientation"].value_counts()
            sa = first["sa"].value_counts()
            rows.append(dict(sample=a.sample, gene=",".join(sorted(set(s["gene"]))), chrom=chrom, pos=int(pos),
                             family=fam, subfamily=first["subfamily"].mode().iloc[0],
                             orientation=ori.index[0], orientation_fraction=round(ori.iloc[0] / len(first), 3),
                             n_left_clip=int(n_kind.get("left_clip", 0)), n_right_clip=int(n_kind.get("right_clip", 0)),
                             n_insertion=int(n_kind.get("insertion", 0)), n_support=len(first), depth=dep,
                             support_fraction=round(min(len(first) / max(dep, 1), 1.0), 4),
                             n_sa_unaligned=int(sa.get("unaligned", 0)), n_sa_local=int(sa.get("local", 0)),
                             n_sa_distal=int(sa.get("distal", 0)),
                             median_identity=round(float(first["identity"].median()), 4),
                             element_start=int(first["element_start"].median()),
                             element_end=int(first["element_end"].median()),
                             element_length=int(first["element_length"].iloc[0])))
    return pd.DataFrame(rows, columns=SITE_COLS)


def main():
    a = parse_args()
    t0 = time.time()
    timing = Counter()
    regions = load_regions(a.bed, set(a.genes))
    t = time.time()
    recs, depth, n_events, stats = collect(a, regions)
    timing["collect"] = time.time() - t

    t = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        best = align(recs, a, tmp) if recs else {}
    timing["minimap2"] = time.time() - t
    reads = []
    for i, h in best.items():
        r = recs[i]
        sub, fam, strand, ts, te, tlen, ident, aligned = h
        reads.append(dict(sample=a.sample, read=r["read"], gene=r["gene"], chrom=r["chrom"], pos=r["pos"],
                          kind=r["kind"], seq_len=len(r["seq"]), family=fam, subfamily=sub, orientation=strand,
                          element_start=ts + 1, element_end=te, element_length=tlen, identity=round(ident, 4),
                          aligned=aligned, sa=r["sa"], read_fwd=r["read_fwd"], ref_start=r["ref_start"],
                          ref_end=r["ref_end"]))
    rd = pd.DataFrame(reads, columns=READ_COLS + ["ref_start", "ref_end"])
    print(f"{a.sample}: {len(rd):,} MEI reads (>= {a.min_identity:.0%} identity over >= {a.min_aln} bp)", flush=True)

    t = time.time()
    sites = sites_from_reads(rd, depth, a) if not rd.empty else pd.DataFrame(columns=SITE_COLS)
    timing["sites"] = time.time() - t
    sites = sites.sort_values(["n_support", "support_fraction"], ascending=False)
    sites.to_csv(a.sites_outfile, sep="\t", index=False)
    rd[READ_COLS].to_csv(a.reads_outfile, sep="\t", index=False)
    timing["total"] = time.time() - t0
    pd.DataFrame([dict(sample=a.sample, regions=len(regions), events=n_events,
                       passed_prefilter=stats["passed_prefilter"], adapter_artifacts=stats["adapter"],
                       aligned=len(recs), mei_reads=len(rd), sites=len(sites),
                       **{f"t_{k}": round(v, 1) for k, v in timing.items()})]) \
        .to_csv(a.timing_outfile, sep="\t", index=False)
    print(f"{a.sample}: {len(sites):,} sites; " + ", ".join(f"{k} {v:.1f}s" for k, v in timing.items()))


if __name__ == "__main__":
    main()