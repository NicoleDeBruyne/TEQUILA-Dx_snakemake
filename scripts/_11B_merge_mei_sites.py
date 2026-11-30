# 11B - merge one sample type's mobile-element (MEI) sites (rule _11A) and drop the ones other samples also have.
#
# Another sample "has" a site if it has at least --present-min-reads MEI reads of the same family within
# --present-window bases of the breakpoint (any kind: an insertion and a clip of the same event can sit a few bases
# apart). A site is kept (unique = True) when at most --max-sample-fraction of the group's other samples have it.
# Every site is written, with its counts, so filters can be chosen later; --summary-outfile has per-sample counts.
#
# Candidates (--candidates-outfile, and candidate = True in the full table): unique sites with at least
# --min-reads supporting reads making up at least --min-fraction of the reads at the site, and at most
# --max-priming-fraction of the supporting reads flagged as oligo(dT)/TSO priming. Sorted by support fraction.

import argparse
import math
import os

import numpy as np
import pandas as pd


def read_all(paths):
    frames = []
    for f in paths:
        if os.path.getsize(f):
            d = pd.read_csv(f, sep="\t", dtype={"sample": str})
            if not d.empty:
                frames.append(d)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def main():
    p = argparse.ArgumentParser(description="Merge _11A MEI sites of one sample type and flag unique ones.")
    p.add_argument("--sites", nargs="+", required=True)
    p.add_argument("--timings", nargs="+", required=True)
    p.add_argument("--max-sample-fraction", type=float, default=0.0)
    p.add_argument("--present-min-reads", type=int, default=1)
    p.add_argument("--present-window", type=int, default=20)
    p.add_argument("--min-reads", type=int, default=10)
    p.add_argument("--min-fraction", type=float, default=0.2)
    p.add_argument("--max-priming-fraction", type=float, default=1.0, help="1 = no priming filter")
    p.add_argument("--sites-outfile", required=True)
    p.add_argument("--candidates-outfile", required=True)
    p.add_argument("--summary-outfile", required=True)
    a = p.parse_args()

    sites = read_all(a.sites)
    tim = read_all(a.timings)
    samples = sorted(set(tim["sample"].astype(str))) if not tim.empty else sorted(set(sites.get("sample", [])))
    n = len(samples)
    max_other = math.floor(a.max_sample_fraction * max(n - 1, 0))
    if sites.empty:
        sites = pd.DataFrame(columns=["sample", "gene", "chrom", "pos", "kind", "family", "n_support"])
    sites["sample"] = sites["sample"].astype(str)
    # which samples have something of the same family near each breakpoint
    pres = sites[sites["n_support"] >= a.present_min_reads]
    by = {k: g for k, g in pres.groupby(["chrom", "family"])}
    others = []
    for _, r in sites.iterrows():
        g = by.get((r["chrom"], r["family"]))
        if g is None:
            others.append(0)
            continue
        near = g[(g["pos"] - r["pos"]).abs() <= a.present_window]
        others.append(int(near.loc[near["sample"] != r["sample"], "sample"].nunique()))
    sites["n_other_samples_present"] = others
    sites["n_samples"] = n
    sites["unique"] = sites["n_other_samples_present"] <= max_other
    for col in ("support_fraction", "n_priming"):
        if col not in sites:
            sites[col] = 0.0
    prim = sites["n_priming"] / sites["n_support"].clip(lower=1)
    sites["candidate"] = (sites["unique"] & (sites["n_support"] >= a.min_reads)
                          & (sites["support_fraction"] >= a.min_fraction) & (prim <= a.max_priming_fraction))
    sites = sites.sort_values(["candidate", "unique", "n_support"], ascending=[False, False, False])
    sites.to_csv(a.sites_outfile, sep="\t", index=False)
    cand = sites[sites["candidate"]].sort_values(["support_fraction", "n_support"], ascending=[False, False])
    cand.to_csv(a.candidates_outfile, sep="\t", index=False)

    per = pd.DataFrame(dict(sample=samples))
    cnt = lambda d: d.groupby("sample").size()  # noqa: E731
    per = per.join(cnt(sites).rename("n_sites"), on="sample").join(
        cnt(sites[sites["unique"]]).rename("n_unique_sites"), on="sample").join(
        cnt(cand).rename("n_candidates"), on="sample")
    for fam in sorted(set(sites["family"].dropna())):
        per = per.join(cnt(sites[sites["unique"] & (sites["family"] == fam)]).rename(f"n_unique_{fam}"), on="sample")
    per = per.fillna(0)
    if not tim.empty:
        per = per.merge(tim, on="sample", how="left")
    per.to_csv(a.summary_outfile, sep="\t", index=False)
    print(f"{n} samples, {len(sites)} MEI sites, {int(sites['unique'].sum())} unique (at most {max_other} other "
          f"samples with >= {a.present_min_reads} MEI reads of the family within {a.present_window} bp)")
    # how many candidates each sample has (the aim: none in most samples, one or two in a few)
    hits = per["n_candidates"].astype(int)
    dist = ", ".join(f"{k} in {int((hits == k).sum())}" for k in range(3)) + f", 3+ in {int((hits >= 3).sum())}"
    print(f"{len(cand)} candidates (unique, >= {a.min_reads} reads, >= {a.min_fraction:.0%} of the site's reads, "
          f"priming <= {a.max_priming_fraction:.0%}); candidates per sample: {dist}")
    # what each filter removes, in this order: reads, fraction, priming, then uniqueness last (whether other samples
    # have the site is still judged from all their sites, filtered or not)
    s1 = sites[sites["n_support"] >= a.min_reads]
    s2 = s1[s1["support_fraction"] >= a.min_fraction]
    p2 = s2["n_priming"] / s2["n_support"].clip(lower=1)
    s3 = s2[p2 <= a.max_priming_fraction]
    print(f"  all {len(sites)} -> >= {a.min_reads} reads {len(s1)} -> >= {a.min_fraction:.0%} {len(s2)} -> "
          f"priming {len(s3)} -> unique {len(cand)}")
    rec = s3[~s3["unique"]]
    if len(rec):  # what uniqueness removed: these pass every other filter but other samples have them too
        print(f"  removed as not unique ({len(rec)}; n_other_samples_present = other samples with the site):")
        print(rec[["sample", "gene", "chrom", "pos", "kind", "family", "subfamily", "n_support", "support_fraction",
                   "n_other_samples_present"]].head(30).to_string(index=False))
    cols = ["sample", "gene", "chrom", "pos", "kind", "family", "subfamily", "orientation", "element_start",
            "element_end", "n_support", "support_fraction", "n_priming", "n_far_polyA"]
    if len(cand):
        print(cand[[c for c in cols if c in cand]].head(50).to_string(index=False))


if __name__ == "__main__":
    main()
