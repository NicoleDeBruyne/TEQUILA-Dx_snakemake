# 11B - merge 11A MEI sites across a sample group and call candidates
#
# unique = no other sample has 3+ MEI reads of the same family within 20 bp
# candidate = unique, 10+ reads and 20%+ of depth
# candidates within 5 bp of each other are the same insertion, so they get merged

import argparse
import math

import numpy as np
import pandas as pd

EVENT_COLS = ["sample", "gene", "chrom", "start", "end", "n_positions", "pos", "family", "subfamily", "orientation",
              "orientation_fraction", "n_left_clip", "n_right_clip", "n_insertion", "n_support", "depth",
              "support_fraction", "n_sa_unaligned", "n_sa_local", "n_sa_distal", "median_identity", "element_start",
              "element_end", "element_length"]


def read_all(paths):
    frames = []
    for p in paths:
        try:
            frames.append(pd.read_csv(p, sep="\t"))
        except pd.errors.EmptyDataError:
            continue
    frames = [f for f in frames if not f.empty]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def other_samples_present(sites, reads, window, min_reads):
    # use the other samples' reads, not their sites (sites overlap)
    out = np.zeros(len(sites), dtype=int)
    if reads.empty or sites.empty:
        return out
    reads = reads.drop_duplicates(["sample", "read", "chrom", "pos", "family"])
    by = {k: g for k, g in reads.groupby(["chrom", "family"])}
    for i, (chrom, fam, pos, sample) in enumerate(zip(sites["chrom"], sites["family"], sites["pos"],
                                                      sites["sample"])):
        g = by.get((chrom, fam))
        if g is None:
            continue
        near = g[((g["pos"] - pos).abs() <= window) & (g["sample"] != sample)]
        if near.empty:
            continue
        n_reads = near.groupby("sample")["read"].nunique()
        out[i] = int((n_reads >= min_reads).sum())
    return out


def merge_events(cand, distance):
    # one event per chain, reported at its row with the most reads (then highest fraction)
    rows = []
    for (_, _, _), d in cand.groupby(["sample", "chrom", "family"], sort=True):
        d = d.sort_values("pos")
        chain = (d["pos"].diff().fillna(distance + 1) > distance).cumsum()
        for _, c in d.groupby(chain):
            best = c.sort_values(["n_support", "support_fraction"], ascending=False).iloc[0].to_dict()
            best.update(start=int(c["pos"].min()), end=int(c["pos"].max()), n_positions=len(c))
            rows.append(best)
    return pd.DataFrame(rows, columns=EVENT_COLS)


def main():
    p = argparse.ArgumentParser(description="Merge _11A MEI sites of one sample group and call unique candidates.")
    p.add_argument("--sites", nargs="+", required=True)
    p.add_argument("--reads", nargs="+", required=True)
    p.add_argument("--timings", nargs="+", required=True)
    p.add_argument("--present-min-reads", type=int, default=3)
    p.add_argument("--present-window", type=int, default=20)
    p.add_argument("--min-reads", type=int, default=10)
    p.add_argument("--min-fraction", type=float, default=0.2)
    p.add_argument("--merge-distance", type=int, default=5)
    p.add_argument("--sites-outfile", required=True)
    p.add_argument("--candidates-outfile", required=True)
    p.add_argument("--summary-outfile", required=True)
    a = p.parse_args()

    sites, reads, tim = read_all(a.sites), read_all(a.reads), read_all(a.timings)
    samples = sorted(set(tim["sample"].astype(str))) if not tim.empty else []
    n = len(samples)
    if sites.empty:
        sites = pd.DataFrame(columns=EVENT_COLS[:2] + ["chrom", "pos", "family", "n_support", "support_fraction"])
    sites["sample"] = sites["sample"].astype(str)
    if not reads.empty:
        reads["sample"] = reads["sample"].astype(str)

    sites["n_other_samples_present"] = other_samples_present(sites, reads, a.present_window, a.present_min_reads)
    sites["n_samples"] = n
    sites["unique"] = sites["n_other_samples_present"] == 0
    sites["candidate"] = (sites["unique"] & (sites["n_support"] >= a.min_reads)
                          & (sites["support_fraction"] >= a.min_fraction))
    sites = sites.sort_values(["candidate", "unique", "n_support"], ascending=[False, False, False])
    sites.to_csv(a.sites_outfile, sep="\t", index=False)

    events = merge_events(sites[sites["candidate"]], a.merge_distance)
    events = events.sort_values(["n_support", "support_fraction"], ascending=False)
    events.to_csv(a.candidates_outfile, sep="\t", index=False)

    per = pd.DataFrame(dict(sample=samples))
    def cnt(d):
        return d.groupby("sample").size()

    per = per.join(cnt(sites).rename("n_sites"), on="sample") \
        .join(cnt(sites[sites["unique"]]).rename("n_unique_sites"), on="sample") \
        .join(cnt(events).rename("n_candidate_events"), on="sample")
    per[["n_sites", "n_unique_sites", "n_candidate_events"]] = \
        per[["n_sites", "n_unique_sites", "n_candidate_events"]].fillna(0).astype(int)
    if not tim.empty:
        tim["sample"] = tim["sample"].astype(str)
        per = per.merge(tim, on="sample", how="left")
    per.to_csv(a.summary_outfile, sep="\t", index=False)

    # log what each filter removes so it's easy to see why something didn't make it
    s1 = sites[sites["n_support"] >= a.min_reads]
    s2 = s1[s1["support_fraction"] >= a.min_fraction]
    print(f"{n} samples, {len(sites)} MEI site rows (one per breakpoint and family)")
    print(f"  >= {a.min_reads} reads: {len(s1)} -> >= {a.min_fraction:.0%} of depth: {len(s2)} -> unique (no other "
          f"sample with >= {a.present_min_reads} reads of the family within {a.present_window} bp): "
          f"{int(s2['unique'].sum())} rows")
    print(f"  {len(events)} candidate events after chaining rows within {a.merge_distance} bp")
    hits = per["n_candidate_events"]
    print("  candidate events per sample: " + ", ".join(f"{k} in {int((hits == k).sum())}" for k in range(3))
          + f", 3+ in {int((hits >= 3).sum())}")
    rec = s2[~s2["unique"]]
    if len(rec):
        print(f"  removed as not unique ({len(rec)} rows; n_other_samples_present = other samples with the site):")
        print(rec[["sample", "gene", "chrom", "pos", "family", "subfamily", "n_support", "support_fraction",
                   "n_other_samples_present"]].head(30).to_string(index=False))
    if len(events):
        print("  candidate events:")
        print(events[["sample", "gene", "chrom", "start", "end", "pos", "family", "subfamily", "orientation",
                      "n_left_clip", "n_right_clip", "n_insertion", "n_support", "depth",
                      "support_fraction"]].to_string(index=False))


if __name__ == "__main__":
    main()