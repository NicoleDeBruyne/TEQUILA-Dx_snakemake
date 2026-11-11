# 11B - put every sample's recurrent soft-clip sites (rule _11A) and timings in one table, and flag the sites
# that are rare in the group: present in fewer than --max-sample-fraction of the group's other samples

import argparse
import math
import os

import numpy as np
import pandas as pd


def read_all(paths):
    frames = [pd.read_csv(f, sep="\t", dtype={"sample": str}) for f in paths if os.path.getsize(f)]
    frames = [f for f in frames if not f.empty]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def main():
    p = argparse.ArgumentParser(description="Merge _11A soft-clip sites across one group's samples and flag rare ones.")
    p.add_argument("--sites", nargs="+", required=True)
    p.add_argument("--present", nargs="+", required=True,
                   help="_11A present files: positions with a few clips in each sample (what 'has the site' means).")
    p.add_argument("--timings", nargs="+", required=True)
    p.add_argument("--max-sample-fraction", type=float, default=0.05)
    p.add_argument("--qc-mad-multiplier", type=float, default=5,
                   help="Sample QC: a sample with more hits than the group median + this x MAD (MAD floored at 1) "
                        "fails; its hits are kept in the table but flagged (hit = False, qc_fail_hit = True). 0 = off.")
    p.add_argument("--max-local-fraction", type=float, default=1.0,
                   help="Hits need at most this fraction of clipped reads whose clip aligns nearby (same chromosome, "
                        "< 100 kb): those are unannotated junctions or deletions, which splicing analysis covers, "
                        "not inserted sequence. 1 = off.")
    p.add_argument("--sites-outfile", required=True)
    p.add_argument("--summary-outfile", required=True)
    a = p.parse_args()

    n = len(a.timings)
    # a site may be in at most this many other samples (same rule as the old step: fewer than 5% of the group)
    max_other = max(math.ceil(a.max_sample_fraction * n) - 1, 0)  # 0 = absent from every other sample
    sites = read_all(a.sites)
    present = read_all(a.present)
    tm = read_all(a.timings)

    if sites.empty:
        # no site in any sample (e.g. a one-sample group): an empty table with every column used below
        sites = pd.DataFrame(columns=["sample", "gene", "chrom", "pos", "side", "n_clipped", "median_clip_len",
                                      "pass_identity", "simple_repeat", "local_fraction"])
    key = ["chrom", "pos", "side"]
    if not present.empty:
        counts = present.groupby(key)["sample"].nunique().rename("n_samples_present").reset_index()
        sites = sites.merge(counts, on=key, how="left")
    else:
        sites["n_samples_present"] = 0
    sites["n_samples_present"] = sites["n_samples_present"].fillna(1).astype(int)
    sites["n_other_samples_present"] = (sites["n_samples_present"] - 1).clip(lower=0)
    sites["n_samples"] = n
    sites["pass_identity"] = sites["pass_identity"].astype(str).str.lower() == "true"
    sites["rare"] = sites["n_other_samples_present"] <= max_other
    sites["simple_repeat"] = sites["simple_repeat"].astype(str).str.lower() == "true" if "simple_repeat" in sites \
        else False
    # hits = rare, recurrent clips that are not simple repeats; simple-repeat ones are kept apart as repeat_hit
    sites["repeat_hit"] = sites["pass_identity"] & sites["rare"] & sites["simple_repeat"]
    lf = pd.to_numeric(sites["local_fraction"], errors="coerce").fillna(0) if "local_fraction" in sites \
        else pd.Series(0.0, index=sites.index)
    sites["local_clip"] = lf > a.max_local_fraction
    sites["hit"] = sites["pass_identity"] & sites["rare"] & ~sites["simple_repeat"] & ~sites["local_clip"]
    # sample QC, like the isoform QC: too many hits means a noisy library, not that many insertions
    all_samples = tm["sample"].astype(str).unique() if not tm.empty else sites["sample"].unique()
    counts = sites[sites["hit"]].groupby("sample").size().reindex(all_samples, fill_value=0)
    med = float(counts.median()) if len(counts) else 0.0
    mad = max(float((counts - med).abs().median()) if len(counts) else 0.0, 1.0)
    limit = med + a.qc_mad_multiplier * mad if a.qc_mad_multiplier > 0 else float("inf")
    failed = set(counts[counts > limit].index)
    sites["sample_qc"] = np.where(sites["sample"].isin(failed), "fail", "pass")
    sites["qc_fail_hit"] = sites["hit"] & sites["sample"].isin(failed)
    sites["hit"] = sites["hit"] & ~sites["sample"].isin(failed)
    print(f"sample QC: median {med:g} hits, MAD {mad:g}; samples with more than {limit:g} hits fail: "
          f"{', '.join(f'{s_} ({counts[s_]})' for s_ in sorted(failed, key=lambda x: -counts[x])) or 'none'}")
    sites = sites.sort_values(["hit", "repeat_hit", "sample", "n_clipped"], ascending=[False, False, True, False])
    sites.to_csv(a.sites_outfile, sep="\t", index=False)

    hits = sites[sites["hit"]]
    per = hits.groupby("sample").agg(n_hits=("pos", "size"), hit_genes=("gene", lambda g: ",".join(sorted(set(g)))))
    per = per.join(sites[sites["repeat_hit"]].groupby("sample").size().rename("n_repeat_hits"), how="outer")
    passed = sites[sites["pass_identity"]].groupby("sample").size().rename("n_before_recurrence")
    qc = pd.DataFrame(dict(sample=list(counts.index), hits_before_qc=counts.to_numpy(),
                           sample_qc=["fail" if s_ in failed else "pass" for s_ in counts.index]))
    summ = tm.merge(passed, left_on="sample", right_index=True, how="left") \
             .merge(per, left_on="sample", right_index=True, how="left")
    for c in ("n_before_recurrence", "n_hits", "n_repeat_hits"):
        summ[c] = summ[c].fillna(0).astype(int) if c in summ else 0
    summ["hit_genes"] = summ["hit_genes"].fillna("")
    summ = summ.merge(qc, on="sample", how="left")
    summ.to_csv(a.summary_outfile, sep="\t", index=False)
    print(f"{n} samples; a hit may be present in at most {max_other} other sample(s)")
    with pd.option_context("display.width", 220, "display.max_colwidth", 60):
        print(summ.drop(columns=["regions"], errors="ignore").to_string(index=False))


if __name__ == "__main__":
    main()