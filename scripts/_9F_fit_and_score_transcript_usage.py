# 9F - isoform usage outliers across a group. scored per isoform, and per gene for the overall isoform mix
#
# fits are leave-one-out like the GTEx ones (cohort_fits.py, shared with 8B), each sample is tested against
# the other reference samples. only runs for big groups, so no modified z here

import argparse
import concurrent.futures
import os
import time
import zlib

import numpy as np
import pandas as pd
from scipy.special import digamma, gammaln, polygamma
from scipy.stats import betabinom
from statsmodels.stats.multitest import multipletests

from transcript_outliers import QC_FAIL, QC_PASS, call_outliers, outlier_gene_counts, qc_threshold
from cohort_fits import loo_beta, loo_range

OTHER = "other"


def parse_args():
    p = argparse.ArgumentParser(
        description="Isoform usage outliers across a group from the AMALGAM count matrix: beta-binomial per isoform, "
                    "Dirichlet-multinomial for the whole isoform mix, then sample QC and a refit without failing samples")
    p.add_argument("--tx-matrix", required=True,
                   help="transcript_amalgam_matrix_raw.tsv")
    p.add_argument("--outprefix", required=True,
                   help="output prefix")
    p.add_argument("--n-threshold", type=int, required=True,
                   help="min samples passing --min-gene-reads to test a gene")
    p.add_argument("--min-gene-reads", type=float, default=50,
                   help="min reads on the gene for a sample to be used")
    p.add_argument("--min-usage", type=float, default=0.05,
                   help="test an isoform if some sample has this usage and --min-reads reads, the rest go into 'other'")
    p.add_argument("--min-reads", type=float, default=10)
    p.add_argument("--rescale-factor", type=float, default=1e-3,
                   help="keeps usage off 0 and 1 for the fits")
    p.add_argument("--dm-simulations", type=int, default=10000,
                   help="max DM simulations per sample and gene")
    p.add_argument("--padj", type=float, default=0.05, help="for sample QC (same as 9G)")
    p.add_argument("--delta", type=float, default=0.1, help="for sample QC (same as 9G)")
    p.add_argument("--tvd", type=float, default=0.1, help="for sample QC (same as 9G)")
    p.add_argument("--qc-mad-multiplier", type=float, default=5.0,
                   help="fail samples with more outlier genes than median + this x MAD, 0 = off")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--threads", type=int, default=1)
    return p.parse_args()


# how far each sample's isoform mix is from the closest other sample
def nearest_tvd(usage, ref):
    n_ref = int(ref.sum())
    dist = 0.5 * np.abs(usage[:, :, None] - usage[:, None, :]).sum(axis=0)
    np.fill_diagonal(dist, np.inf)
    dist = dist[:, ref]
    # the single nearest other sample (no skipping), so a mix must differ from every other sample
    return np.sort(dist, axis=1)[:, 0]


def betabinom_two_sided(k, n, a, b):
    lte = betabinom.cdf(k, n, a, b)
    gte = betabinom.cdf(n - k, n, b, a)
    return float(np.clip(2.0 * min(lte, gte), 0.0, 1.0))


# Dirichlet-multinomial fit for the whole isoform mix + a Monte Carlo p-value
def inv_digamma(y):
    x = np.where(y >= -2.22, np.exp(y) + 0.5, -1.0 / (y - digamma(1.0)))
    for _ in range(5):
        x = x - (digamma(x) - y) / polygamma(1, x)
    return x


def fit_dirichlet(P):
    logp = np.log(P).mean(axis=0)
    mean = P.mean(axis=0)
    var = P[:, 0].var()
    s = mean[0] * (1 - mean[0]) / var - 1 if var > 0 else 100.0
    alpha = mean * (s if np.isfinite(s) and s > 0 else 1.0)
    for _ in range(1000):
        new = inv_digamma(digamma(alpha.sum()) + logp)
        if np.max(np.abs(new - alpha)) < 1e-9 * np.max(alpha):
            alpha = new
            break
        alpha = new
    return alpha


def dm_logpmf(x, alpha):
    n = x.sum(axis=-1)
    a0 = alpha.sum()
    return (gammaln(n + 1) - gammaln(x + 1).sum(axis=-1) + gammaln(a0) - gammaln(n + a0)
            + (gammaln(x + alpha) - gammaln(alpha)).sum(axis=-1))


def dm_pvalue(x, alpha, max_sims, rng):
    n = int(x.sum())
    if n == 0:
        return 1.0
    obs = dm_logpmf(x.astype(float), alpha) + 1e-9
    done, extreme, batch = 0, 0, 1000
    while done < max_sims:
        b = min(batch, max_sims - done)
        probs = rng.dirichlet(alpha, size=b)
        probs = np.clip(probs, 0, None)
        probs /= probs.sum(axis=1, keepdims=True)
        sims = rng.multinomial(n, probs)
        extreme += int((dm_logpmf(sims.astype(float), alpha) <= obs).sum())
        done += b
        if (extreme + 1) / (done + 1) > 0.1:
            break
        batch = max_sims
    return (extreme + 1) / (done + 1)


def score_gene(task):
    gene, tx_ids, counts, samples, ref_all, a = task
    eps = a["rescale_factor"]
    gene_reads = counts.sum(axis=0)
    use = gene_reads >= a["min_gene_reads"]
    n_used = int((use & ref_all).sum())
    status = dict(gene=gene, n_samples_used=n_used, n_isoforms_tested=0,
                  **{s: r for s, r in zip(samples, np.round(gene_reads, 2))})
    if n_used - 1 < a["n_threshold"]:  # each sample's fit is to the others: n_threshold of them needed
        return gene, None, None, None, dict(status, status="low_n")
    # low usage / low count isoforms get pooled into 'other', they're mostly noise
    C = counts[:, use]
    N = gene_reads[use]
    S = [s for s, u in zip(samples, use) if u]
    ref = ref_all[use]
    n_scored = len(S)
    U = C / N
    keep = ((U[:, ref] >= a["min_usage"]) & (C[:, ref] >= a["min_reads"])).any(axis=1)
    if not keep.any():
        return gene, None, None, None, dict(status, status="no_isoform")
    names = [t for t, k in zip(tx_ids, keep) if k]
    cat_counts = C[keep]
    other = C[~keep].sum(axis=0)
    if (~keep).any() and other.sum() > 0:
        names = names + [OTHER]
        cat_counts = np.vstack([cat_counts, other])
    K = len(names)
    if K < 2:
        return gene, None, None, None, dict(status, status="single_isoform", n_isoforms_tested=1)
    cat_usage = cat_counts / N
    n_tested = int(keep.sum())
    rng = np.random.default_rng([a["seed"], zlib.crc32(gene.encode())])

    # samples that failed QC aren't reference, so they get compared to all the reference samples
    U_t = cat_usage[:n_tested]
    R_t = U_t * (1 - 2 * eps) + eps
    fit_mat = np.where(ref[None, :], R_t, np.nan)
    P1, P99 = loo_range(np.where(ref[None, :], U_t, np.nan))
    DELTA = np.where(U_t > P99, U_t - P99, np.where(U_t < P1, U_t - P1, 0.0))
    NF, AL, BE, EX = loo_beta(fit_mat, eps, a["n_threshold"])
    iso_rows = []
    for i in range(n_tested):
        u = U_t[i]
        base = dict(gene=gene, transcript_id=names[i])
        for j in range(n_scored):
            row = dict(sample=S[j], **base, n=int(NF[i, j]), gene_reads=N[j], transcript_reads=cat_counts[i, j],
                       usage=u[j], p1=P1[i, j], p99=P99[i, j], delta_usage=DELTA[i, j])
            al, be = AL[i, j], BE[i, j]
            if isinstance(al, str):
                row.update(alpha=al, beta=be, expected_usage=al, p_value=np.nan)
            else:
                k = int(round(cat_counts[i, j]))
                nn = int(round(N[j]))
                row.update(alpha=al, beta=be, expected_usage=al / (al + be),
                           p_value=betabinom_two_sided(min(k, nn), nn, al, be))
            iso_rows.append(row)

    # per gene: TVD between each sample's mix and the median of the others
    tvd = np.empty(n_scored)
    shift_tx, shift_val = [], []
    for j in range(n_scored):
        others = ref.copy()
        others[j] = False
        center = np.median(cat_usage[:, others], axis=1)
        center = center / center.sum() if center.sum() > 0 else np.full(K, 1.0 / K)
        d = cat_usage[:, j] - center
        tvd[j] = 0.5 * np.abs(d).sum()
        top = int(np.argmax(np.abs(d)))
        shift_tx.append(names[top])
        shift_val.append(d[top])

    near = nearest_tvd(cat_usage, ref)
    land_rows = []
    other_usage = cat_usage[-1] if names[-1] == OTHER else np.zeros(n_scored)
    base = dict(gene=gene, n_isoforms_tested=n_tested)
    P = (cat_usage * (1 - K * eps) + eps).T
    X = np.rint(cat_counts).astype(np.int64).T
    idx = np.arange(n_scored)
    for j in range(n_scored):
        alpha = fit_dirichlet(P[ref & (idx != j)])  # Dirichlet fit to the other (reference) samples
        land_rows.append(dict(sample=S[j], **base, n=int((ref & (idx != j)).sum()), gene_reads=N[j],
                              other_usage=other_usage[j], tvd=tvd[j], nearest_tvd=near[j],
                              max_shift_transcript=shift_tx[j], max_shift=shift_val[j],
                              dirichlet_precision=float(alpha.sum()),
                              p_value=dm_pvalue(X[j], alpha, a["dm_simulations"], rng)))

    mat = pd.DataFrame(np.full((K, len(samples)), np.nan), columns=samples)
    mat.loc[:, S] = cat_usage
    mat.insert(0, "transcript_id", names)
    mat.insert(0, "gene", gene)
    return gene, iso_rows, land_rows, mat, dict(status, status="tested", n_isoforms_tested=n_tested)


def add_padj(df):
    if df.empty or "p_value" not in df.columns:
        return df
    df["padj"] = np.nan
    for _, idx in df.groupby("sample").groups.items():
        p = df.loc[idx, "p_value"].to_numpy(dtype=float)
        ok = np.isfinite(p)
        if ok.any():
            adj = np.full(len(p), np.nan)
            adj[ok] = multipletests(p[ok], method="fdr_bh")[1]
            df.loc[idx, "padj"] = adj
    return df


def score_cohort(tx, samples, ref_all, settings, threads):
    tasks = [(str(g), sub["transcript_id"].astype(str).tolist(), sub[samples].to_numpy(dtype=float), samples,
              ref_all, settings) for g, sub in tx.groupby("gene_id", sort=True)]
    iso, land, mats, status, status_rows = [], [], [], {}, []
    with concurrent.futures.ProcessPoolExecutor(max_workers=max(1, threads)) as pool:
        for gene, iso_rows, land_rows, mat, info in pool.map(score_gene, tasks, chunksize=8):
            st = info["status"]
            status[st] = status.get(st, 0) + 1
            status_rows.append(info)
            if st == "tested":
                iso.extend(iso_rows)
                land.extend(land_rows)
                mats.append(mat)
    print("Genes: " + ", ".join(f"{v} {k}" for k, v in sorted(status.items())))
    iso_cols = ["alpha", "beta", "expected_usage", "p_value"]
    land_cols = ["dirichlet_precision", "p_value"]
    iso_df = pd.DataFrame(iso, columns=["sample", "gene", "transcript_id", "gene_reads", "transcript_reads", "usage",
                                        "n", "p1", "p99", "delta_usage"] + iso_cols)
    land_df = pd.DataFrame(land, columns=["sample", "gene", "gene_reads", "n_isoforms_tested", "other_usage", "n",
                                          "tvd", "nearest_tvd", "max_shift_transcript", "max_shift"] + land_cols)
    return add_padj(iso_df), add_padj(land_df), mats, status_rows


def main():
    print("9F - scoring isoform usage\n")
    args = parse_args()
    t0 = time.time()
    tx = pd.read_csv(args.tx_matrix, sep="\t")
    samples = [c for c in tx.columns if c not in ("transcript_id", "gene_id")]
    print(f"{len(tx)} transcripts, {tx['gene_id'].nunique()} genes, {len(samples)} samples")
    settings = dict(n_threshold=args.n_threshold, min_gene_reads=args.min_gene_reads,
                    min_usage=args.min_usage, min_reads=args.min_reads, rescale_factor=args.rescale_factor,
                    dm_simulations=args.dm_simulations, seed=args.seed)
    ref_all = np.ones(len(samples), dtype=bool)
    iso_df, land_df, mats, status_rows = score_cohort(tx, samples, ref_all, settings, args.threads)

    # sample QC: samples with way too many outlier genes get dropped and everything is refit
    iso_out, land_out = call_outliers(iso_df, land_df, args.padj, args.delta, args.tvd)
    counts = outlier_gene_counts(iso_out, land_out, samples)
    flagged = []
    thr, med, mad = (np.inf, np.nan, np.nan)
    if args.qc_mad_multiplier > 0:
        thr, med, mad = qc_threshold(counts.values, args.qc_mad_multiplier)
        flagged = [s for s, n in counts.items() if n > thr]
    print(f"sample QC: median {med:g} outlier genes, MAD {mad:g}, cutoff {thr:g}, "
          f"failed: {', '.join(flagged) if flagged else 'none'}")
    if flagged:
        ref_all = np.array([s not in set(flagged) for s in samples])
        print(f"refitting with {int(ref_all.sum())} reference samples")
        iso_df, land_df, mats, status_rows = score_cohort(tx, samples, ref_all, settings, args.threads)
    qc = pd.DataFrame(dict(sample=samples, n_outlier_genes=[int(counts.get(str(s), 0)) for s in samples],
                           median=med, mad=mad, threshold=thr,
                           qc=[QC_FAIL if s in set(flagged) else QC_PASS for s in samples],
                           reference=ref_all))

    os.makedirs(os.path.dirname(os.path.abspath(args.outprefix)), exist_ok=True)
    iso_df.to_csv(args.outprefix + "_transcript_usage_scores.tsv.gz", sep="\t", index=False)
    land_df.to_csv(args.outprefix + "_gene_isoform_landscape_scores.tsv.gz", sep="\t", index=False)
    mat_df = pd.concat(mats, ignore_index=True) if mats else pd.DataFrame(columns=["gene", "transcript_id"] + samples)
    mat_df.to_csv(args.outprefix + "_transcript_usage_matrix.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(status_rows, columns=["gene", "status", "n_samples_used", "n_isoforms_tested"] + samples).to_csv(
        args.outprefix + "_transcript_usage_gene_status.tsv", sep="\t", index=False)
    qc.to_csv(args.outprefix + "_transcript_usage_sample_qc.tsv", sep="\t", index=False)
    print(f"wrote {len(iso_df)} isoform rows, {len(land_df)} gene rows ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()