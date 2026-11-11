# 8B - fit each junction metric across the group (beta-binomial or modified z) and score every sample
# and haplotype against the rest
#
# Every fit is leave-one-out, as against GTEx (a sample is never in its own fit): each sample (and its haplotypes)
# is tested against a fit to all the OTHER samples of the group - beta-binomial, or median/MAD for the modified z -
# and its delta is measured against the others' 1st-99th percentiles. The fits follow the GTEx ones (5B1/5B2),
# including the fixed fit alpha = mean/tol, beta = (1-mean)/tol when the samples barely vary; they're in
# cohort_fits.py, shared with 9F. n_<metric> is the number of samples in that sample's fit (n - 1 when the sample
# has a value). Two samples sharing the same aberrant junction still sit in each other's fit, which widens it;
# such recurrent events can miss significance.

from __future__ import annotations

import os
import argparse
import warnings
import traceback
import time
from typing import List, Optional, Tuple

import numpy as np
import pandas as pd
import concurrent.futures
from scipy.stats import betabinom
from statsmodels.stats.multitest import multipletests
from pandas.errors import PerformanceWarning
from bed_utils import load_bed
from common import OUTPUT_COLS, select_output_columns
from cohort_fits import MODZ_CONST, loo_beta, loo_modz, loo_range

warnings.filterwarnings("ignore", category=PerformanceWarning)
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", message=".*Glyph.*missing from font.*", category=UserWarning)
warnings.filterwarnings("ignore", message=".*Adding colorbar to a different Figure.*", category=UserWarning)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Fits distributions, runs statistical tests, applies FDR correction, "
                     "and writes a combined scored TSV for cohort junction analysis (step 8B)."
    )
    p.add_argument("--manifest",                   required=True,
                   help="gene -> result-file manifest TSV from _8A_cohort_junction_analysis.py.")
    p.add_argument("--bed",                        required=True)
    p.add_argument("--outprefix",                  required=True)
    p.add_argument("--approx",                     action="store_true")
    p.add_argument("--has-ipa",                    action="store_true",
                   help="Set if --genome was provided to _8A_cohort_junction_analysis.py "
                        "(enables testing junction_IPA_ratio as a metric).")
    p.add_argument("--coverage-threshold",         type=int,   default=20)
    p.add_argument("--phasing-threshold",          type=float, default=0.5,
                   help="Minimum fraction of bulk coverage that must be phased "
                        "(hap1+hap2 denom / bulk denom) for haplotype metrics to be scored.")
    p.add_argument("--PSI-rescale-factor",         type=float, default=1e-3)
    p.add_argument("--n-threshold",                type=int,   default=30)
    p.add_argument("--method",                     required=True,
                   choices=["beta_binomial", "modified_zscore"],
                   help="Statistical method to use for scoring.")
    p.add_argument("--no-ss-IR",                   action="store_true")
    p.add_argument("--threads",                    type=int,   default=1)
    p.add_argument("--test-n-genes",               type=int,   default=None)
    return p.parse_args()


def load_manifest(path: str) -> List[Tuple[str, Optional[str]]]:
    df = pd.read_csv(path, sep="\t", dtype=str)
    rows: List[Tuple[str, Optional[str]]] = []
    for _, row in df.iterrows():
        gene = row["gene"]
        path_val = row.get("result_path")
        rows.append((gene, None if (pd.isna(path_val) or path_val == "None") else path_val))
    n_with_data = sum(1 for _, p in rows if p is not None)
    print(f"Manifest loaded: {len(rows)} gene(s), {n_with_data} with results")
    return rows


def load_gene_raw_metrics(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str)
    for col in df.columns:
        try:
            df[col] = pd.to_numeric(df[col])
        except (ValueError, TypeError):
            pass
    return df


def _betabinom_test_rows(args):
    usage, coverage, alpha_v, beta_v, val, cov_thresh = args
    valid = (np.isfinite(usage) & np.isfinite(coverage) &
             np.isfinite(alpha_v) & np.isfinite(beta_v) & np.isfinite(val) &
             (coverage >= cov_thresh))
    p = np.full(len(usage), np.nan)
    if valid.any():
        u   = np.round(usage[valid]).astype(int)
        cv  = np.round(coverage[valid]).astype(int)
        lte = betabinom.cdf(u, cv, alpha_v[valid], beta_v[valid])
        gte = betabinom.cdf(cv - u, cv, beta_v[valid], alpha_v[valid])
        p[valid] = np.clip(2.0 * np.minimum(lte, gte), 0.0, 1.0)
    return p


def beta_binomial_test_chunk(
    df: pd.DataFrame,
    coverage_threshold: int,
    metric_col: str,
    usage_col: str,
    coverage_col: str,
    p_col: str,
    threads: int = 1,
) -> pd.DataFrame:
    df = df.copy()
    usage    = df[usage_col].to_numpy(dtype=float)
    coverage = df[coverage_col].to_numpy(dtype=float)
    alpha_v  = pd.to_numeric(df[f"alpha_{metric_col}"], errors="coerce").to_numpy()
    beta_v   = pd.to_numeric(df[f"beta_{metric_col}"],  errors="coerce").to_numpy()
    val      = df[metric_col].to_numpy(dtype=float)

    p = _betabinom_test_rows((usage, coverage, alpha_v, beta_v, val, coverage_threshold))

    df[p_col] = p
    return df


_MODZ_CONST = MODZ_CONST




# BH within each sample, not across the whole cohort
def bh_by_sample(p_values, samples):
    p = np.asarray(p_values, dtype=float)
    samples = np.asarray(samples, dtype=object)
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    for s in pd.unique(samples[ok]):
        idx = np.nonzero(ok & (samples == s))[0]
        out[idx] = multipletests(p[idx], method="fdr_bh")[1]
    return out


# range of everyone else, so the sample can't stretch its own range
def _run_one_metric(
    combined_df:        pd.DataFrame,
    metric_col:         str,
    rescaled_col:       str,
    usage_col:          str,
    coverage_col:       str,
    id_col:             str,
    coverage_threshold: int,
    phasing_threshold:  float,
    PSI_rescale_factor: float,
    n_threshold:        int,
    threads:            int,
    method:             str,
) -> pd.DataFrame:
    is_ss_metric = metric_col in ("5ss_IR_ratio", "3ss_IR_ratio")

    if is_ss_metric:
        ss_pos_col = "5ss" if metric_col == "5ss_IR_ratio" else "3ss"
        combined_df = combined_df.copy()
        combined_df["_ss_id"] = combined_df["region"].str.split(":").str[0] + "_" + \
                                  combined_df[ss_pos_col].astype(str)
        fit_id_col = "_ss_id"
    else:
        fit_id_col = id_col

    # fit on bulk values only. the 5'/3' IR metrics get fit per splice site
    bulk_sub = combined_df[combined_df["phasing"] == "bulk"][
        ["sample", fit_id_col, coverage_col, rescaled_col, metric_col]
    ].copy()

    low_cov = bulk_sub[coverage_col].to_numpy(dtype=float) < coverage_threshold
    rvals   = np.array(pd.to_numeric(bulk_sub[rescaled_col], errors="coerce"), dtype=float)
    rvals[low_cov] = np.nan

    bulk_wide = (
        bulk_sub.assign(**{rescaled_col: rvals})
        .drop_duplicates(subset=["sample", fit_id_col])
        .pivot(index=fit_id_col, columns="sample", values=rescaled_col)
        .astype(np.float32)
    )

    n_col   = f"n_{metric_col}"
    p1_col  = f"p1_{metric_col}"
    p99_col = f"p99_{metric_col}"
    delta_col = f"delta_{metric_col}"
    if method == "beta_binomial":
        alpha_col    = f"alpha_{metric_col}"
        beta_col     = f"beta_{metric_col}"
        expected_col = f"expected_{metric_col}"
        p_col        = f"p_value_{metric_col}"
        fit_indicator_col = alpha_col
        empty_cols = (alpha_col, beta_col, expected_col, p1_col, p99_col, delta_col, p_col)
    else:
        median_col = f"median_{metric_col}"
        mad_col    = f"mad_{metric_col}"
        modz_col   = f"modz_{metric_col}"
        fit_indicator_col = median_col
        empty_cols = (median_col, mad_col, modz_col, p1_col, p99_col, delta_col)

    if bulk_wide.empty:
        combined_df[n_col] = 0
        for col in empty_cols:
            combined_df[col] = "low_n"
        return combined_df

    # a sample's fit needs n_threshold other covered samples, otherwise it's "low_n"
    mat        = bulk_wide.to_numpy(dtype=np.float32)
    feat_names = bulk_wide.index.tolist()

    if method == "beta_binomial":
        # one fit per feature and sample, leaving that sample out
        n_loo, a_loo, b_loo, e_loo = loo_beta(mat, PSI_rescale_factor, n_threshold)
        beta_df = pd.DataFrame({
            fit_id_col:   np.repeat(np.asarray(feat_names, dtype=object), mat.shape[1]),
            "sample":     np.tile(np.asarray(bulk_wide.columns, dtype=object), mat.shape[0]),
            n_col:        n_loo.ravel(),
            alpha_col:    a_loo.ravel(),
            beta_col:     b_loo.ravel(),
            expected_col: e_loo.ravel(),
        })
        # haplotype rows use their sample's fit
        combined_df = combined_df.merge(beta_df, on=[fit_id_col, "sample"], how="left")
        combined_df[n_col] = combined_df[n_col].fillna(0)
        for col in (alpha_col, beta_col, expected_col):
            combined_df[col] = combined_df[col].fillna("low_n")
    else:
        # median and MAD of the other samples, for each feature and sample
        n_loo, med_loo, mad_loo = loo_modz(mat, PSI_rescale_factor, n_threshold)
        modz_df = pd.DataFrame({
            fit_id_col: np.repeat(np.asarray(feat_names, dtype=object), mat.shape[1]),
            "sample":   np.tile(np.asarray(bulk_wide.columns, dtype=object), mat.shape[0]),
            n_col:      n_loo.ravel(),
            median_col: med_loo.ravel(),
            mad_col:    mad_loo.ravel(),
        })
        combined_df = combined_df.merge(modz_df, on=[fit_id_col, "sample"], how="left")
        combined_df[n_col] = combined_df[n_col].fillna(0)
        for col in (median_col, mad_col):
            combined_df[col] = combined_df[col].fillna("low_n")

    # score everything, then flag low coverage and haplotypes that are barely phased
    fit_vals     = combined_df[fit_indicator_col]
    is_low_n     = fit_vals == "low_n"
    is_error     = fit_vals == "error"
    is_no_var    = fit_vals == "no_variance"
    has_fit      = ~is_low_n & ~is_error & ~is_no_var
    coverage_arr = combined_df[coverage_col].to_numpy(dtype=float)
    has_cov      = coverage_arr >= coverage_threshold

    is_hap = combined_df["phasing"].isin(["hap1", "hap2"])
    bulk_denom = (
        combined_df[combined_df["phasing"] == "bulk"]
        [["sample", fit_id_col, coverage_col]]
        .rename(columns={coverage_col: "_bulk_denom"})
    )
    hap_denom_sum = (
        combined_df[is_hap]
        .groupby(["sample", fit_id_col])[coverage_col]
        .sum()
        .reset_index()
        .rename(columns={coverage_col: "_hap_denom_sum"})
    )
    phased_check = bulk_denom.merge(hap_denom_sum, on=["sample", fit_id_col], how="left")
    phased_check["_low_phased"] = (
        phased_check["_bulk_denom"].fillna(0) * phasing_threshold
        > phased_check["_hap_denom_sum"].fillna(0)
    )
    lp_map = phased_check.set_index(["sample", fit_id_col])["_low_phased"].to_dict()
    _lp_keys = list(zip(combined_df["sample"], combined_df[fit_id_col]))
    is_low_phased = pd.Series(
        [lp_map.get(k, False) for k in _lp_keys],
        index=combined_df.index,
        dtype=bool,
    )
    is_low_phased_hap = is_hap & is_low_phased & has_cov

    raw_vals = np.array(pd.to_numeric(bulk_sub[metric_col], errors="coerce"), dtype=float)
    raw_vals[low_cov] = np.nan
    raw_wide = (
        bulk_sub.assign(**{metric_col: raw_vals})
        .drop_duplicates(subset=["sample", fit_id_col])
        .pivot(index=fit_id_col, columns="sample", values=metric_col)
        .reindex(index=bulk_wide.index, columns=bulk_wide.columns)
    )
    p1_wide, p99_wide = loo_range(raw_wide.to_numpy(dtype=np.float64))
    range_long = pd.DataFrame({
        fit_id_col: np.repeat(np.asarray(feat_names, dtype=object), mat.shape[1]),
        "sample":   np.tile(np.asarray(bulk_wide.columns, dtype=object), mat.shape[0]),
        p1_col:     p1_wide.ravel(),
        p99_col:    p99_wide.ravel(),
    })
    combined_df = combined_df.merge(range_long, on=[fit_id_col, "sample"], how="left")
    for pc in (p1_col, p99_col):
        combined_df[pc] = combined_df[pc].where(combined_df[pc].notna(), other="low_n")

    raw_v      = pd.to_numeric(combined_df[metric_col], errors="coerce")
    p1_v       = pd.to_numeric(combined_df[p1_col],       errors="coerce")
    p99_v      = pd.to_numeric(combined_df[p99_col],      errors="coerce")
    delta_num  = np.where(
        raw_v > p99_v, raw_v - p99_v,
        np.where(raw_v < p1_v, raw_v - p1_v, 0.0)
    )
    delta_v = pd.Series(delta_num, index=combined_df.index).astype(object)
    delta_v[is_low_n]                    = "low_n"
    delta_v[is_error]                    = "error"
    delta_v[is_no_var]                   = "no_variance"
    delta_v[has_fit & ~has_cov]          = "low_coverage"
    delta_v[has_fit & is_low_phased_hap] = "low_phased_coverage"
    combined_df[delta_col] = delta_v

    if method == "beta_binomial":
        combined_df[p_col] = pd.Series(np.nan, index=combined_df.index, dtype=object)
        combined_df.loc[is_low_n,                    p_col] = "low_n"
        combined_df.loc[is_error,                    p_col] = "error"
        combined_df.loc[has_fit & ~has_cov,          p_col] = "low_coverage"
        combined_df.loc[has_fit & is_low_phased_hap, p_col] = "low_phased_coverage"

        testable = combined_df[has_fit & has_cov & ~is_low_phased_hap].copy()
        if len(testable) > 0:
            orig_index = testable.index
            tested = beta_binomial_test_chunk(
                testable.reset_index(drop=True),
                coverage_threshold, metric_col, usage_col, coverage_col, p_col,
                threads,
            )
            combined_df.loc[orig_index, p_col] = tested[p_col].values
    else:
        combined_df[modz_col] = pd.Series(np.nan, index=combined_df.index, dtype=object)
        combined_df.loc[is_low_n,                    modz_col] = "low_n"
        combined_df.loc[is_no_var,                    modz_col] = "no_variance"
        combined_df.loc[has_fit & ~has_cov,          modz_col] = "low_coverage"
        combined_df.loc[has_fit & is_low_phased_hap, modz_col] = "low_phased_coverage"

        testable = has_fit & has_cov & ~is_low_phased_hap
        if testable.any():
            rescaled_v2 = pd.to_numeric(combined_df.loc[testable, rescaled_col], errors="coerce")
            median_v   = pd.to_numeric(combined_df.loc[testable, median_col],   errors="coerce")
            mad_v      = pd.to_numeric(combined_df.loc[testable, mad_col],      errors="coerce")
            modz_v     = _MODZ_CONST * (rescaled_v2 - median_v) / mad_v
            combined_df.loc[testable, modz_col] = modz_v.astype(object)

    if is_ss_metric:
        combined_df = combined_df.drop(columns=["_ss_id"])

    return combined_df


def run_all_metrics(
    combined_df:        pd.DataFrame,
    coverage_threshold: int,
    phasing_threshold:  float,
    PSI_rescale_factor: float,
    n_threshold:        int,
    threads:            int,
    has_ipa:            bool,
    method:             str,
    no_ss_ir:           bool = False,
) -> pd.DataFrame:
    metrics = [
        ("junction_PSI_approx", "rescaled_junction_PSI_approx", "junction_usage", "junction_coverage_approx", "junction"),
        ("junction_PSI",        "rescaled_junction_PSI",        "junction_usage", "junction_coverage",        "junction"),
        ("junction_full_IR_ratio", "rescaled_junction_full_IR_ratio", "junction_full_IR_count", "junction_coverage", "junction"),
    ]
    if not no_ss_ir:
        metrics.insert(2, ("5ss_IR_ratio", "rescaled_5ss_IR_ratio", "5ss_usage", "5ss_coverage", "junction"))
        metrics.insert(3, ("3ss_IR_ratio", "rescaled_3ss_IR_ratio", "3ss_usage", "3ss_coverage", "junction"))
    if has_ipa:
        metrics.append(
            ("junction_IPA_ratio", "rescaled_junction_IPA_ratio", "junction_IPA_count", "5ss_coverage", "junction")
        )
    for metric_col, rescaled_col, usage_col, coverage_col, id_col in metrics:
        if metric_col not in combined_df.columns:
            continue
        combined_df = _run_one_metric(
            combined_df, metric_col, rescaled_col, usage_col, coverage_col,
            id_col, coverage_threshold, phasing_threshold, PSI_rescale_factor,
            n_threshold, threads, method,
        )
    return combined_df


def run_gene_stats_pipeline(
    gene:                str,
    combined:            pd.DataFrame,
    approx_only:         bool,
    coverage_threshold:  int,
    phasing_threshold:   float,
    PSI_rescale_factor:  float,
    n_threshold:         int,
    threads:             int,
    has_ipa:             bool,
    no_ss_ir:            bool,
    method:              str,
) -> pd.DataFrame:
    print(f"  Gene: {gene}  Fitting + scoring ({method}) ...")
    t0 = time.time()

    if approx_only:
        combined = _run_one_metric(
            combined, "junction_PSI_approx", "rescaled_junction_PSI_approx",
            "junction_usage", "junction_coverage_approx", "junction",
            coverage_threshold, phasing_threshold, PSI_rescale_factor, n_threshold,
            threads, method,
        )
    else:
        combined = run_all_metrics(combined, coverage_threshold, phasing_threshold,
                                   PSI_rescale_factor, n_threshold, threads, has_ipa,
                                   method, no_ss_ir)

    fit_prefix  = "alpha_" if method == "beta_binomial" else "median_"
    test_prefix = "p_value_" if method == "beta_binomial" else "modz_"
    not_fittable = ("low_n", "error") if method == "beta_binomial" else ("low_n", "no_variance")

    test_cols_present = [c for c in combined.columns if c.startswith(test_prefix)]
    n_fit = 0; n_tests = 0
    bulk_combined = combined[combined["phasing"] == "bulk"]
    for test_col in test_cols_present:
        mc    = test_col.replace(test_prefix, "")
        a_col = f"{fit_prefix}{mc}"
        if a_col not in combined.columns: continue
        is_ss = any(x in test_col for x in ("5ss_IR_ratio", "3ss_IR_ratio"))
        if is_ss:
            ss_col = "5ss" if "5ss" in test_col else "3ss"
            if ss_col in bulk_combined.columns:
                n_fit += int(
                    bulk_combined[~bulk_combined[a_col].isin(not_fittable)][ss_col].nunique()
                )
        else:
            n_fit += int(
                bulk_combined[~bulk_combined[a_col].isin(not_fittable)]["junction"].nunique()
            )
        n_tests += int(pd.to_numeric(combined[test_col], errors="coerce").notna().sum())
    print(f"       → fit {n_fit:,} distributions and scored {n_tests:,} rows "
          f"({time.time()-t0:.2f}s)")
    return combined


def _score_one_gene(task):
    import io, contextlib
    (gene, path, approx_only, coverage_threshold, phasing_threshold, PSI_rescale_factor,
     n_threshold, has_ipa, no_ss_ir, method) = task
    buf = io.StringIO()
    t_gene = time.time()
    with contextlib.redirect_stdout(buf):
        try:
            combined = load_gene_raw_metrics(path)
            res = run_gene_stats_pipeline(
                gene, combined, approx_only, coverage_threshold, phasing_threshold,
                PSI_rescale_factor, n_threshold, 1, has_ipa, no_ss_ir, method,
            )
        except Exception as e:
            print(f"[ERROR] Gene {gene}: {e}"); traceback.print_exc(file=buf)
            res = None
        print(f"  {gene} complete ({time.time() - t_gene:.0f}s)")
    return res, buf.getvalue()


def main() -> None:
    print("\n" + "*"*80)
    print("  Cohort Junction Fitting & Scoring")
    print("*"*80 + "\n")

    args        = parse_args()
    approx_only = args.approx
    method      = args.method

    print(f"Method: {method}")

    prefix        = args.outprefix.rstrip("/")
    outdir        = os.path.dirname(os.path.abspath(prefix))
    prefix_name   = os.path.basename(prefix)
    base_results  = os.path.join(outdir, f"{prefix_name}_results_{method}")
    sentinel_path = os.path.join(outdir, f"{prefix_name}_scoring.done")

    def _results_dir():
        os.makedirs(base_results, exist_ok=True); return base_results

    gene_info = load_bed(args.bed)
    manifest  = load_manifest(args.manifest)

    manifest_valid = [(g, p) for g, p in manifest if p is not None]
    missing_from_bed = set(g for g, _ in manifest_valid) - set(gene_info)
    if missing_from_bed:
        print(f"[WARNING] {len(missing_from_bed)} gene(s) in manifest not in BED, skipping: {sorted(missing_from_bed)}")
    manifest_valid = [(g, p) for g, p in manifest_valid if g in gene_info]

    if args.test_n_genes is not None:
        manifest_valid = manifest_valid[:args.test_n_genes]
        print(f"[INFO] --test-n-genes {args.test_n_genes}: processing first {len(manifest_valid)} gene(s) only.")

    n_genes = len(manifest_valid)
    _metrics = ["PSI_approx"]
    if not approx_only:
        _metrics += ["PSI", "full_IR_ratio"]
        if not args.no_ss_IR:
            _metrics += ["5ss_IR_ratio", "3ss_IR_ratio"]
        if args.has_ipa:
            _metrics.append("IPA_ratio")
    print(f"\nWill process {n_genes} gene(s)")
    print(f"Metrics: {', '.join(_metrics)}")
    print(f"Worker processes (genes scored in parallel): {args.threads}\n")

    if n_genes == 0:
        print("[WARNING] Manifest has no genes with results -- this group's cohort_junction_analysis "
              "run either skipped entirely (see that rule's --note output) or every gene failed.")
        results_subdir = _results_dir()
        all_scored_path = os.path.join(results_subdir, "all_scored_results.tsv")
        pd.DataFrame(columns=OUTPUT_COLS).to_csv(all_scored_path, sep="\t", index=False)
        with open(os.path.join(results_subdir, "method.txt"), "w") as fh:
            fh.write(method + "\n")
        with open(os.path.join(results_subdir, "computed_metrics.txt"), "w") as fh:
            pass
        with open(sentinel_path, "w") as fh:
            fh.write(f"done\nmethod={method}\nall_scored={all_scored_path}\n")
        print("\nDone (nothing to do).")
        return

    # merge genes, do the per-sample BH, tidy columns
    def _finalize_results(
        all_results: List[pd.DataFrame],
        computed_metrics: List[str],
    ) -> Optional[pd.DataFrame]:
        if not all_results: return None

        total_rows = sum(len(r) for r in all_results)
        print(f"\n{'=' * 70}")
        if method == "beta_binomial":
            print("  Correcting p-values and assembling results...")
        else:
            print("  Assembling cohort-wide results...")
        print(f"{'=' * 70}")
        t_fdr = time.time()

        final_df = pd.concat(all_results, ignore_index=True)
        final_df = final_df.sort_values(
            ["gene", "junction", "sample", "phasing"], ignore_index=True
        )

        fmt_df = final_df.copy()

        if method == "beta_binomial":
            print(f"\n  Applying FDR-BH within each sample ({total_rows:,} rows across {len(computed_metrics)} metric(s)) ...")
            for mc in computed_metrics:
                p_col    = f"p_value_{mc}"
                padj_col = f"padj_{mc}"
                if p_col not in fmt_df.columns: continue
                p_vals = pd.to_numeric(fmt_df[p_col], errors="coerce")
                is_ss  = mc in ("5ss_IR_ratio", "3ss_IR_ratio")
                if is_ss:
                    ss_pos_col = "5ss" if "5ss" in mc else "3ss"
                    key_cols = ["sample", "gene", "phasing", ss_pos_col]
                    if fmt_df[key_cols].isna().any().any():
                        raise ValueError(f"missing values in {key_cols}; cannot group {mc} tests")
                    grp = fmt_df.groupby(key_cols, sort=False, dropna=False).ngroup().to_numpy()
                    first = ~fmt_df.duplicated(subset=key_cols, keep="first").to_numpy()
                    dedup_p = p_vals[first]
                    padj_dedup = bh_by_sample(dedup_p.to_numpy(), fmt_df["sample"].to_numpy()[first])
                    fmt_df[padj_col] = list(padj_dedup[grp])
                else:
                    p_str  = fmt_df[p_col]
                    valid  = p_vals.notna()
                    padj_vals = p_str.copy().astype(object)
                    padj_vals[valid] = bh_by_sample(p_vals[valid].to_numpy(), fmt_df["sample"][valid].to_numpy())
                    is_sentinel = ~valid & p_str.notna()
                    padj_vals[is_sentinel] = p_str[is_sentinel]
                    fmt_df[padj_col] = padj_vals

        fmt_df = select_output_columns(fmt_df)
        print(f"       Done ({time.time()-t_fdr:.2f}s)")
        return fmt_df

    # score in parallel, write results + the sentinel file snakemake waits on
    gene_args = [
        (gene, path, approx_only, args.coverage_threshold, args.phasing_threshold,
         args.PSI_rescale_factor, args.n_threshold, args.has_ipa, args.no_ss_IR, method)
        for gene, path in manifest_valid
    ]
    ordered: List[Optional[pd.DataFrame]] = [None] * len(gene_args)
    with concurrent.futures.ProcessPoolExecutor(max_workers=max(1, args.threads)) as pool:
        futs = {pool.submit(_score_one_gene, ga): i for i, ga in enumerate(gene_args)}
        for fut in concurrent.futures.as_completed(futs):
            i = futs[fut]
            res, log_text = fut.result()
            print(log_text, end="")
            ordered[i] = res
    all_results: List[pd.DataFrame] = [r for r in ordered if r is not None and len(r)]

    if not all_results:
        print("[WARNING] No gene produced usable results (every gene errored, or "
              "produced empty output, during statistical testing).")
        results_subdir = _results_dir()
        all_scored_path = os.path.join(results_subdir, "all_scored_results.tsv")
        pd.DataFrame(columns=OUTPUT_COLS).to_csv(all_scored_path, sep="\t", index=False)
        with open(os.path.join(results_subdir, "method.txt"), "w") as fh:
            fh.write(method + "\n")
        with open(os.path.join(results_subdir, "computed_metrics.txt"), "w") as fh:
            pass
        with open(sentinel_path, "w") as fh:
            fh.write(f"done\nmethod={method}\nall_scored={all_scored_path}\n")
        print("\nDone (nothing to do).")
        return

    sample_df    = all_results[0]
    test_prefix  = "p_value_" if method == "beta_binomial" else "modz_"
    computed_metrics = [c.replace(test_prefix, "") for c in sample_df.columns
                        if c.startswith(test_prefix)]

    final_df = _finalize_results(all_results, computed_metrics)
    if final_df is None:
        print("[WARNING] Result assembly produced no rows.")
        results_subdir = _results_dir()
        all_scored_path = os.path.join(results_subdir, "all_scored_results.tsv")
        pd.DataFrame(columns=OUTPUT_COLS).to_csv(all_scored_path, sep="\t", index=False)
        with open(os.path.join(results_subdir, "method.txt"), "w") as fh:
            fh.write(method + "\n")
        with open(os.path.join(results_subdir, "computed_metrics.txt"), "w") as fh:
            pass
        with open(sentinel_path, "w") as fh:
            fh.write(f"done\nmethod={method}\nall_scored={all_scored_path}\n")
        print("\nDone (nothing to do).")
        return

    results_subdir = _results_dir()

    def _write_tsv(df, path): df.to_csv(path, sep="\t", index=False)

    fmt_base = select_output_columns(final_df)
    n_genes_write = fmt_base["gene"].nunique()
    print(f"  Writing {n_genes_write} per-gene results files ...")
    t_w = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.threads) as ex:
        futs = [
            ex.submit(_write_tsv, gdf,
                      os.path.join(results_subdir, f"{g}.tsv"))
            for g, gdf in fmt_base.groupby("gene")
        ]
        for fut in concurrent.futures.as_completed(futs):
            fut.result()
    print(f"       File writes done ({time.time()-t_w:.2f}s)")

    all_scored_path = os.path.join(results_subdir, "all_scored_results.tsv")
    print(f"  Writing combined scored results → {all_scored_path} ...")
    t_all = time.time()
    final_df.to_csv(all_scored_path, sep="\t", index=False)
    print(f"       Done ({time.time()-t_all:.2f}s, {len(final_df):,} rows)")

    with open(os.path.join(results_subdir, "method.txt"), "w") as fh:
        fh.write(method + "\n")

    with open(os.path.join(results_subdir, "computed_metrics.txt"), "w") as fh:
        for mc in computed_metrics:
            fh.write(mc + "\n")

    with open(sentinel_path, "w") as fh:
        fh.write(f"done\nmethod={method}\nall_scored={all_scored_path}\n")

    print(f"\nSentinel written → {sentinel_path}")
    print("\nDone.")


if __name__ == "__main__":
    main()