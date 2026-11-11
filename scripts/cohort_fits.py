# cohort_fits.py - within-cohort fits for the in-house junction (8B) and isoform (9F) tests.
#
# Every fit is leave-one-out: a sample is always compared with a fit to the OTHER samples, as a sample is compared
# with GTEx (never part of the GTEx fit). Within that, the fits follow the GTEx ones (5B1/5B2):
#   beta        scipy-equivalent MLE; when the samples' variance is below tol, the fixed fit
#               alpha = mean/tol, beta = (1 - mean)/tol (concentration 1/tol around the mean)
#   p1 / p99    1st and 99th percentiles of the OTHER samples (m of them): with m < 30, their minimum and
#               maximum; with m >= 30, the (k+1)-th smallest and largest, k = ceil(m * 0.01) (e.g. 30 others:
#               the 2nd and 29th ranked)
#   modified z  median and MAD of the other samples (MAD from the mean absolute deviation when it is ~0, and at
#               least tol, like the beta fit's floor, so a sample that differs from non-varying others is testable)
#
# All functions take a feature x sample matrix with NaN for "no value" (not covered, or not a reference sample).
# A sample with no value leaves nothing out: it gets the fit to every sample with a value. A fit to fewer than
# n_threshold samples is "low_n", as in the GTEx fits.

import numpy as np
from scipy.special import digamma, polygamma
from scipy.stats import beta as beta_dist

TRIM_MIN_OTHERS = 30  # p1/p99 are the others' minimum/maximum below this many other samples
MODZ_CONST = 0.6745
MEANAD_CONST = 0.7979


def fit_beta_one(x, tol, n_threshold):
    """(n, alpha, beta, expected) for one set of values, exactly as the GTEx fits (5B1 fit_beta_dist)"""
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < n_threshold:
        return n, "low_n", "low_n", "low_n"
    if float(np.var(x)) < tol:
        m = float(np.mean(x))
        return n, m / tol, (1.0 - m) / tol, m
    try:
        a, b, *_ = beta_dist.fit(x, floc=0, fscale=1)
        return n, float(a), float(b), float(a / (a + b))
    except Exception:
        return n, "error", "error", "error"


def _beta_mle_from_stats(xbar, var, s1, s2):
    """Newton MLE for many beta fits at once, from each fit's mean, variance, mean log x and mean log(1 - x)
    (the same maximum as scipy's beta.fit(floc=0, fscale=1), much faster)"""
    xbar, var = np.asarray(xbar, dtype=np.float64), np.asarray(var, dtype=np.float64)
    s1, s2 = np.asarray(s1, dtype=np.float64), np.asarray(s2, dtype=np.float64)
    k = len(xbar)
    with np.errstate(divide="ignore", invalid="ignore"):
        fac = xbar * (1 - xbar) / var - 1
    a = xbar * fac
    b = (1 - xbar) * fac
    bad0 = ~(np.isfinite(a) & np.isfinite(b) & (a > 0) & (b > 0))
    a[bad0] = 1.0
    b[bad0] = 1.0
    converged = np.zeros(k, dtype=bool)
    for _ in range(200):
        ab = a + b
        f1 = digamma(a) - digamma(ab) - s1
        f2 = digamma(b) - digamma(ab) - s2
        t_ab = polygamma(1, ab)
        j11 = polygamma(1, a) - t_ab
        j22 = polygamma(1, b) - t_ab
        j12 = -t_ab
        det = j11 * j22 - j12 * j12
        da = (j22 * f1 - j12 * f2) / det
        db = (j11 * f2 - j12 * f1) / det
        step = np.ones(k)
        for _h in range(60):
            ok = (a - step * da > 0) & (b - step * db > 0)
            if ok.all():
                break
            step = np.where(ok, step, step / 2)
        a_new = a - step * da
        b_new = b - step * db
        done = (np.abs(a_new - a) <= 1e-12 * np.abs(a_new)) & (np.abs(b_new - b) <= 1e-12 * np.abs(b_new))
        a, b = np.where(converged, a, a_new), np.where(converged, b, b_new)
        converged |= done
        if converged.all():
            break
    ok = converged & np.isfinite(a) & np.isfinite(b) & (a > 0) & (b > 0)
    return a, b, ok


def loo_beta(mat, tol, n_threshold):
    """leave-one-out beta fit for every feature x sample: object arrays (n, alpha, beta, expected), each cell the
    fit to the other samples (fit_beta_one on them). Sufficient statistics come from the row sums minus the
    sample's own value, so it's one vectorised Newton fit, not one scipy fit per cell"""
    mat = np.asarray(mat, dtype=np.float64)
    n_feat, n_samp = mat.shape
    shape = (n_feat, n_samp)
    out_a = np.full(shape, "low_n", dtype=object)
    out_b = np.full(shape, "low_n", dtype=object)
    out_e = np.full(shape, "low_n", dtype=object)
    if n_feat == 0 or n_samp == 0:
        return np.zeros(shape, dtype=np.int64), out_a, out_b, out_e

    valid = ~np.isnan(mat)
    x = np.where(valid, mat, 0.0)
    inner = valid & (x > 0) & (x < 1)
    edge = valid & ~inner
    with np.errstate(divide="ignore"):
        lx = np.where(inner, np.log(np.where(inner, x, 0.5)), 0.0)
        l1x = np.where(inner, np.log1p(-np.where(inner, x, 0.5)), 0.0)

    def loo(v):  # row sum minus the cell's own value (nothing to subtract where the cell has no value)
        return v.sum(axis=1, keepdims=True) - v

    m = np.broadcast_to(valid.sum(axis=1, keepdims=True) - valid.astype(np.int64), shape).copy()
    n_edge = loo(edge.astype(np.int64))
    with np.errstate(divide="ignore", invalid="ignore"):
        xbar = loo(x) / m
        var = np.maximum(loo(x * x) / m - xbar * xbar, 0.0)
        s1 = loo(lx) / m
        s2 = loo(l1x) / m

    fit = m >= n_threshold
    flat = var < tol
    fixed = fit & flat
    mle = fit & ~flat & (n_edge == 0)
    slow = fit & ~flat & (n_edge > 0)  # a 0 or 1 among the others: scipy's fit

    if fixed.any():  # (almost) no variance: the GTEx fits' fixed fit around the others' mean
        mm = xbar[fixed]
        out_a[fixed] = list(mm / tol)
        out_b[fixed] = list((1.0 - mm) / tol)
        out_e[fixed] = list(mm)

    if mle.any():
        a, b, ok = _beta_mle_from_stats(xbar[mle], var[mle], s1[mle], s2[mle])
        ii, jj = np.nonzero(mle)
        out_a[ii[ok], jj[ok]] = list(a[ok])
        out_b[ii[ok], jj[ok]] = list(b[ok])
        out_e[ii[ok], jj[ok]] = list(a[ok] / (a[ok] + b[ok]))
        slow[ii[~ok], jj[~ok]] = True  # Newton didn't converge

    for i, j in zip(*np.nonzero(slow)):
        others = mat[i, valid[i] & (np.arange(n_samp) != j)] if valid[i, j] else mat[i, valid[i]]
        _, a, b, e = fit_beta_one(others, tol, n_threshold)
        out_a[i, j], out_b[i, j], out_e[i, j] = a, b, e
    return m, out_a, out_b, out_e


def loo_range(mat):
    """leave-one-out 1st/99th percentiles (p1, p99) for every feature x sample: the others' minimum/maximum when
    there are fewer than TRIM_MIN_OTHERS of them, otherwise the (k+1)-th smallest/largest, k = ceil(m * 0.01)"""
    mat = np.asarray(mat, dtype=np.float64)
    n_feat, n_samp = mat.shape
    p1 = np.full((n_feat, n_samp), np.nan)
    p99 = np.full((n_feat, n_samp), np.nan)
    if n_feat == 0 or n_samp == 0:
        return p1, p99
    valid = ~np.isnan(mat)
    n = valid.sum(axis=1)
    order = np.argsort(np.where(valid, mat, np.inf), axis=1, kind="stable")
    sorted_vals = np.take_along_axis(mat, order, axis=1)
    rank = np.empty_like(order)
    np.put_along_axis(rank, order, np.arange(n_samp)[None, :].repeat(n_feat, axis=0), axis=1)
    m = np.where(valid, n[:, None] - 1, n[:, None])  # how many others
    k = np.where(m < TRIM_MIN_OTHERS, 0, np.ceil(m * 0.01).astype(np.int64))
    lo_idx = k + (valid & (k >= rank))  # k-th smallest of the others (skip the sample's own position)
    hi_idx = (m - 1 - k) + (valid & ((m - 1 - k) >= rank))
    ok = m >= 1
    rows = np.arange(n_feat)[:, None].repeat(n_samp, axis=1)
    p1[ok] = sorted_vals[rows[ok], np.clip(lo_idx, 0, n_samp - 1)[ok]]
    p99[ok] = sorted_vals[rows[ok], np.clip(hi_idx, 0, n_samp - 1)[ok]]
    return p1, p99


def loo_modz(mat, tol, n_threshold):
    """leave-one-out median and MAD for every feature x sample: object arrays (n, median, mad); "low_n" when
    fewer than n_threshold others; the MAD is at least tol"""
    mat = np.asarray(mat, dtype=np.float64)
    n_feat, n_samp = mat.shape
    valid = ~np.isnan(mat)
    m = valid.sum(axis=1, keepdims=True) - valid.astype(np.int64)
    out_med = np.full((n_feat, n_samp), "low_n", dtype=object)
    out_mad = np.full((n_feat, n_samp), "low_n", dtype=object)
    for j in range(n_samp):
        others = mat.copy()
        others[:, j] = np.nan
        ok = m[:, j] >= n_threshold
        if not ok.any():
            continue
        with np.errstate(all="ignore"):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=RuntimeWarning)
                med = np.nanmedian(others[ok], axis=1)
                dev = np.abs(others[ok] - med[:, None])
                mad = np.nanmedian(dev, axis=1)
                meanad = np.nanmean(dev, axis=1)
        mad = np.where(mad < tol, meanad * (MODZ_CONST / MEANAD_CONST), mad)
        # others that (almost) don't vary: the MAD is floored at tol, as the beta fit's variance is (the GTEx rule),
        # so a sample that differs is still testable (with the sample left out, nothing else lifts the spread)
        mad = np.maximum(mad, tol)
        rows = np.nonzero(ok)[0]
        out_med[rows, j] = list(med)
        out_mad[rows, j] = list(mad)
    return m, out_med, out_mad