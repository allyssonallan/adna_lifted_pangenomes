"""Paired statistics shared by the follow-up scripts (same definitions as cov_stats.py)."""
import numpy as np
from scipy.stats import wilcoxon
NBOOT = 10000; SEED = 20261201; _idx = {}
def boot_ci(d):
    n = len(d)
    if n < 2: return np.nan, np.nan
    if n not in _idx: _idx[n] = np.random.default_rng(SEED).integers(0, n, (NBOOT, n))
    return tuple(np.percentile(np.median(d[_idx[n]], axis=1), [2.5, 97.5]))
def wil(d):
    d = d[np.isfinite(d)]
    if len(d) < 2 or not np.any(d != 0): return np.nan
    return float(wilcoxon(d, zero_method='wilcox', alternative='two-sided').pvalue)
def paired(t, r):
    ok = np.isfinite(t) & np.isfinite(r); t = t[ok]; r = r[ok]; d = t - r; n = len(d)
    if n == 0: return None
    lo, hi = boot_ci(d)
    rel = np.where(r != 0, 100 * d / np.where(r != 0, r, 1), np.nan); relf = rel[np.isfinite(rel)]
    rlo, rhi = boot_ci(relf) if len(relf) == n else (np.nan, np.nan)
    return dict(n_libraries=n, median_test=np.median(t), median_ref=np.median(r), median_diff=np.median(d), diff_ci95_low=lo, diff_ci95_high=hi,
                median_rel_diff_pct=np.median(relf) if len(relf) else np.nan, rel_ci95_low=rlo, rel_ci95_high=rhi, wilcoxon_p=wil(d),
                n_gain=int((d > 0).sum()), n_loss=int((d < 0).sum()), n_tie=int((d == 0).sum()))
