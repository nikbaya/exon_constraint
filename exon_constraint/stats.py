"""Observed/expected ratios, confidence intervals and z-scores.

Two 90% CIs are provided:
  * oe_ci_gnomad: exact re-implementation of gnomad_methods `oe_confidence_interval` (the LOEUF / misOEUF method):
    Poisson likelihood of `obs` on a grid of O/E = 0, 0.001, ..., 1.999, normalised cumulative sum, lower = last grid
    value with cumulative < alpha (0 if obs == 0), upper = first grid value with cumulative > 1 - alpha. The upper
    bound can never exceed 1.999, which binds often for small exons.
  * oe_ci_gamma: gamma quantiles (shape obs + 1, rate exp), i.e. the same posterior without the grid / truncation;
    identical to complex_constraint utils.generate_ci_low/high.
"""
import numpy as np
from scipy import stats

GNOMAD_GRID = np.arange(2000) / 1000.0


def oe_ci_gamma(obs, exp, alpha=0.05):
    obs, exp = np.asarray(obs, dtype=float), np.asarray(exp, dtype=float)
    with np.errstate(divide='ignore', invalid='ignore'):
        lower = stats.gamma.ppf(alpha, a=obs + 1) / exp
        upper = stats.gamma.ppf(1 - alpha, a=obs + 1) / exp
    bad = ~(exp > 0)
    lower[bad], upper[bad] = np.nan, np.nan
    return lower, upper


def oe_ci_gnomad(obs, exp, alpha=0.05, chunk=20_000):
    """Vectorised gnomad_methods.utils.constraint.oe_confidence_interval. NaN where exp <= 0 or missing."""
    obs, exp = np.asarray(obs, dtype=float), np.asarray(exp, dtype=float)
    lower, upper = np.full(obs.shape, np.nan), np.full(obs.shape, np.nan)
    ok = np.flatnonzero(exp > 0)
    for i in range(0, len(ok), chunk):
        idx = ok[i:i + chunk]
        dens = stats.poisson.pmf(obs[idx, None], exp[idx, None] * GNOMAD_GRID[None, :])
        cum = np.cumsum(dens, axis=1)
        norm = cum / cum[:, -1:]
        # hl.argmax / hl.argmin over the masked array return the FIRST index of the max / min, as numpy does
        lo_idx = np.argmax(np.where(norm < alpha, norm, -np.inf), axis=1)
        up_idx = np.argmin(np.where(norm > 1 - alpha, norm, np.inf), axis=1)
        lower[idx] = np.where(obs[idx] > 0, GNOMAD_GRID[lo_idx], 0.0)
        upper[idx] = GNOMAD_GRID[up_idx]
    return lower, upper


def z_raw(obs, exp):
    """gnomad_methods calculate_raw_z_score: sqrt((obs - exp)^2 / exp), positive when obs < exp."""
    obs, exp = np.asarray(obs, dtype=float), np.asarray(exp, dtype=float)
    with np.errstate(divide='ignore', invalid='ignore'):
        z = np.sqrt((obs - exp) ** 2 / exp) * np.where(obs > exp, -1, 1)
    z[~(exp > 0)] = np.nan
    return z


def add_oe_columns(df, groups):
    """For each group g with obs_g / exp_g columns, add oe_g, oe_ci_lower_g, oe_ci_upper_g (gnomAD grid method),
    oe_ci_lower_gamma_g, oe_ci_upper_gamma_g and z_raw_g. Modifies and returns df."""
    for g in groups:
        obs, exp = df[f'obs_{g}'].to_numpy(float), df[f'exp_{g}'].to_numpy(float)
        with np.errstate(divide='ignore', invalid='ignore'):
            df[f'oe_{g}'] = np.where(exp > 0, obs / exp, np.nan)
        df[f'oe_ci_lower_{g}'], df[f'oe_ci_upper_{g}'] = oe_ci_gnomad(obs, exp)
        df[f'oe_ci_lower_gamma_{g}'], df[f'oe_ci_upper_gamma_{g}'] = oe_ci_gamma(obs, exp)
        df[f'z_raw_{g}'] = z_raw(obs, exp)
    return df
