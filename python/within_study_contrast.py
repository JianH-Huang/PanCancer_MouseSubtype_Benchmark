"""Within-study contrast scoring, exact permutation inference, equal-amplitude
wild bootstrap, and experimental-design guardrails for cross-species mouse-to-human
subtype matching.

Key statistical guarantees:
  1. Exhaustive enumeration (C(n1 + n2, n1) <= max_exhaustive, default 5000) uses
     exact p = count / M (minimum 2/M balanced, 1/M unbalanced).
  2. Monte Carlo sampling (> max_exhaustive) uses Phipson & Smyth (2010)
     p = (1 + count) / (B + 1) with minimum 1 / (B + 1).
  3. Cross-arm amplitude differences are tested under an equal-amplitude null
     using Chen-Qin (2010) variance-adjusted squared RMS and leverage-corrected
     Rademacher wild bootstrap (Davidson & Flachaire 2008).
  4. Built-in sex-composition guardrail prevents silent confounding across arms.
"""
from __future__ import annotations

import itertools
import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

ATOL = 1e-12
DEFAULT_MAX_EXHAUSTIVE = 5000


def exact_permutation_floor(
    n_plus: int,
    n_minus: int,
    max_exhaustive: int = DEFAULT_MAX_EXHAUSTIVE,
    n_mc: int = 5000,
) -> float:
    """Smallest attainable two-sided permutation p-value for group sizes (n_plus, n_minus)."""
    if n_plus < 1 or n_minus < 1:
        raise ValueError("Both group sizes must be positive integers.")
    total = math.comb(n_plus + n_minus, n_plus)
    if total <= max_exhaustive:
        return (2.0 if n_plus == n_minus else 1.0) / total
    return 1.0 / (n_mc + 1)


def check_sex_balance(
    sex_plus: Sequence[str],
    sex_minus: Sequence[str],
    min_n: int = 3,
) -> Dict[str, object]:
    """Audit sex composition across two arms and determine single-sex testability."""
    sa = [str(x).strip().lower() if x is not None else "" for x in sex_plus]
    sb = [str(x).strip().lower() if x is not None else "" for x in sex_minus]
    ca = {k: sa.count(k) for k in set(sa)}
    cb = {k: sb.count(k) for k in set(sb)}

    if set(ca) == {""} and set(cb) == {""}:
        return dict(
            status="not_recorded",
            testable=True,
            keep_plus=[True] * len(sa),
            keep_minus=[True] * len(sb),
            warning="Sex not recorded in either arm; sex confounding is unknown.",
        )

    pa = {k: v / len(sa) for k, v in ca.items()}
    pb = {k: v / len(sb) for k, v in cb.items()}
    if pa == pb:
        status = "same_sex" if len(ca) == 1 else "balanced_mix"
        return dict(
            status=status,
            testable=True,
            keep_plus=[True] * len(sa),
            keep_minus=[True] * len(sb),
            warning="",
        )

    best: Optional[Tuple[str, int]] = None
    for sex in ("male", "female"):
        m = min(ca.get(sex, 0), cb.get(sex, 0))
        if m >= min_n and (best is None or m > best[1]):
            best = (sex, m)

    if best is None:
        return dict(
            status="confounded_unmatchable",
            testable=False,
            keep_plus=None,
            keep_minus=None,
            warning=f"Arms differ in sex ({ca} vs {cb}) and lack >= {min_n} shared-sex samples.",
        )

    chosen = best[0]
    return dict(
        status=f"restricted_to_{chosen}",
        testable=True,
        keep_plus=[x == chosen for x in sa],
        keep_minus=[x == chosen for x in sb],
        warning=f"Arms differ in sex ({ca} vs {cb}); restricted to {chosen} samples.",
    )


def signature_centred_profiles(
    expr: np.ndarray,
    signature_indices: Sequence[np.ndarray],
    sample_cols: Sequence[int],
) -> np.ndarray:
    """Return (n_samples, n_signatures) matrix of sample-centred signature scores."""
    sub = np.asarray(expr[:, sample_cols], dtype=float)
    all_mean = sub.mean(axis=0)
    sig_means = np.vstack([sub[idx].mean(axis=0) for idx in signature_indices])
    return (sig_means - all_mean[None, :]).T


def within_study_contrast(
    expr: np.ndarray,
    signature_indices: Sequence[np.ndarray],
    idx_plus: Sequence[int],
    idx_minus: Sequence[int],
    max_exhaustive: int = DEFAULT_MAX_EXHAUSTIVE,
    n_mc: int = 5000,
    seed: int = 20261129,
) -> Dict[str, object]:
    """Compute signed contrast (idx_plus minus idx_minus) with valid permutation null."""
    cols = np.concatenate([np.asarray(idx_plus, dtype=int), np.asarray(idx_minus, dtype=int)])
    na, nt = len(idx_plus), len(cols)
    prof = signature_centred_profiles(expr, signature_indices, cols)  # (nt, n_sig)
    obs = prof[:na].mean(axis=0) - prof[na:].mean(axis=0)
    rms_obs = float(np.sqrt(np.mean(obs ** 2)))

    total_splits = math.comb(nt, na)
    exhaustive = total_splits <= max_exhaustive
    if exhaustive:
        combs = list(itertools.combinations(range(nt), na))
    else:
        rng = np.random.default_rng(seed)
        combs = [tuple(rng.choice(nt, na, replace=False)) for _ in range(n_mc)]

    null = np.empty((len(combs), prof.shape[1]), dtype=float)
    for j, c in enumerate(combs):
        mask = np.zeros(nt, dtype=bool)
        mask[list(c)] = True
        null[j] = prof[mask].mean(axis=0) - prof[~mask].mean(axis=0)

    null_rms = np.sqrt(np.mean(null ** 2, axis=1))
    n_c = len(combs)
    if exhaustive:
        p_floor = (2.0 if na * 2 == nt else 1.0) / n_c
        p_sig = (np.abs(null) >= np.abs(obs) - ATOL).sum(axis=0) / n_c
        p_amp = float((null_rms >= rms_obs - ATOL).sum()) / n_c
    else:
        p_floor = 1.0 / (n_c + 1)
        p_sig = (1 + (np.abs(null) >= np.abs(obs) - ATOL).sum(axis=0)) / (n_c + 1)
        p_amp = float(1 + (null_rms >= rms_obs - ATOL).sum()) / (n_c + 1)

    return dict(
        delta=obs,
        rms=rms_obs,
        p_sig=p_sig,
        p_amp=p_amp,
        p_floor=p_floor,
        exhaustive=exhaustive,
        n_splits=n_c,
        n_total_splits=total_splits,
        n_plus=na,
        n_minus=nt - na,
    )


def bias_adjusted_squared_rms(g1: np.ndarray, g2: np.ndarray) -> Tuple[np.ndarray, float, float, float]:
    """Chen-Qin (2010) variance-bias-adjusted squared RMS for g1 minus g2.

    Args:
        g1, g2: arrays of shape (..., n_samples, n_signatures).
    Returns:
        (effect_vector, raw_rms_sq, estimated_bias, adjusted_rms_sq)
    """
    eff = g1.mean(axis=-2) - g2.mean(axis=-2)
    raw = np.square(eff).mean(axis=-1)
    bias = (g1.var(axis=-2, ddof=1) / g1.shape[-2] + g2.var(axis=-2, ddof=1) / g2.shape[-2]).mean(axis=-1)
    return eff, raw, bias, raw - bias


def equal_amplitude_wild_bootstrap(
    arm_a_plus: np.ndarray,
    arm_a_minus: np.ndarray,
    arm_b_plus: np.ndarray,
    arm_b_minus: np.ndarray,
    max_exhaustive_mice: int = 16,
    n_mc: int = 50000,
    seed: int = 20261129,
) -> Dict[str, object]:
    """Test H0: ||Delta_A||_RMS == ||Delta_B||_RMS (allowing nonzero amplitudes)
    via leverage-adjusted Rademacher wild bootstrap on Chen-Qin adjusted squared RMS.
    """
    ea, raw_a, bias_a, adj_a = bias_adjusted_squared_rms(arm_a_plus, arm_a_minus)
    eb, raw_b, bias_b, adj_b = bias_adjusted_squared_rms(arm_b_plus, arm_b_minus)
    rms_a, rms_b = float(np.sqrt(raw_a)), float(np.sqrt(raw_b))
    obs_adj_diff = float(adj_a - adj_b)

    na1, na2 = len(arm_a_plus), len(arm_a_minus)
    nb1, nb2 = len(arm_b_plus), len(arm_b_minus)
    wa = na1 * na2 / (na1 + na2)
    wb = nb1 * nb2 / (nb1 + nb2)
    r_common = (wa * rms_a + wb * rms_b) / (wa + wb)

    n_mice = na1 + na2 + nb1 + nb2
    exhaustive = n_mice <= max_exhaustive_mice
    if exhaustive:
        bits = np.arange(2 ** n_mice, dtype=np.uint32)[:, None]
        shifts = np.arange(n_mice, dtype=np.uint32)
        signs = 2 * ((bits >> shifts) & 1).astype(np.int8) - 1
    else:
        rng = np.random.default_rng(seed)
        signs = rng.choice(np.array([-1, 1], dtype=np.int8), size=(n_mc, n_mice))

    def _wild(g1: np.ndarray, g2: np.ndarray, s: np.ndarray):
        s1, s2 = np.split(s, [len(g1)], axis=1)
        r1 = (g1 - g1.mean(0)) / np.sqrt(1.0 - 1.0 / len(g1))
        r2 = (g2 - g2.mean(0)) / np.sqrt(1.0 - 1.0 / len(g2))
        return bias_adjusted_squared_rms(s1[:, :, None] * r1, s2[:, :, None] * r2)

    sa, sb = np.split(signs, [na1 + na2], axis=1)
    na_eff, _, na_bias, _ = _wild(arm_a_plus, arm_a_minus, sa)
    nb_eff, _, nb_bias, _ = _wild(arm_b_plus, arm_b_minus, sb)

    unit_a = ea / rms_a if rms_a > 0 else np.zeros_like(ea)
    unit_b = eb / rms_b if rms_b > 0 else np.zeros_like(eb)

    results = {}
    for label, radius in (
        ("restricted_fit", r_common),
        ("lower_obs_rms", min(rms_a, rms_b)),
        ("upper_obs_rms", max(rms_a, rms_b)),
    ):
        adj_a_null = np.square(radius * unit_a + na_eff).mean(axis=1) - na_bias
        adj_b_null = np.square(radius * unit_b + nb_eff).mean(axis=1) - nb_bias
        ndiff = adj_a_null - adj_b_null
        n_ext = int((np.abs(ndiff) >= abs(obs_adj_diff) - ATOL).sum())
        p_val = n_ext / len(signs) if exhaustive else (1 + n_ext) / (len(signs) + 1)
        results[label] = dict(
            common_rms=float(radius),
            p_two_sided=float(p_val),
            null_q025=float(np.quantile(ndiff, 0.025)),
            null_q975=float(np.quantile(ndiff, 0.975)),
        )

    return dict(
        rms_a=rms_a,
        rms_b=rms_b,
        rms_diff=rms_a - rms_b,
        adj_sq_a=float(adj_a),
        adj_sq_b=float(adj_b),
        adj_sq_diff=obs_adj_diff,
        exhaustive=exhaustive,
        n_patterns=len(signs),
        scenarios=results,
    )
