"""
Agreement between operators that quantified the same images.

References
----------
Shrout PE, Fleiss JL (1979). Psychol Bull 86:420-428.
McGraw KO, Wong SP (1996). Psychol Methods 1:30-46.
Bland JM, Altman DG (1999). Stat Methods Med Res 8:135-160.

Author: Francisco Tassara
"""

import math
from typing import Dict, Sequence, Tuple

import numpy as np
from scipy import stats

NAN = float("nan")


def icc_2_1(ratings: np.ndarray, confidence: float = 0.95) -> Tuple[float, float, float]:
    """
    ICC(2,1): two-way random effects, absolute agreement, single measurement.

    A constant difference between operators lowers it, unlike a correlation.

    Parameters
    ----------
    ratings : np.ndarray
        One row per image and one column per operator, without missing values

    Returns
    -------
    Tuple[float, float, float]
        ICC and its confidence interval (F distribution; McGraw & Wong 1996).
        NaN if there are fewer than two images or operators, or no variation.
    """
    ratings = np.asarray(ratings, dtype=float)
    n, k = ratings.shape
    if n < 2 or k < 2:
        return NAN, NAN, NAN
    rows, columns, mean = ratings.mean(axis=1), ratings.mean(axis=0), ratings.mean()
    residuals = ratings - rows[:, None] - columns[None, :] + mean
    ms_rows = k * np.sum((rows - mean) ** 2) / (n - 1)
    ms_columns = n * np.sum((columns - mean) ** 2) / (k - 1)
    ms_error = np.sum(residuals ** 2) / ((n - 1) * (k - 1))

    denominator = ms_rows + (k - 1) * ms_error + k * (ms_columns - ms_error) / n
    if denominator <= 0:
        return NAN, NAN, NAN
    icc = (ms_rows - ms_error) / denominator
    if icc > 1 - 1e-12:
        return 1.0, 1.0, 1.0

    a = k * icc / (n * (1 - icc))
    b = 1 + k * icc * (n - 1) / (n * (1 - icc))
    freedom = (a * ms_columns + b * ms_error) ** 2 / (
        (a * ms_columns) ** 2 / (k - 1) + (b * ms_error) ** 2 / ((n - 1) * (k - 1)))
    quantile = 1 - (1 - confidence) / 2
    f_low = stats.f.ppf(quantile, n - 1, freedom)
    f_high = stats.f.ppf(quantile, freedom, n - 1)
    others = k * ms_columns + (k * n - k - n) * ms_error
    low = n * (ms_rows - f_low * ms_error) / (f_low * others + n * ms_rows)
    high = n * (f_high * ms_rows - ms_error) / (others + n * f_high * ms_rows)
    return float(icc), float(low), float(high)


def bootstrap_icc(
    ratings: np.ndarray,
    brains: Sequence[str],
    conditions: Sequence[str],
    repetitions: int = 2000,
    confidence: float = 0.95,
) -> Tuple[float, float]:
    """
    Confidence interval of the ICC when some images come from the same brain.

    The interval of icc_2_1 assumes independent images. This one resamples whole
    brains, within each condition, and takes percentiles. The random numbers are
    always the same, so the result can be repeated.
    """
    ratings = np.asarray(ratings, dtype=float)
    groups: Dict[str, Dict[str, list]] = {}
    for i, (brain, condition) in enumerate(zip(brains, conditions)):
        groups.setdefault(condition, {}).setdefault(brain, []).append(i)
    generator = np.random.default_rng(0)
    values = []
    for _ in range(repetitions):
        chosen = []
        for group in groups.values():
            members = list(group.values())
            for j in generator.integers(len(members), size=len(members)):
                chosen += members[j]
        values.append(_icc_only(ratings[chosen]))
    values = np.array(values)
    values = values[np.isfinite(values)]
    if len(values) < repetitions / 2:
        return NAN, NAN
    tail = 100 * (1 - confidence) / 2
    low, high = np.percentile(values, [tail, 100 - tail])
    return float(low), float(high)


def _icc_only(ratings: np.ndarray) -> float:
    """ICC(2,1) without its interval, from the sums of squares (faster)."""
    n, k = ratings.shape
    if n < 2:
        return NAN
    centered = ratings - ratings.mean()
    rows = k * np.sum(centered.mean(axis=1) ** 2)
    columns = n * np.sum(centered.mean(axis=0) ** 2)
    error = max(np.sum(centered ** 2) - rows - columns, 0) / ((n - 1) * (k - 1))
    rows, columns = rows / (n - 1), columns / (k - 1)
    denominator = rows + (k - 1) * error + k * (columns - error) / n
    return (rows - error) / denominator if denominator > 0 else NAN


def bland_altman(first: np.ndarray, second: np.ndarray, confidence: float = 0.95) -> Dict[str, float]:
    """
    Bias (first - second) and 95% limits of agreement, with confidence intervals.

    The limits, bias +- 1.96 SD, contain about 95% of the differences between
    two operators that measure the same image.
    """
    differences = np.asarray(first, dtype=float) - np.asarray(second, dtype=float)
    n = len(differences)
    bias = float(np.mean(differences))
    sd = float(np.std(differences, ddof=1)) if n > 1 else NAN
    t = stats.t.ppf(1 - (1 - confidence) / 2, n - 1) if n > 1 else NAN
    bias_margin = t * sd / math.sqrt(n)
    limit_margin = t * sd * math.sqrt(1 / n + 1.96 ** 2 / (2 * (n - 1))) if n > 1 else NAN
    lower, upper = bias - 1.96 * sd, bias + 1.96 * sd
    return {
        "bias": bias, "bias_ci_low": bias - bias_margin, "bias_ci_high": bias + bias_margin,
        "sd": sd,
        "lower_limit": lower, "lower_limit_ci_low": lower - limit_margin, "lower_limit_ci_high": lower + limit_margin,
        "upper_limit": upper, "upper_limit_ci_low": upper - limit_margin, "upper_limit_ci_high": upper + limit_margin,
    }


def welch(first: np.ndarray, second: np.ndarray, confidence: float = 0.95) -> Dict[str, float]:
    """
    Difference of means (first - second) between independent groups that may
    have different variances, with its confidence interval, p-value and Hedges' g.
    """
    first, second = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
    result = dict.fromkeys(("difference", "ci_low", "ci_high", "p_value", "hedges_g"), NAN)
    n1, n2 = len(first), len(second)
    if min(n1, n2) == 0:
        return result
    result["difference"] = difference = float(first.mean() - second.mean())
    if min(n1, n2) < 2:
        return result
    v1, v2 = first.var(ddof=1), second.var(ddof=1)
    error = math.sqrt(v1 / n1 + v2 / n2)
    if error == 0:
        return result
    freedom = error ** 4 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1))
    margin = stats.t.ppf(1 - (1 - confidence) / 2, freedom) * error
    pooled = math.sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2))
    result.update(
        ci_low=difference - margin, ci_high=difference + margin,
        p_value=float(2 * stats.t.sf(abs(difference) / error, freedom)),
        hedges_g=difference / pooled * (1 - 3 / (4 * (n1 + n2) - 9)))
    return result
