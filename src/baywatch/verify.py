"""Forecast/detection verification scores (WMO-standard categorical and continuous)."""
import numpy as np


def contingency(predicted, observed, valid=None) -> dict:
    """2x2 contingency table scores for yes/no events.

    predicted, observed: boolean arrays of the same shape.
    valid: optional boolean array; only True positions are scored.
    """
    p = np.asarray(predicted, dtype=bool).ravel()
    o = np.asarray(observed, dtype=bool).ravel()
    if valid is not None:
        v = np.asarray(valid, dtype=bool).ravel()
        p, o = p[v], o[v]

    hits = int(np.sum(p & o))
    misses = int(np.sum(~p & o))
    false_alarms = int(np.sum(p & ~o))
    correct_neg = int(np.sum(~p & ~o))
    n = hits + misses + false_alarms + correct_neg

    def ratio(a, b):
        return float(a / b) if b else float("nan")

    expected = ((hits + misses) * (hits + false_alarms) + (correct_neg + misses) * (correct_neg + false_alarms)) / n if n else float("nan")
    pod = ratio(hits, hits + misses)
    pofd = ratio(false_alarms, false_alarms + correct_neg)
    return {
        "hits": hits, "misses": misses, "false_alarms": false_alarms, "correct_negatives": correct_neg, "n": n,
        "POD": pod,                                          # probability of detection (hit rate)
        "FAR": ratio(false_alarms, hits + false_alarms),     # false alarm ratio
        "CSI": ratio(hits, hits + misses + false_alarms),    # critical success index
        "BIAS": ratio(hits + false_alarms, hits + misses),   # frequency bias (1 = perfect)
        "HSS": ratio(hits + correct_neg - expected, n - expected),  # Heidke skill score
        "PSS": pod - pofd,                                   # Peirce skill score
    }


def continuous(predicted, observed) -> dict:
    """Mean bias, MAE, RMSE and Pearson r over positions where both are finite."""
    p = np.asarray(predicted, dtype=float).ravel()
    o = np.asarray(observed, dtype=float).ravel()
    ok = np.isfinite(p) & np.isfinite(o)
    p, o = p[ok], o[ok]
    err = p - o
    return {
        "n": int(ok.sum()),
        "mean_bias": float(err.mean()),
        "MAE": float(np.abs(err).mean()),
        "RMSE": float(np.sqrt((err ** 2).mean())),
        "pearson_r": float(np.corrcoef(p, o)[0, 1]),
    }


def brier_score(prob, observed) -> float:
    """For later, probabilistic forecasts: mean squared error of probabilities (0 = perfect)."""
    p = np.asarray(prob, dtype=float).ravel()
    o = np.asarray(observed, dtype=float).ravel()
    ok = np.isfinite(p) & np.isfinite(o)
    return float(np.mean((p[ok] - o[ok]) ** 2))


def area_weighted_binary(matrix, area_map0, area_map1) -> dict:
    """Area-weighted accuracy for a map checked with sampling stratified by the MAP classes.

    matrix: [[n00, n01], [n10, n11]] with rows = reference (0/1) and columns = map (0/1).
    area_map0/1: area mapped as class 0/1 inside the evaluation domain.
    Estimates follow Olofsson et al. (2014): p_ij = W_j * n_ij / n_.j with W_j the map-class area share.
    """
    (n00, n01), (n10, n11) = matrix
    total = area_map0 + area_map1
    w0, w1 = area_map0 / total, area_map1 / total
    c0, c1 = n00 + n10, n01 + n11
    p00, p10 = w0 * n00 / c0, w0 * n10 / c0
    p01, p11 = w1 * n01 / c1, w1 * n11 / c1

    def f1(p, r):
        return 2 * p * r / (p + r) if p + r else float("nan")

    precision, recall = p11 / (p01 + p11), p11 / (p10 + p11)
    s_prec, s_rec = n11 / c1, n11 / (n10 + n11)
    return {
        "accuracy": p00 + p11,
        "precision_flood": precision,
        "recall_flood": recall,
        "f1_flood": f1(precision, recall),
        "mapped_flood_area_in_domain": area_map1,
        "estimated_reference_flood_area_in_domain": (p10 + p11) * total,
        "domain_area": total,
        "matrix": [[n00, n01], [n10, n11]],
        "sample_accuracy": (n00 + n11) / (c0 + c1),
        "sample_precision": s_prec,
        "sample_recall": s_rec,
        "sample_f1": f1(s_prec, s_rec),
    }
