"""Stricter identity rule: a group is credited only to the ONE listed cluster that fits it best, and a cluster only to its best group."""
import numpy as np
K = 4.74047
def misfit(v, c, dfrac=.10, dmin=30., vmax=3.):
    """Three offsets, each divided by its limit. Returns the combined misfit, infinite where any single limit is broken."""
    d = c.dist50.values; dl = (c.l.values - v["l"] + 180) % 360 - 180
    a = d * np.radians(np.hypot(dl * np.cos(np.radians(v["b"])), c.b.values - v["b"])) / v["radius"]
    b = np.abs(d - v["d"]) / np.maximum(dmin, dfrac * d)
    e = K * d / 1000 * np.hypot(c["mul"].values - v["mul"], c["mub"].values - v["mub"]) / vmax
    return np.where((a <= 1) & (b <= 1) & (e <= 1), np.sqrt(a * a + b * b + e * e), np.inf)
def credit(gs, c, **kw):
    """{cluster row: group number}: pairs that are each other's best fit, among ALL listed clusters."""
    if not gs or not len(c): return {}
    M = np.array([misfit(v, c, **kw) for v in gs]); out = {}
    for g in range(len(gs)):
        j = int(M[g].argmin())
        if np.isfinite(M[g, j]) and int(M[:, j].argmin()) == g: out[j] = g
    return out
