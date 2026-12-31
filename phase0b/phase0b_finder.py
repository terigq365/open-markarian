"""PRIVATE PROTOTYPE (Phase 0B). Post-result method: designed after the 25 Phase 0 grades were seen. Not used on real data.

Differences from the frozen v3 finder (src/phase0_groups.py):
 1. The background is measured OUTSIDE the candidate (v3 used all stars at that distance, the group included, so a group
    that dominates its distance shell, such as Orion, was compared with itself).
 2. The threshold comes from the field itself: star motions are shuffled among stars at similar distance, which destroys
    co-moving groups and keeps the field's sky positions, distances and speeds. No empty control box is needed.
 3. Every star is tried as a centre (v3 depended on HDBSCAN for starting points).
 4. A smooth velocity trend across the field is removed first.
Score = -log10 P(>= n_in | k, q): of the k co-moving stars in the distance shell, n_in fall in the candidate's region, which
holds a share q of the shell's stars (binomial; the conditional test of two Poisson rates).
"""
import sys
from pathlib import Path
import numpy as np
from scipy.special import betainc
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from phase0_groups import features  # noqa: E402

SP = (10., 20., 40.)     # sky-plane scales, pc; region radius = 2 x
SV = (1.5, 2.25, 3.0)          # velocity scales, km/s; window radius = 2 x
# Scales searched, as (SP index, SV index): (minimum stars, minimum local score). Version E, chosen on development skies by the
# rule in phase0b_validation_plan.md. (40 pc, 3 km/s) is not searched: streams gave false groups there.
RULE = {(i, j): (20, 4.0) for i in range(3) for j in (0, 2) if (i, j) != (2, 2)}
RULE[(2, 1)] = (25, 6.0)
N_SHUF = 99
SHELL = 0.2
BLOCK = 60               # stars per shuffling block, in order of distance


def detrend(l, b, d, v):
    """Huber-weighted fit of a trend linear in l, b and distance, plus l*d and b*d."""
    x, y, z = (l - np.median(l)) / 5, (b - np.median(b)) / 5, np.log(d / np.median(d))
    A = np.c_[np.ones_like(x), x, y, z, z * z, x * z, y * z]
    w = np.ones_like(v)
    for _ in range(15):
        c = np.linalg.lstsq(A * w[:, None], v * w, rcond=None)[0]
        r = v - A @ c
        s = 1.4826 * np.median(np.abs(r)) + 1e-9
        w = np.sqrt(1 / np.maximum(1, np.abs(r) / (1.345 * s)))
    return r


class Field:
    def __init__(self, l, b, plx, plx_e, mul, mub):
        l0 = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(l)))))
        l = (l - l0 + 180) % 360 - 180
        _, vl, vb, d = features((l + l0) % 360, b, plx, mul, mub)
        self.v = np.c_[detrend(l, b, d, vl), detrend(l, b, d, vb)].astype("f4")
        self.d, self.n = d, len(d)
        lr, br = np.radians(l), np.radians(b)
        dd = np.abs(d[:, None] - d[None])
        self.shell = dd <= SHELL * d[:, None]
        de = d * plx_e / plx
        sky = d[:, None] * np.hypot((lr[:, None] - lr[None]) * np.cos(br)[:, None], br[:, None] - br[None])
        self.sky, self.dwin = sky, []
        self.reg, self.q = [], []
        for sp in SP:
            win = 2 * np.sqrt(sp ** 2 + de[None] ** 2 + de[:, None] ** 2)
            self.dwin.append(win)
            R = (sky <= 2 * sp) & (dd <= win) & self.shell
            nin, nsh = R.sum(1), self.shell.sum(1)
            self.reg.append(R)
            # Star i sits at the centre of its own window in both position and velocity, so it is left out of all counts.
            self.q.append((nin - 1) / np.maximum(nsh - 1, 1))
        self.pi, self.pj = np.nonzero(self.shell)          # pairs in the same distance shell: the only ones that count
        self.pr = [R[self.pi, self.pj] for R in self.reg]

    def score(self, v):
        """Best score for each star as centre, and the (sp, sv) index that gave it."""
        best, arg = np.zeros(self.n), np.zeros((self.n, 2), int)
        r2 = (v[self.pi, 0] - v[self.pj, 0]) ** 2 + (v[self.pi, 1] - v[self.pj, 1]) ** 2
        for j, sv in enumerate(SV):
            near = np.flatnonzero(r2 <= (2 * sv) ** 2)
            pi = self.pi[near]
            k = np.bincount(pi, minlength=self.n) - 1
            for i in range(len(SP)):
                if (i, j) not in RULE:
                    continue
                n = np.bincount(pi[self.pr[i][near]], minlength=self.n) - 1
                ok = (n + 1 >= RULE[(i, j)][0]) & (self.q[i] < 0.9)
                p = np.ones(self.n)
                p[ok] = betainc(n[ok], k[ok] - n[ok] + 1, self.q[i][ok])
                s = -np.log10(np.maximum(p, 1e-300))
                m = s > best
                best[m], arg[m] = s[m], (i, j)
        return best, arg

    def shuffled_max(self, rng, n_shuf):
        order = np.argsort(self.d)
        out = []
        for _ in range(n_shuf):
            off = rng.integers(0, BLOCK)
            perm = np.arange(self.n)
            for a in range(-off, self.n, BLOCK):
                ix = order[max(a, 0):a + BLOCK]
                perm[ix] = rng.permutation(ix)
            out.append(self.score(self.v[perm])[0].max())
        return np.array(out)

    def find(self, thr):
        """Peaks above thr, best first; a peak sharing a member with, or lying inside the window of, a kept one is dropped."""
        s, arg = self.score(self.v)
        used, groups = np.zeros(self.n, bool), []
        for c in np.argsort(-s):
            if s[c] <= thr:
                break
            i, j = arg[c]
            mem = self.reg[i][c] & (((self.v - self.v[c]) ** 2).sum(1) <= (2 * SV[j]) ** 2)
            if used[c] or (mem & used).sum() > 0.2 * mem.sum():
                continue
            groups.append(dict(score=s[c], centre=int(c), members=mem, scale=(SP[i], SV[j]), d=float(np.median(self.d[mem]))))
            used |= mem
        return groups


def local_score(F, grp, factor):
    """Second check: does the group stand out from its immediate surroundings (sky radius and distance window x factor)?
    In a stream the neighbours move the same way, so the share of co-moving stars inside equals the share of all stars."""
    c, (sp, sv) = grp["centre"], grp["scale"]
    big = (F.sky[c] <= 2 * sp * factor) & (np.abs(F.d - F.d[c]) <= factor * F.dwin[SP.index(sp)][c])
    reg = F.reg[SP.index(sp)][c] & big
    near = ((F.v - F.v[c]) ** 2).sum(1) <= (2 * sv) ** 2
    n, k, q = (reg & near).sum() - 1, (big & near).sum() - 1, (reg.sum() - 1) / max(big.sum() - 1, 1)
    return float(-np.log10(max(betainc(n, k - n + 1, q), 1e-300))) if 0 < n and q < 1 else 0.0


def accepted(F, rng):
    """The whole test: groups above the field's own shuffled threshold that also stand out from their surroundings."""
    thr = F.shuffled_max(rng, N_SHUF).max()
    return [g for g in F.find(thr) if local_score(F, g, 3) >= RULE[(SP.index(g["scale"][0]), SV.index(g["scale"][1]))][1]]
