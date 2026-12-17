"""Helpers that reproduce R's behaviour where Python's defaults differ.

Used by hotspot_significance.py so its permutation test gives the same numbers
as Dr. Piccolo's R scripts (Cluster_Mutations.R / Aggregate_Results.R):

* ``RRandom``         - R's default RNG (Mersenne-Twister seeded by ``set.seed``)
                        and ``sample()``, so the shuffles are the ones R draws.
* ``p_adjust_bh``     - ``p.adjust(p, method = "BH")``, including NA handling.
* ``p_hmp``           - ``harmonicmeanp::p.hmp`` (asymptotically exact harmonic
                        mean p-value, Landau-distribution tail).
* ``r_mean``/``r_sd`` - R's two-pass ``mean()`` and ``sd()``.
* ``r_dist_sq_fma``   - R's ``dist()`` arithmetic for one pair of points.

A note on arithmetic: the R that produced the reference output (an Apple
Silicon Mac) evaluates ``sum += a * b`` in its C code as a fused multiply-add
(one rounding instead of two). ``fma`` reproduces that; it is what makes sd()
match R bit-for-bit.
"""
from __future__ import annotations

import math
from fractions import Fraction

import numpy as np


def fma(a: float, b: float, c: float) -> float:
    """a * b + c with a single rounding (C's fma())."""
    if hasattr(math, "fma"):  # Python 3.13+
        return math.fma(a, b, c)
    if not (math.isfinite(a) and math.isfinite(b) and math.isfinite(c)):
        return a * b + c
    return float(Fraction(a) * Fraction(b) + Fraction(c))


def r_dist_sq_fma(p, q) -> float:
    """Squared Euclidean distance accumulated as R's C_Cdist does it:
    dist = 0; for each coordinate: dist += dev * dev (fused)."""
    d = 0.0
    for a, b in zip(p, q):
        dev = float(a) - float(b)
        d = fma(dev, dev, d)
    return d


# ── R's random number generator ──────────────────────────────────────────────


class RRandom:
    """R's default RNG: Mersenne-Twister + "Rejection" sampling (R >= 3.6).

    ``RRandom(1)`` is ``set.seed(1)``. Raw 32-bit Mersenne-Twister output comes
    from numpy's MT19937 (the same algorithm), loaded with the state R builds
    from the seed. The R-specific parts (seed scrambling, ``R_unif_index`` and
    ``sample``'s draw-and-swap loop) are reimplemented here.
    Verified: ``RRandom(1).sample_int(10) + 1`` is R's ``set.seed(1); sample(10)``.
    """

    _BLOCK = 1 << 20

    def __init__(self, seed: int):
        # RNG_Init(): 50 rounds of initial scrambling, then 625 LCG values fill
        # .Random.seed; the first is overwritten with mti = 624 by FixupSeeds().
        s = seed & 0xFFFFFFFF
        for _ in range(50):
            s = (69069 * s + 1) & 0xFFFFFFFF
        key = np.empty(624, dtype=np.uint32)
        s = (69069 * s + 1) & 0xFFFFFFFF  # i_seed[0] (mti slot)
        for j in range(624):
            s = (69069 * s + 1) & 0xFFFFFFFF
            key[j] = s
        self._bitgen = np.random.MT19937()
        self._bitgen.state = {"bit_generator": "MT19937", "state": {"key": key, "pos": 624}}
        self._buf: list[int] = []
        self._pos = 0

    def _raw(self, n: int) -> np.ndarray:
        return self._bitgen.random_raw(n).astype(np.uint32)

    def sample_int(self, n: int) -> np.ndarray:
        """``sample.int(n)`` - a random permutation of 0..n-1 (0-based).

        Mirrors do_sample() without replacement: draw j = R_unif_index(n_left),
        take x[j], then move the last remaining element into slot j.
        """
        x = list(range(n))
        y = [0] * n
        buf, pos, block = self._buf, self._pos, self._BLOCK
        raw = self._raw
        left = n
        for i in range(n):
            # R_unif_index(left): rejection sampling on ceil(log2(left)) bits.
            bits = (left - 1).bit_length() if left > 1 else 0
            mask = (1 << bits) - 1
            while True:
                v = 0
                for _ in range(bits // 16 + 1):  # rbits(): one draw (top 16 bits) per 16 bits
                    if pos >= len(buf):
                        buf = (raw(block) >> 16).tolist()
                        pos = 0
                    v = 65536 * v + buf[pos]
                    pos += 1
                v &= mask
                if v < left:
                    break
            y[i] = x[v]
            left -= 1
            x[v] = x[left]
        self._buf, self._pos = buf, pos
        return np.asarray(y, dtype=np.int64)


# ── Statistics ───────────────────────────────────────────────────────────────


def p_adjust_bh(p) -> np.ndarray:
    """``p.adjust(p, method = "BH")``: NAs are kept and excluded from n; with
    one (or no) non-NA value the p-values are returned unchanged."""
    p = np.asarray(p, dtype=np.float64)
    out = p.copy()
    nna = ~np.isnan(p)
    q = p[nna]
    n = len(q)
    if n <= 1:
        return out
    i = np.arange(n, 0, -1)
    o = np.argsort(-q, kind="stable")  # order(p, decreasing = TRUE)
    ro = np.argsort(o, kind="stable")
    out[nna] = np.minimum(1.0, np.minimum.accumulate((n / i) * q[o]))[ro]
    return out


def _r_sum(values) -> float:
    """R's sum() of doubles, accumulated left to right."""
    s = 0.0
    for v in values:
        s += v
    return s


def r_mean(x) -> float:
    """R's mean(): sum/n plus a second-pass correction."""
    x = [float(v) for v in x]
    n = len(x)
    if n == 0:
        return float("nan")
    s = _r_sum(x) / n
    if math.isfinite(s):
        s = s + _r_sum(v - s for v in x) / n
    return s


def r_sd(x) -> float:
    """R's sd(): sqrt of the n-1 variance; NA for fewer than two values."""
    x = [float(v) for v in x]
    n = len(x)
    if n < 2 or any(math.isnan(v) for v in x):
        return float("nan")
    m = r_mean(x)
    ss = 0.0
    for v in x:  # C_cov: sum += (x - xm) * (x - xm), fused
        d = v - m
        ss = fma(d, d, ss)
    return math.sqrt(ss / (n - 1))


_EULER_O874 = 1.0 + (-0.57721566490153286060651209) - math.log(2.0 / math.pi)  # 1 + digamma(1) - log(2/pi)


def _landau_sf_std(z: float) -> float:
    """Upper tail P(Z > z) of the standard maximally-skewed stable law
    (alpha = 1, beta = 1, scale 1, location 0) in Nolan's S0 parameterization,
    which is what FMStable's ``pEstable(..., pm = 0)`` uses.

    Uses Nolan's (1997) integral representation, written in s = pi/2 - theta
    so it stays accurate deep in the upper tail (scipy's levy_stable returns 0
    there).
    """
    from scipy.integrate import quad
    from scipy.optimize import brentq

    a = math.pi * z / 2.0
    log2pi = math.log(2.0 / math.pi)

    def log_v(s: float) -> float:
        # V(theta) = (2/pi) * (pi/2 + theta)/cos(theta) * exp((pi/2 + theta) tan(theta))
        return log2pi + math.log(math.pi - s) - math.log(math.sin(s)) + (math.pi - s) / math.tan(s)

    def integrand(s: float) -> float:
        if s <= 0.0:
            return 1.0
        if s >= math.pi:
            return 0.0
        e = log_v(s) - a
        if e > 700:
            return 1.0
        return -math.expm1(-math.exp(e))

    # log V decreases monotonically in s; find where the integrand switches from ~1 to ~0.
    lo, hi = 1e-300, math.pi - 1e-15
    if log_v(lo) <= a:
        s_star = lo
    elif log_v(hi) >= a:
        s_star = hi
    else:
        s_star = brentq(lambda s: log_v(s) - a, lo, hi, xtol=1e-300, rtol=4 * np.finfo(float).eps, maxiter=500)

    # The switch happens over a width of about 1/|d log V / ds| around s_star,
    # which is tiny deep in the tail. Break the range up around it so the
    # quadrature never has to discover that feature on its own.
    h = s_star * 1e-6
    lo_s, hi_s = max(s_star - h, 1e-300), min(s_star + h, math.pi - 1e-15)
    slope = abs((log_v(hi_s) - log_v(lo_s)) / (hi_s - lo_s)) if hi_s > lo_s else 1.0
    width = 1.0 / slope if slope > 0 else s_star
    points = {0.0, math.pi, s_star}
    for k in (1, 3, 10, 30, 100, 300):
        points.add(s_star - k * width)
        points.add(s_star + k * width)
    f = 2.0
    while s_star * f < math.pi:
        points.add(s_star * f)
        points.add(s_star / f)
        f *= 2.0
    pts = sorted(p for p in points if 0.0 <= p <= math.pi)

    pieces = [
        quad(integrand, a0, b0, limit=200, epsabs=0.0, epsrel=1e-13)[0]
        for a0, b0 in zip(pts[:-1], pts[1:]) if b0 > a0
    ]
    return math.fsum(pieces) / math.pi


def p_hmp(p, L: int) -> float:
    """``harmonicmeanp::p.hmp(p, L = L)`` with default weights and multilevel = TRUE:

    w     = rep(1/L, length(p))
    HMP   = sum(w) / sum(w / p)
    p.hmp = sum(w) * pEstable(sum(w) / HMP, alpha = 1, location = log(L) + O.874,
                              scale = pi/2, lower.tail = FALSE)

    Agrees with R to about 1e-13 relative error. NaN if any p is NaN.
    """
    p = [float(v) for v in p]
    if len(p) == 0:
        return float("nan")
    if len(p) > L:
        raise ValueError("The number of p-values cannot exceed L")
    if any(math.isnan(v) for v in p):
        return float("nan")
    w = 1.0 / L
    w_sum = _r_sum([w] * len(p))
    hmp = w_sum / _r_sum(w / v for v in p)
    x = w_sum / hmp
    if math.isinf(x):
        return 0.0
    location = math.log(L) + _EULER_O874
    scale = math.pi / 2.0
    return w_sum * _landau_sf_std((x - location) / scale)
