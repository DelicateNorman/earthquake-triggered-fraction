"""Independent one-edge quadrature and series checks. Floating point only."""

import numpy as np
from numpy.polynomial.legendre import leggauss


def rule(n):
    nodes, weights = leggauss(n)
    return (1 + nodes) / 2, weights / 2


def check(eta, q, z, d):
    # beta/gamma=2, R=2. Parents under the tilt, children untilted.
    x, w = rule(64)
    u = 1 + x[:, None]
    Z = np.log(2) if eta == 0 else (1 - 2 ** (-eta)) / eta
    Wu = w[:, None] * u ** (-1 - eta) / Z
    t, wt = rule(96)

    def prod(v, wv):
        return Wu * (8 / 3) * wv / v**3

    def K(y):
        answer = np.sum(Wu * (1 - (1 + d * y * u) ** (-q)))
        for v, wv in [(1 + (u - 1) * x, (u - 1) * w), (u + (2 - u) * x, (2 - u) * w)]:
            # Integrate the union excess directly in the unit uniform
            # delay quantile; split where the two intervals change order.
            gap = np.maximum(0, u - v)
            left = 1 - (1 + d * y * gap) ** (-q)
            right = 1 - (1 + d * y * u) ** (-q)
            t0 = left[:, :, None] + (right - left)[:, :, None] * t
            delay = ((1 - t0) ** (-1 / q) - 1) / (d * y)
            long = np.maximum(u, v)[:, :, None]
            small = np.minimum(u, v)
            excess = np.maximum(u[:, :, None], delay + v[:, :, None]) - long
            area = (right - left) * np.sum(excess * wt, axis=-1) + (1 - right) * small
            answer += z * y * np.sum(prod(v, wv) * area)
        return answer

    co = []
    bk = 1
    for j in range(1, 55):
        bk *= (j - 1 + q) / j
        mom = np.log(2) / Z if j == eta else (2 ** (j - eta) - 1) / ((j - eta) * Z)
        v = 1 + (u - 1) * x
        correction = np.sum(prod(v, (u - 1) * w) * (u - v) ** j)
        co.append(
            (-1) ** (j - 1)
            * bk
            * d**j
            * (mom + z / d * (mom - correction) / (j + q - 1))
        )
    gaps = []
    for scale in (0.05, 0.2, 0.41):
        y = scale / (2 * d)
        gaps.append(abs(np.polynomial.polynomial.polyval(y, [0] + co) - K(y)))
    print("eta,q,L*tau0,d", eta, q, z, d, "max difference", format(max(gaps), ".4g"))
    if not max(gaps) < 1e-11:
        raise ArithmeticError("series and direct quantile check disagree")


if __name__ == "__main__":
    for eta in (0, 0.24, 1, 2):
        for q, z, d in ((0.2, 0.17, 1.9), (0.8, 1, 0.62), (0.45, 0.51, 0.4)):
            check(eta, q, z, d)
