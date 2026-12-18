"""Arb enclosure of the nonlinear cluster response. Fixed benchmark, not a fit."""

from flint import arb as A, ctx

ctx.prec = 128
zero = A(0)
one = A(1)
m = A(4) / 3
q = A(3) / 4
n = A(2) / 5
L = A(1) / 5
b = A(3) / 2  # d*y with d=2, y=3/4, c=1
k = n / m  # productivity kV
k2 = k * k * A(8) / 3 * A(2).log()


def g(t):
    return q * (1 + t) ** (-1 - q)


def moments(t):
    # E[V^j 1_{bV<=t}], density (8/3) v^{-3}.
    if t <= b:
        return [zero] * 20
    v = t / b if t < 2 * b else A(2)
    return [
        A(8) / 3 * (v.log() if j == 2 else (v ** (j - 2) - 1) / (j - 2))
        for j in range(20)
    ]


def point(M, z):
    # alternating Taylor bounds, 17 and 18
    pw = one
    P = zero
    R = zero
    for j in range(19):
        if j == 18:
            pw = pw.union(zero)
        P += pw * M[j]
        R += k * pw * M[j + 1]
        pw *= (-k * z) / (j + 1)
    return 1 - P, R, n * z - M[0] + P


def tail_h(x):
    # Supremum of h on [x,infinity).
    return sum(n ** (j - 1) * j * g(x / j) for j in range(1, 41)) + q * n**40 / (1 - n)


def test(steps=2048, horizon=32):
    dt = A(horizon) / steps
    w = [(1 + j * dt) ** (-q) - (1 + (j + 1) * dt) ** (-q) for j in range(steps + 1)]
    p0, p1, a0, a1 = [], [], [], []
    W0 = W1 = B0 = B1 = zero
    for i in range(steps):
        left = i * dt
        right = (i + 1) * dt
        # Fixed source cells j<i. g(t-u) decreases with t.
        z0 = sum((w[i - j] * v for j, v in enumerate(p0)), zero).lower().max(zero)
        z1 = (
            (sum((w[i - 1 - j] * v for j, v in enumerate(p1)), zero) + w[0])
            .upper()
            .min(one)
        )
        r0 = g(right) + sum((w[i - j] * v for j, v in enumerate(a0)), zero)
        r1 = (
            g(left)
            + sum((w[i - 1 - j] * v for j, v in enumerate(a1)), zero)
            + w[0] * n * q / (1 - n)
        )
        pl, Rh, wl = point(moments(right), z0)
        ph, Rl, wh = point(moments(left), z1)
        pl, ph = pl.lower().max(zero), ph.upper().min(one)
        Rl, Rh = Rl.lower().max(zero), Rh.upper().min(n)
        p0.append(pl)
        p1.append(ph)
        a0.append((Rl * r0).lower())
        a1.append((Rh * r1).upper())
        W0 += wl.lower().max(zero)
        W1 += wh.upper()
        B0 += ((n - Rh) * r0).lower().max(zero)
        B1 += ((n - Rl) * r1).upper()
    assert A(horizon) > 2 * b
    zm = b * m * tail_h(A(horizon) - 2 * b)
    wt = k2 * zm * b * m / (2 * (1 - n))
    bt = k2 * zm / (1 - n)
    print("cells, horizon", steps, horizon, "tail W,B <=", wt.str(8), bt.str(8))
    U = (b * m - dt * W1 - wt).union(b * m - dt * W0)
    V = (1 - dt * B1 - bt).union(1 - dt * B0)
    J = L * U - V.log()
    for key, x in [
        ("normalized length", U),
        ("A", V),
        ("J", J),
        ("survival", (-J).exp()),
    ]:
        print(key, x.lower().str(10), x.upper().str(10))
    return U, V, J


if __name__ == "__main__":
    test()
