"""Sufficient certificate of *different* detected magnitude curves.
The two models are specified by common L,b,w,q,T,S and separate n,alpha.
Every input number is a rational string. All strict comparisons use Arb.
"""

from fractions import Fraction as Q
from pathlib import Path
from copy import deepcopy
import re
import sys
import json
from flint import arb as A, ctx

ctx.prec = 192


def num(s):
    if type(s) is not str or not re.fullmatch(r"[0-9]{1,10}(?:/[1-9][0-9]{0,9})?", s):
        raise ValueError("expected a nonnegative rational string")
    return Q(s)


def val(t):
    return A(t.numerator) / t.denominator


def fields(o, keys):
    if type(o) is not dict or set(o) != set(keys.split()):
        raise ValueError("wrong fields")
    return [num(o[k]) for k in keys.split()]


def unique(items):
    if len(dict(items)) != len(items):
        raise ValueError("repeated key")
    return dict(items)


def require(ok, why):
    if not ok:
        raise ValueError(why)


def bounds(obj):
    if type(obj) is not dict or set(obj) != {"settings", "low", "high"}:
        raise ValueError("bad case")
    rate, b, w, q0, T0, S0, y0 = fields(obj["settings"], "L b w q T S y")
    require(all(0 < z <= 10000 for z in (rate, T0, S0)), "scale out of range")
    require(0 < b <= 4 and Q(1, 4) <= w <= 10 and 0 < q0 < 1, "slope out of range")
    L, q, T, S, y = map(val, (rate, q0, T0, S0, y0))
    require(
        0 < y0 < 1 and y > (-A(10).log() * 13 / 2 / val(w)).exp(), "not an interior y"
    )

    def integral(t):
        if not t:
            return A(13) / 2
        u = val(t) * A(10).log()
        return (u * 13 / 2).expm1() / u

    def moment(t):
        return integral(t - b) / integral(-b)

    m = moment(1 / w)
    J = L * T
    out = []
    for key in ("low", "high"):
        n0, alpha = fields(obj[key], "n alpha")
        require(0 < n0 < 1 and 0 <= alpha <= b, "outside parameter domain")
        n = val(n0)
        # (1-n)m <= D <= m-n; bound the nonnegative resolvent by Young.
        tmin, tmax = T / (m - n), T / ((1 - n) * m)
        c1 = q * n * moment(alpha + 1 / w) / moment(alpha)
        c2 = m * n**2 * moment(2 * alpha) / moment(alpha) ** 2 * q**2 / (1 + 2 * q)
        dmin = (S - L * tmax * m) / (c1 + c2 / (1 - n) ** 2)
        dmax = (S - L * tmin * m) / (c1 + c2)
        require(
            dmin > 0 and dmax > 0 and tmin > 0 and tmax > 0,
            "cannot certify positive scales",
        )
        # Parent alone; at most all nonroots plus maximal cross-cluster contribution.
        g = 1 - (-q * (1 + dmin * y).log()).exp()
        lo = -(1 - n * g).log()
        hi = -(1 - n).log() + J * y * n / (1 - n)
        require(
            hi.is_finite() and lo > 0 and dmax.is_finite(), "numerical enclosure failed"
        )
        out.append((n0, tmin, tmax, dmin, dmax, lo, hi))
    require(out[0][0] != out[1][0], "same branching ratio")
    require(out[0][-1] < out[1][-2], "strict separation unproved")
    return out


def report(cases):
    require(type(cases) is list and len(cases) > 0, "empty or bad batch")
    for j, c in enumerate(cases):
        rows = bounds(c)
        print(
            "case",
            j + 1,
            "| both T =",
            c["settings"]["T"],
            "and S =",
            c["settings"]["S"],
        )
        for n, *v in rows:
            print(
                " n =",
                n,
                "| tau, d and F (endpoint enclosures):",
                *(x.str(9) for x in v),
            )


def controls(c):
    for key, field, value in [
        ("low", "alpha", "3"),
        ("low", "n", "0"),
        ("high", "n", "1"),
        ("settings", "q", "1"),
        ("settings", "T", "0"),
        ("settings", "S", "1/100000"),
        ("settings", "w", "0"),
        ("settings", "y", "1/1000000"),
        ("settings", "y", 0.5),
        ("settings", "y", "1/0"),
        ("low", "bad", "2"),
        ("low", "n", "1/2"),
        ("low", "n", c["high"]["n"]),
        ("settings", "y", "1/5000"),
    ]:
        z = deepcopy(c)
        z[key][field] = value
        try:
            bounds(z)
        except ValueError as e:
            print("rejected", key, field, value, ":", e)
        else:
            raise RuntimeError("negative control passed")
    z = deepcopy(c)
    z["high"], z["low"] = z["low"], z["high"]
    try:
        bounds(z)
    except ValueError as e:
        print("rejected reversed claim:", e)
    else:
        raise RuntimeError("reverse claim passed")


if __name__ == "__main__":
    if len(sys.argv) > 2:
        sys.exit("usage: python verify.py [cases.json]")
    p = (
        Path(sys.argv[1])
        if len(sys.argv) == 2
        else Path(__file__).with_name("cases.json")
    )
    cases = json.loads(p.read_text(), object_pairs_hook=unique)
    report(cases)
    if len(sys.argv) == 1:
        controls(cases[0])
