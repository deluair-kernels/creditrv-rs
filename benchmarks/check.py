"""Independent price, spline and kernel parity. Run from the repository root."""

import csv
import io
import json
import subprocess
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import BSpline
from scipy.optimize import brentq


def output(*args, data=None):
    return subprocess.check_output(args, text=True, input=data).strip()


def cli(*args, data=None):
    return np.loadtxt(
        io.StringIO(output("target/release/creditrv", *args, data=data)),
        delimiter=",",
        skiprows=1,
    )


def check_fit():
    edges = np.array([0.0, 0.4, 2.0, 4.0, 8.0])
    penalties = [0.003, 0.02, 0.3, 1.0]
    knots = np.pad(edges, 3, mode="edge")
    basis = BSpline(knots, np.eye(len(knots) - 4), 3)
    t = np.linspace(0.0, 8.0, 41)
    y = 0.01 * np.cos(t) + 0.002 * t
    w = 1 + t
    a = basis(t)
    gram = a.T @ (w[:, None] * a)
    for lo, hi, penalty in zip(edges, edges[1:], penalties):
        x = (lo + hi) / 2 + np.array([-1.0, 1.0]) * (hi - lo) / np.sqrt(12)
        d = basis(x, 2)
        gram += penalty * (hi - lo) / 2 * d.T @ d
    c = np.linalg.solve(gram, a.T @ (w * y))
    s = BSpline(knots, c, 3)
    quotes = io.StringIO()
    csv.writer(quotes).writerows(zip(t, y, w))
    for mode in ["zero", "forward"]:
        got = cli(
            "fit",
            mode,
            ",".join(map(str, edges)),
            ",".join(map(str, penalties)),
            data=quotes.getvalue(),
        )
        zero, forward = s(t), s(t)
        if mode == "forward":
            zero[1:] = s.antiderivative()(t[1:]) / t[1:]
        else:
            forward += t * s(t, 1)
        np.testing.assert_allclose(
            got,
            np.column_stack([t, zero, forward, np.exp(-t * zero)]),
            rtol=1e-10,
            atol=1e-12,
        )


def check_credit():
    t = np.arange(1, 21) / 4
    flows = np.full_like(t, 0.05 / 4)
    flows[-1] += 1
    discount = np.exp(-0.03 * t)
    price = 0.97

    def default(h):
        return quad(lambda u: h * np.exp(-(0.03 + h) * u), 0, 5)[0]

    def par(h):
        accrual = sum(
            quad(
                lambda u, end=end: (u - end + 0.25) * h * np.exp(-(0.03 + h) * u),
                end - 0.25,
                end,
            )[0]
            for end in t
        )
        return 0.6 * default(h) / (0.25 * sum(discount * np.exp(-h * t)) + accrual)

    h = brentq(
        lambda v: flows @ (discount * np.exp(-v * t)) + 0.4 * default(v) - price, 0, 1
    )
    z = brentq(lambda v: flows @ (discount * np.exp(-v * t)) - price, -1, 1)
    asw = (flows @ discount - price) / (0.25 * sum(discount))
    cds, pecs = par(0.02), par(h)
    got = cli("basis", "5", ".05", ".4", ".03", ".02", ".97")
    np.testing.assert_allclose(
        got,
        [cds, pecs, z, asw, h - 0.02, cds - pecs, cds - z, cds - asw],
        rtol=0,
        atol=2e-12,
    )


def check_diagnostics():
    # Deliberately unidentifiable. Check the minimum norm solution, including
    # weighted leverage and sandwich errors, against NumPy's SVD.
    t = np.array([0.0, 1.0, 1.0, 2.0, 2.0])
    w = np.arange(1.0, 6.0)
    y = np.array([0.03, 0.04, 0.05, 0.06, 0.03])
    rows = [{"time": a, "rate": b, "weight": c} for a, b, c in zip(t, y, w)]
    rows.append({"time": 3, "rate": None, "weight": 1})
    path = Path("target/quotes.json")
    path.write_text(json.dumps(rows))
    got = cli("diagnose", "zero", "0,2,5", "0,0", str(path))
    x = BSpline(np.pad([0.0, 2.0, 5.0], 3, mode="edge"), np.eye(5), 3)(t)
    h = x @ np.linalg.pinv(x * np.sqrt(w[:, None])) * np.sqrt(w)
    e = y - h @ y
    np.testing.assert_allclose(
        got[:, [1, 3, 4, 5]],
        np.column_stack([h @ y, e, h.diagonal(), np.linalg.norm(h * e, axis=1)]),
        rtol=0,
        atol=1e-12,
    )
    csv_rows = "time,rate,weight\n3,NaN,1\n3,,1\n" + "".join(
        f"{a},{b},{c}\n" for a, b, c in zip(t, y, w)
    )
    np.testing.assert_allclose(
        cli("diagnose", "zero", "0,2,5", "0,0", data=csv_rows), got, atol=1e-13, rtol=0
    )


def check_trades():
    """Independent integration across DC, default and premium boundaries."""
    a = -np.log(0.985) / 0.6
    b = -np.log(0.96 / 0.985) / 0.4

    def discount(t):
        return np.exp(0.01 * min(t, 0.3) - 0.035 * max(t - 0.3, 0))

    def dq(t, s):
        return discount(t) * np.exp(-a * min(t, 0.6) - b * max(t - 0.6, 0) - s * t)

    def mass(s, start=0.0, end=1.0, accrue=False):
        return quad(
            lambda t: (
                dq(t, s) * ((a if t < 0.6 else b) + s) * (t - start if accrue else 1.0)
            ),
            start,
            end,
            points=[0.3, 0.6],
        )[0]

    def par(s):
        annuity = sum(
            0.25 * dq(t, s) + mass(s, t - 0.25, t, True) for t in [0.25, 0.5, 0.75, 1.0]
        )
        return 0.6 * mass(s) / annuity

    shift = brentq(
        lambda s: 0.02 * dq(0.5, s) + 1.02 * dq(1, s) + 0.4 * mass(s) - 0.98, -a, 1.0
    )
    z = brentq(
        lambda z: (
            0.02 * discount(0.5) * np.exp(-0.5 * z)
            + 1.02 * discount(1) * np.exp(-z)
            - 0.98
        ),
        -1.0,
        1.0,
    )
    asw = (0.02 * discount(0.5) + 1.02 * discount(1) - 0.98) / (
        0.5 * (discount(0.5) + discount(1))
    )
    cds, pecs = par(0), par(shift)
    np.testing.assert_allclose(
        cli("trade", "examples/bond.json"),
        [cds, pecs, z, asw, shift, cds - pecs, cds - z, cds - asw],
        rtol=0,
        atol=1e-11,
    )

    def annuity(h, end):
        return -np.expm1(-h * end) / h

    old = 0.8 * annuity(0.02, 0.5)
    x, y = 0.5 * annuity(0.02, 1.0), 0.5 * annuity(0.05, 1.0)
    intrinsic = (0.012 * x + 0.04 * y) / (x + y)
    fair = 0.002 * x + 0.03 * y - 0.002 * old
    market = 0.015 * 0.98 - 0.005 * old
    np.testing.assert_allclose(
        cli("trade", "examples/roll.json"),
        [
            0.8,
            1,
            0.012,
            intrinsic,
            0.003,
            0.025 - intrinsic,
            fair,
            market,
            market - fair,
        ],
        rtol=0,
        atol=1e-11,
    )


if __name__ == "__main__":
    check_fit()
    check_credit()
    check_diagnostics()
    check_trades()
