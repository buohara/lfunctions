"""The return sum along M between the special values: the number of states per unit of energy of eight nets.

    python3 states_per_energy.py          the checks, the features, the whole-number values and the curves
                                          (about 8 minutes; the first run reads curves from the LMFDB mirror)

The quantity. A net with equal steps has the energy E = action of its cell. The number of states per unit of
energy at E, written rho(E), is the share of the waves of the net whose energy lies in a unit interval at E. It is
measured in a laboratory, by photoemission and by tunnelling. The return sum at M is G(M) = y0(1/M)/M, the average
of 1/(M - action). On the path of `return_sum_scan.py`, above the real axis of z = 1/M,

    rho(M) = Im G(M) / pi.

The nets, each with its cell:

    square         K^2     rho(E) = rho_cell(E)            triangular   F3     rho(E) = rho_cell(E)
    honeycomb      F3      rho(E) = |E| rho_cell(E^2 - 3)   simple cubic K^3    rho(E) = rho_cell(E)
    body-centred   F4      rho(E) = rho_cell(E)            face-centred R4     rho(E) = rho_cell(E + 4)
    diamond        R4      rho(E) = |E| rho_cell(E^2)       stacked triangular  K F3

The honeycomb and diamond nets have two vertices in the cell and energy^2 = 3 + F3 and energy^2 = R4.

Where each equation comes from, with its check:
    rho = Im G / pi       the average of 1/(M - action - i0) has imaginary part pi times the density of the action;
                          checked against the square net, rho(E) = K(sqrt(1 - E^2/16)) / (2 pi^2), and against a
                          direct count of the action over random waves, for every cell
    the features          the expansions of `low_dimension_scan.py` at the special values; each closed form is
                          checked against the curve at a distance of 10^-6 from the special energy (at a corner
                          of three dimensions, where rho has a term in sqrt(d), from the distances d and d/4)
    the whole-number M    at a regular whole number M the level set is smooth and has its own card; the return sum
                          is tested as a period of that card
"""
import json
import os
import sys
import time
from math import comb

import mpmath as mp
import numpy as np

import low_dimension_scan as ld
import return_sum_scan as rs

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CELLS = {c["cell"]: c for c in json.load(open(os.path.join(HERE, "cell_generator.json")))["cells"]}
_SERIES = {}


def precision(dps):
    rs.DPS = ld.DPS = dps
    mp.mp.dps = dps


def value(cell, M):
    """y0 of the cell at the regular real point z = 1/(scale M), reached above the real axis of z"""
    key = (cell, mp.mp.dps)
    if key not in _SERIES:
        rec, c, sing = ld.cell_series(CELLS[cell], terms=120 if mp.mp.dps <= 25 else 260)
        _SERIES[key] = (rec, c, sing, rs.operator(rec))
    rec, c, sing, q = _SERIES[key]
    scale = 4 if "Q" in CELLS[cell]["blocks"] else 1
    target = mp.mpf(1) / (scale * M)
    radius = min(abs(s) for s in sing if abs(s) > mp.mpf(10) ** -12)
    terms = int((rs.DPS + 8) * 3.33)
    z = mp.mpf("0.4") * radius * mp.expj(mp.pi / 6 if target > 0 else 5 * mp.pi / 6)
    jet = [sum(comb(n, m) * c[n] * z ** (n - m) for n in range(m, len(c))) for m in range(4)]
    d = min(abs(target - s) for s in sing)
    z, jet = ld.walk(q, z, jet, mp.mpc(target, min(d, abs(target)) / 2), sing, terms)
    z, jet = ld.walk(q, z, jet, mp.mpc(target, 0), sing, terms)
    return jet[0]


def rho_cell(cell, M):
    M = mp.mpf(M)
    return abs(value(cell, M).imag / (mp.pi * M))


NETS = {                                                    # net: (cell, the band, rho of the net from rho of the cell)
    "square": ("K^2", (-4, 4), lambda E: rho_cell("K^2", E)),
    "triangular": ("F3", (-3, 6), lambda E: rho_cell("F3", E)),
    "honeycomb": ("F3", (-3, 3), lambda E: abs(E) * rho_cell("F3", E * E - 3)),
    "simple cubic": ("K^3", (-6, 6), lambda E: rho_cell("K^3", E)),
    "body-centred cubic": ("F4", (-8, 8), lambda E: rho_cell("F4", E)),
    "face-centred cubic": ("R4", (-4, 12), lambda E: rho_cell("R4", E + 4)),
    "diamond": ("R4", (-4, 4), lambda E: abs(E) * rho_cell("R4", E * E)),
    "stacked triangular": ("K F3", (-5, 8), lambda E: rho_cell("K F3", E)),
}


def action(cell, rng, n):
    """the action of the cell on n random waves"""
    a, b, c = (rng.uniform(0, 2 * np.pi, n) for _ in range(3))
    if cell == "K^2":
        return 2 * np.cos(a) + 2 * np.cos(b)
    if cell == "F3":
        return 2 * np.cos(a) + 2 * np.cos(b) + 2 * np.cos(a - b)
    if cell == "K^3":
        return 2 * np.cos(a) + 2 * np.cos(b) + 2 * np.cos(c)
    if cell == "F4":
        return 8 * np.cos(a) * np.cos(b) * np.cos(c)
    if cell == "R4":
        return np.abs(1 + np.exp(1j * a) + np.exp(1j * b) + np.exp(1j * c)) ** 2
    if cell == "K F3":
        return 2 * np.cos(c) + 2 * np.cos(a) + 2 * np.cos(b) + 2 * np.cos(a - b)


# ---------------------------------------------------------------- the features at the special energies

def features():
    """(net, energy, kind, the closed form in words, a function of the distance d that the curve must follow)"""
    pi, log, sqrt = mp.pi, mp.log, mp.sqrt
    values = ld.form_values(["8.3.d.a", "12.3.c.a", "15.3.d.b"])
    L8, L12, L15 = (mp.mpf(values[k]["L1"]) for k in ("8.3.d.a", "12.3.c.a", "15.3.d.b"))
    flat = lambda v: (lambda d: v)
    return [
        ("square", 4, "step", "1/(4π)", flat(1 / (4 * pi)), -1),
        ("square", 0, "logarithmic peak", "log(16/d)/(2π²)", lambda d: log(16 / d) / (2 * pi ** 2), 1),
        ("triangular", -3, "step", "1/(√3 π)", flat(1 / (sqrt(3) * pi)), 1),
        ("triangular", -2, "logarithmic peak", "3 log(8/d)/(4π²)", lambda d: 3 * log(8 / d) / (4 * pi ** 2), 1),
        ("triangular", 6, "step", "1/(4√3 π)", flat(1 / (4 * sqrt(3) * pi)), -1),
        ("honeycomb", 0, "zero with a corner", "d/(√3 π)", lambda d: d / (sqrt(3) * pi), 1),
        ("honeycomb", 1, "logarithmic peak", "3 log(4/d)/(4π²)", lambda d: 3 * log(4 / d) / (4 * pi ** 2), 1),
        ("honeycomb", 3, "step", "√3/(4π)", flat(sqrt(3) / (4 * pi)), -1),
        ("simple cubic", 2, "corner", "6 L(8.3.d.a, 1)/π²", flat(6 * L8 / pi ** 2), 1),
        ("body-centred cubic", 0, "squared-logarithm peak", "(log²(64/d) − π²/4)/(4π³)",
         lambda d: (log(64 / d) ** 2 - pi ** 2 / 4) / (4 * pi ** 3), 1),
        ("face-centred cubic", -4, "logarithmic peak", "3 log(64/d)/(8π²)", lambda d: 3 * log(64 / d) / (8 * pi ** 2), 1),
        ("face-centred cubic", 0, "corner", "3 L(12.3.c.a, 1)/π²", flat(3 * L12 / pi ** 2), 1),
        ("diamond", 0, "zero", "3 d log(64/d²)/(8π²)", lambda d: 3 * d * log(64 / d ** 2) / (8 * pi ** 2), 1),
        ("diamond", 2, "corner", "6 L(12.3.c.a, 1)/π²", flat(6 * L12 / pi ** 2), 1),
        ("stacked triangular", -1, "corner", "3 L(15.3.d.b, 1)/π²", flat(3 * L15 / pi ** 2), 1),
    ]


# ---------------------------------------------------------------- the whole-number values

def curve_periods(labels):
    """the two periods of one curve in the class of each form N.2.a.x, read once from the LMFDB mirror"""
    path = os.path.join(ROOT, "data", "lmfdb", "curve_periods.json")
    store = json.load(open(path)) if os.path.exists(path) else {}
    need = [lab for lab in labels if lab not in store]
    if need:
        import cypari
        import psycopg2
        sys.path.insert(0, ROOT)
        from route.identify import MIRROR
        pari = cypari.pari
        pari("default(realprecision, 70)")
        iso = {f"{lab.split('.')[0]}.{lab.split('.')[3]}": lab for lab in need}
        cur = psycopg2.connect(**MIRROR).cursor()
        cur.execute("select lmfdb_iso, ainvs from ec_curvedata where lmfdb_iso = any(%s) and lmfdb_number = 1",
                    (list(iso),))
        for name, ainvs in cur.fetchall():
            ainvs = [int(v) for v in ainvs]
            store[iso[name]] = dict(ainvs=ainvs, w1=str(pari(f"real(ellinit({ainvs}).omega[1])")),
                                    w2=str(pari(f"abs(imag(ellinit({ainvs}).omega[2]))")))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        json.dump(store, open(path, "w"), indent=1)
    return {lab: store[lab] for lab in labels if lab in store}


def whole_numbers(window=12, top_level=200):
    """the return sum at the regular whole numbers M with a card, each part tested as a value of that card"""
    precision(50)
    rows = []
    cells = [c for c in CELLS.values() if c["weight"] in (2, 3)]
    todo = [(c, int(M), v) for c in cells for M, v in c["found"].items()
            if M not in c["special"] and abs(int(M)) <= window and int(M) != 0]
    curves = curve_periods(sorted({v["label"] for c, M, v in todo if c["weight"] == 2 or v["kind"] == "square"}))
    forms = sorted({v["label"] for c, M, v in todo if c["weight"] == 3 and v["kind"] == "form"
                    and v["level"] <= top_level})
    values = ld.form_values(forms)
    for cell, M, v in sorted(todo, key=lambda t: (t[0]["weight"], t[0]["cell"], t[1])):
        y = value(cell["cell"], mp.mpf(M))
        lab = v["label"]
        if cell["weight"] == 2 and lab in curves:
            w1, w2 = mp.mpf(curves[lab]["w1"]), mp.mpf(curves[lab]["w2"])
            card, words = dict(L1=mp.nstr(w1, 45), L2=mp.nstr(w2, 45), R="0", I="0"), ("w1", "w2")
        elif cell["weight"] == 3 and v["kind"] == "square" and lab in curves:
            w1, w2 = mp.mpf(curves[lab]["w1"]), mp.mpf(curves[lab]["w2"])
            card = dict(L1=mp.nstr(w1 * w1, 45), L2=mp.nstr(w1 * w2, 45), R=mp.nstr(w2 * w2, 45), I="0")
            words = ("w1²", "w1 w2", "w2²")
        elif lab in values:
            card, words = values[lab], ("L(1)", "L(2)")
        else:
            rows.append(dict(cell=cell["cell"], weight=cell["weight"], M=M, card=lab, kind=v["kind"], tested=False))
            continue
        names = {}
        for k, x in (("re", y.real), ("im", y.imag)):
            if abs(x) > mp.mpf(10) ** -30:
                nm = rs.name(x, card, 36)
                if nm:
                    for a, b in zip(("L(1)", "L(2)", "R"), words):
                        nm = nm.replace(a, b)
                names[k] = nm
        rows.append(dict(cell=cell["cell"], weight=cell["weight"], M=M, card=lab, kind=v["kind"], tested=True,
                         re=mp.nstr(y.real, 30), im=mp.nstr(y.imag, 30), names=names))
        print(f"   {cell['cell']:6s} M = {M:3d}  {lab:12s} {v['kind']:6s} "
              + ";  ".join(f"{k} {mp.nstr(mp.mpf(rows[-1][k]), 14)} = {nm or 'no name'}" for k, nm in names.items()),
              flush=True)
    return rows


# ---------------------------------------------------------------- the run

def main():
    t0 = time.time()
    out = {}
    precision(20)
    print("Checks")
    worst = 0
    for E in (1, mp.mpf("2.5"), mp.mpf("3.9")):
        known = mp.ellipk(1 - mp.mpf(E) ** 2 / 16) / (2 * mp.pi ** 2)
        worst = max(worst, abs(rho_cell("K^2", E) - known))
    print(f"   the square net against the elliptic integral at E = 1, 2.5, 3.9: largest difference {mp.nstr(worst, 3)}")
    rng = np.random.default_rng(1)
    n, width = 20_000_000, 0.02
    ok = tried = 0
    for cell, energies in (("K^2", (1, 2.5, 3.5)), ("F3", (-2.5, 1, 4)), ("K^3", (1, 3, 5)), ("F4", (1, 4, 7)),
                           ("R4", (2, 6, 12)), ("K F3", (-3, 2, 6))):
        a = action(cell, rng, n)
        walks = rs.cell_walks(CELLS[cell]["blocks"], 4)
        moments = [float(np.mean(a ** j)) for j in (1, 2)]
        line = []
        for E in energies:
            direct = float(np.mean(np.abs(a - E) < width / 2)) / width
            mine = float(rho_cell(cell, E))
            tried += 1
            ok += abs(direct - mine) < 0.02 * mine
            line.append(f"{E}: {mine:.5f} against {direct:.5f}")
        print(f"   {cell:5s} over {n} random waves: mean and mean square of the action {moments[0]:.4f}, {moments[1]:.4f}"
              f" (walk numbers {walks[1]}, {walks[2]}); rho at " + ", ".join(line))
    print(f"   rho from the equation within 2% of the direct count: {ok} of {tried} energies")

    print("\nThe features at the special energies (d is the distance from the special energy)")
    rows, ok = [], 0
    for net, E, kind, words, f, side in features():
        d = mp.mpf(10) ** -6
        mine = NETS[net][2](mp.mpf(E) + side * d)
        if kind == "corner":                                 # rho = rho_s + b sqrt(d) on one side: two distances
            mine = 2 * NETS[net][2](mp.mpf(E) + side * d / 4) - mine
        want = f(d)
        good = abs(mine - want) < mp.mpf(10) ** -4 * max(want, mp.mpf("0.01"))
        ok += bool(good)
        rows.append(dict(net=net, energy=E, kind=kind, form=words, curve=mp.nstr(mine, 12), closed=mp.nstr(want, 12)))
        print(f"   {net:18s} E = {E:3d}  {kind:22s} rho = {words:28s} curve {mp.nstr(mine, 10):>14s}  "
              f"closed form {mp.nstr(want, 10):>14s}  {'agrees' if good else 'DIFFERS'}")
    print(f"   closed forms that the curve follows at distance 10^-6: {ok} of {len(rows)}")
    out["features"] = rows

    print("\nThe curves")
    out["curves"] = {}
    for net, (cell, (lo, hi), f) in NETS.items():
        special = sorted({mp.mpf(r["energy"]) * s for r in rows if r["net"] == net for s in (1, -1)
                          if lo <= r["energy"] * s <= hi} | {mp.mpf(lo), mp.mpf(hi)})
        grid = [lo + (hi - lo) * (k + mp.mpf("0.5")) / 80 for k in range(80)]
        grid = [E for E in grid if min(abs(E - s) for s in special) > mp.mpf("0.01") and abs(E) > mp.mpf("0.01")]
        pts = [(float(E), float(f(E))) for E in grid]
        out["curves"][net] = pts
        top = max(pts, key=lambda t: t[1])
        print(f"   {net:18s} {len(pts)} energies from {lo} to {hi}; the largest rho on the grid {top[1]:.4f} at E = {top[0]:.3f}"
              f"   ({round(time.time() - t0)} s)", flush=True)

    print("\nThe return sum at the regular whole numbers M with a card")
    rows = whole_numbers()
    out["whole_numbers"] = rows
    for w, what in ((2, "a period of the curve at M over π"), (3, "a value of the card at M")):
        sub = [r for r in rows if r["weight"] == w and r["tested"]]
        whole = sum(all(v is not None for v in r["names"].values()) for r in sub)
        skipped = sum(1 for r in rows if r["weight"] == w and not r["tested"])
        print(f"   {w} variables: every part is {what} at {whole} of {len(sub)} values of M"
              + (f"; {skipped} not tested (the level of the card is above 200)" if skipped else ""))
    json.dump(out, open(os.path.join(HERE, "states_per_energy.json"), "w"), indent=1)
    print(f"\n{round(time.time() - t0)} s")


if __name__ == "__main__":
    main()
