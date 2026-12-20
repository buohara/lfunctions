"""The lowest band of every element of the JARVIS-WTB dataset with a cubic or diamond net, against that net.

    OMP_NUM_THREADS=1 python3 -I net_labels.py      download the models (first run, about 60 MB), fit, print the table
                                                    and write net_labels.json (about 3 minutes after the download)

The rule that is measured. A band of a real material carries the label of a cell when its energy is a function of
the action of that cell. For the three nets with one kind of step the function is linear:

    face-centred and body-centred cubic    energy = e0 - t a(k),   a(k) = sum over the nearest neighbours R of cos(2 pi k.R)
    diamond                                energy = e0 - t |f(k)|, f(k) = sum over the 4 neighbours of exp(2 pi i k.R)

so a(k) is the action of the cell (R4 - 4 and F4) and |f|^2 = R4. The neighbours are found from the cell of each
file. The two numbers e0 and t are fitted by least squares over a grid of 8^3 wave numbers, and the label is
judged by the root mean square difference as a share of the width of the band.

Check: silicon gives the numbers of `hopping_models.py` (t near 1.0 eV, difference near 0.1 eV).

A number that the diamond net fixes: the lowest band has R4 = 16, 4 and 0 at Γ, L and X, so
(E(L) - E(Γ)) / (E(X) - E(Γ)) = (4 - 2)/(4 - 0) = 1/2 for every material of the class.
"""
import itertools
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hopping_models import DATA, Model, fetch

HERE = os.path.dirname(os.path.abspath(__file__))
NETS = {"Fm-3m": "face-centred cubic", "Im-3m": "body-centred cubic", "Fd-3m": "diamond"}


def neighbours(cell, shift=np.zeros(3)):
    """the lattice vectors R, as whole numbers, for which shift + R (in units of the cell) is shortest"""
    best, out = None, []
    for R in itertools.product(range(-3, 4), repeat=3):
        d = np.linalg.norm((np.array(R) + shift) @ cell)
        if d < 1e-6:
            continue
        if best is None or d < best - 1e-4:
            best, out = d, [R]
        elif abs(d - best) < 1e-4:
            out.append(R)
    return np.array(out)


def action(net, model, z):
    pos = z.read("POSCAR").decode().split("\n")
    count = sum(int(x) for x in pos[6].split())
    atoms = np.array([[float(x) for x in pos[8 + i].split()[:3]] for i in range(count)])
    if net == "diamond":
        R = neighbours(model.cell, atoms[1] - atoms[0])
        return (lambda k: abs(np.sum(np.exp(2j * np.pi * (R @ k))))), len(R)
    R = neighbours(model.cell)
    return (lambda k: float(np.sum(np.cos(2 * np.pi * (R @ k))))), len(R)


def fit(jid, net, n=8):
    model, z = Model(jid), fetch(jid)
    a, shell = action(net, model, z)
    grid = [np.array([i, j, l]) / n for i in range(n) for j in range(n) for l in range(n)]
    e = np.array([model.energies(k)[0] for k in grid])
    x = np.array([a(k) for k in grid])
    A = np.stack([np.ones_like(x), -x], axis=1)
    (e0, t), *_ = np.linalg.lstsq(A, e, rcond=None)
    rms = float(np.sqrt(np.mean((e - A @ np.array([e0, t])) ** 2)))
    width = float(e.max() - e.min())
    second = np.array([model.energies(k)[2] for k in grid[::7]])     # the next band, past the spin partner
    ratio = None
    if net == "diamond":
        g, x, l = (model.energies(k)[0] for k in ((0, 0, 0), (0.5, 0, 0.5), (0.5, 0.5, 0.5)))
        ratio = float((l - g) / (x - g))
    return dict(jid=jid, net=net, neighbours=shell, states=model.n, e0=float(e0), t=float(t), rms=rms, width=width,
                share=rms / width, bottom=float(e.min()), alone=bool(second.min() > e.max()), ratio=ratio)


if __name__ == "__main__":
    formulas = json.load(open(os.path.join(DATA, "wann_formulas.json")))
    todo = sorted((v["formula"], jid, NETS[v["spg"]]) for jid, v in formulas.items()
                  if v["spg"] in NETS and v["natoms"] == (2 if v["spg"] == "Fd-3m" else 1)
                  and sum(c.isupper() for c in v["formula"]) == 1 and v["formula"].isalpha())
    rows = []
    for formula, jid, net in todo:
        try:
            r = fit(jid, net)
        except Exception as err:                             # a file that does not parse is listed and skipped
            print(f"   {formula:3s} {jid:12s} not read: {type(err).__name__}", flush=True)
            continue
        r["formula"] = formula
        rows.append(r)
        print(f"   {formula:3s} {jid:12s} {net:20s} {r['neighbours']:2d} neighbours  t = {r['t']:+7.3f} eV  width "
              f"{r['width']:6.2f} eV  difference {r['rms']:6.3f} eV = {100 * r['share']:5.1f}% of the width"
              f"{'' if r['alone'] else '   (the band meets the next one)'}", flush=True)
    for net in NETS.values():
        sub = [r for r in rows if r["net"] == net]
        print(f"   {net}: {len(sub)} models, difference from {100 * min(r['share'] for r in sub):.1f}% to "
              f"{100 * max(r['share'] for r in sub):.1f}% of the width; within 5% at {sum(r['share'] <= 0.05 for r in sub)}")
    print("   the ratio (E(L) - E(Γ)) / (E(X) - E(Γ)) of the lowest band, 1/2 for the diamond net: "
          + ", ".join(f"{r['formula']} {r['ratio']:.3f}" for r in rows if r["ratio"] is not None))
    for cut in (0.05, 0.10):
        print(f"   the lowest band follows its net to within {int(100 * cut)}% of its width: "
              f"{sum(r['share'] <= cut for r in rows)} of {len(rows)} elements")
    json.dump(rows, open(os.path.join(HERE, "net_labels.json"), "w"), indent=1)
