"""The special energies of the hopping models of real materials, from the JARVIS-WTB dataset.

    OMP_NUM_THREADS=1 python3 -I hopping_models.py            download the models (first run), find the special
                                            energies, print the tables and write hopping_models.json (about 12 minutes)
    OMP_NUM_THREADS=1 python3 -I hopping_models.py JVASP-667  one material (materials can run side by side)
    python3 -I hopping_models.py compare    the table of measured energies from the stored results

The model. A hopping model of a crystal has n states in the cell and an n-by-n array H(R) of step strengths for
each lattice vector R, in electron volts. A wave with wave numbers k = (k1, k2, k3), in units of the reciprocal
cell, multiplies the field by exp(2 pi i k.R) for a step R, so its energies are the n eigenvalues of

    H(k) = sum over R of H(R) exp(2 pi i k.R) / weight(R).

This is the equation of the route with strengths that are not whole numbers: with X_j = exp(2 pi i k_j), the
energies E are the roots of the characteristic polynomial of H(X), a polynomial in E and the X_j.

The special energies. An energy is special when the level set of that polynomial is singular: a band E_n(k) has
zero slope there (a bottom, a top or a saddle), or two bands touch. They are the special values of the cell, for
any strengths. Bottoms, tops and saddles are found by a search for the zeros of the slope from a grid of starting
points. The energies at the points of high symmetry of the cell are listed with them: there the slope vanishes by
symmetry, and measurements are quoted at these points.

Where each equation comes from, with its check:
    H(k)             the file wannier90_hr.dat of each material; checked against the energies that JARVIS stores
                     for the same model at the same wave numbers (the largest difference is printed)
    the slope        central differences of E_n(k); a point is kept when the slope is below 10^-6 eV
    the model        each model is a fit to a calculation of the bands; the largest difference between the
                     two at each labelled point is printed, and a special energy is used only where the
                     model follows its source
    the ideal net    the honeycomb net with one strength t has special energies 0, t and 3t from the touching
                     point; the model of graphene is compared with these

The dataset: K. F. Garrity and K. Choudhary, Scientific Data 8, 106 (2021); the files are on figshare. All
energies are in electron volts and are measured from the Fermi energy stored with the model.
"""
import io
import json
import os
import sys
import urllib.request
import zipfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "data", "jarvis")
INDEX = "https://ndownloader.figshare.com/files/25295732"
MATERIALS = {                                               # JARVIS id: (name, net, dimension, energy window)
    "JVASP-667": ("graphene", "honeycomb", 2, (-21.0, 4.0)),
    "JVASP-1002": ("silicon", "diamond", 3, (-13.0, 4.5)),
    "JVASP-867": ("copper", "face-centred cubic", 3, (-10.0, 2.0)),
    "JVASP-85013": ("Fe3Sn2", "kagome layers", 3, (-0.6, 0.3)),
}
SKIP = {"JVASP-667": ("A", "L", "H")}                       # a single layer: the points off the plane repeat Γ, M, K
K_LINE = {"JVASP-85013": [(1 / 3 + t / 3, t / 3, -1 / 3 + t / 3) for t in np.linspace(0, 1.5, 31)]}


def fetch(jid):
    os.makedirs(os.path.join(DATA, jid), exist_ok=True)
    path = os.path.join(DATA, jid, "model.zip")
    if not os.path.exists(path):
        get = lambda url: urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-urllib"}),
                                                 timeout=900).read()
        index = os.path.join(DATA, "raw_files.bin")
        if not os.path.exists(index):
            open(index, "wb").write(get(INDEX))
        z = zipfile.ZipFile(index)
        files = json.loads(z.read(z.namelist()[0]))["WANN"]
        url = next(i["download_url"] for i in files if i["name"] == jid + ".zip")
        open(path, "wb").write(get(url))
    return zipfile.ZipFile(path)


class Model:
    def __init__(self, jid):
        z = fetch(jid)
        self.jid = jid
        lines = z.read("wannier90_hr.dat").decode().split("\n")
        n, nr = int(lines[1]), int(lines[2])
        rows = (nr + 14) // 15
        weights = np.array(" ".join(lines[3:3 + rows]).split(), dtype=float)
        body = np.array(" ".join(lines[3 + rows:3 + rows + n * n * nr]).split(), dtype=float).reshape(nr, n * n, 7)
        self.n, self.R = n, body[:, 0, :3].astype(int)
        H = np.zeros((nr, n, n), dtype=complex)
        i, j = body[0, :, 3].astype(int) - 1, body[0, :, 4].astype(int) - 1
        H[:, i, j] = body[:, :, 5] + 1j * body[:, :, 6]
        self.H = H / weights[:, None, None]
        info = json.loads(z.read(jid + ".json"))
        self.fermi = float(info["info_mesh"]["efermi"])
        self.stored = info
        pos = z.read("POSCAR").decode().split("\n")
        self.cell = np.array([[float(x) for x in pos[k].split()] for k in (2, 3, 4)]) * float(pos[1])

    def energies(self, k):
        phase = np.exp(2j * np.pi * (self.R @ np.asarray(k, dtype=float)))
        return np.linalg.eigvalsh(np.tensordot(phase, self.H, axes=(0, 0))) - self.fermi

    def path(self):
        """the wave numbers of the path stored with the model, and the labels on it"""
        z = fetch(self.jid)
        ks, labels = [], {}
        for line in z.read("KPOINTS.bands").decode().split("\n")[3:]:
            w = line.split()
            if len(w) >= 4:
                if len(w) > 4:
                    labels[len(ks)] = w[4].replace("\\", "")
                ks.append([float(x) for x in w[:3]])
        return np.array(ks), labels

    def check(self, lo=-12.0, hi=2.0):
        """(the largest difference between H(k) here and the energies of the model that JARVIS stores on its path,
        after the constant shift between the two; for each labelled point, the largest difference between the model
        and the calculation it was fitted to, over the states of the model between lo and hi)"""
        ks, labels = self.path()
        bz = self.stored["info_bz"]
        wan, vrun = np.array(bz["eigs_wan"], dtype=float), np.array(bz["eigs_vrun"], dtype=float)
        if len(wan) != len(ks):
            return None, {}
        mine = np.array([self.energies(k) + self.fermi for k in ks])
        d = np.sort(wan, axis=1) - mine
        worst = float(np.max(np.abs(d - np.median(d))))
        fidelity, self.points, self.source = {}, {}, {}
        for i, name in labels.items():
            name = {"Gamma": "Γ", "GAMMA": "Γ"}.get(name, name)
            if name in SKIP.get(self.jid, ()) or name in self.points:
                continue
            shift = float(bz["efermi"]) - self.fermi        # the stored energies are measured from the Fermi energy
            e, src = np.sort(wan[i]) + shift, np.sort(vrun[i]) + shift       # of the path run
            self.points[name], self.source[name] = ks[i], src
            diffs = [float(np.min(np.abs(src - x))) for x in e if lo <= x <= hi]
            fidelity[name] = max(diffs) if diffs else 0.0
        return worst, fidelity


def slope(model, k, band, dim, h=1e-4):
    g = np.zeros(dim)
    for a in range(dim):
        d = np.zeros(3)
        d[a] = h
        g[a] = (model.energies(k + d)[band] - model.energies(k - d)[band]) / (2 * h)
    return g


def hessian(model, k, band, dim, h=2e-3):
    C = np.zeros((dim, dim))
    for a in range(dim):
        d = np.zeros(3)
        d[a] = h
        C[:, a] = (slope(model, k + d, band, dim) - slope(model, k - d, band, dim)) / (2 * h)
    return (C + C.T) / 2


def search(model, dim, window, seeds):
    """the bottoms, tops and saddles of every band in the window: (energy, band, kind, starts that reach it).
    Newton steps on the slope from a grid of starting points; a step is at most 0.05 of the reciprocal cell."""
    grid = np.linspace(0, 1, seeds, endpoint=False) + 0.5 / seeds
    starts = [np.array([a, b, c]) for a in grid for b in grid for c in (grid if dim == 3 else [0.0])]
    sample = np.array([model.energies(k) for k in starts])
    bands = [b for b in range(model.n) if sample[:, b].max() > window[0] and sample[:, b].min() < window[1]]
    found = {}
    kinds = {2: ("bottom", "saddle", "top"), 3: ("bottom", "saddle 1", "saddle 2", "top")}[dim]
    for band in bands:
        for k0 in starts:
            k = k0.copy()
            for _ in range(30):
                g = slope(model, k, band, dim)
                if np.max(np.abs(g)) < 1e-7:
                    break
                C = hessian(model, k, band, dim)
                try:
                    step = -np.linalg.solve(C, g)
                except np.linalg.LinAlgError:
                    break
                size = np.max(np.abs(step))
                k[:dim] += step * min(1.0, 0.05 / size) if size else 0
            if np.max(np.abs(slope(model, k, band, dim))) > 1e-6:
                continue
            e = model.energies(k)
            near = np.sort(np.abs(e - e[band]))
            if not window[0] <= e[band] <= window[1] or near[2] < 2e-3:
                continue                                     # a touching point is listed with the points of symmetry
            C = hessian(model, k, band, dim)
            key = (round(float(e[band]), 2), int(np.sum(np.linalg.eigvalsh(C) < 0)))
            if key not in found:
                found[key] = dict(energy=float(e[band]), kind=kinds[key[1]], k=[round(float(x) % 1, 4) for x in k],
                                  starts=0)
            found[key]["starts"] += 1
    return sorted(found.values(), key=lambda r: r["energy"])


def levels(e, window, tol=5e-3):
    out = []
    for x in e:
        if out and abs(x - out[-1][0]) < tol:
            out[-1][1] += 1
        else:
            out.append([float(x), 1])
    return [(x, m) for x, m in out if window[0] <= x <= window[1]]


def at_points(model, window):
    """the energies at the labelled points of the stored path, with the number of states that meet there, from
    the model and from the calculation it was fitted to"""
    out = []
    for name, k in model.points.items():
        out.append(dict(point=name, k=[round(float(x), 4) for x in k],
                        model=levels(model.energies(k), window), source=levels(model.source[name], window)))
    return out


def run(jid, seeds=None):
    name, net, dim, window = MATERIALS[jid]
    model = Model(jid)
    print(f"\n{name} ({jid}): {model.n} states in the cell, {len(model.R)} lattice vectors, Fermi energy "
          f"{model.fermi:.4f} eV; the net of its atoms is {net}")
    worst, fidelity = model.check(*window)
    print("   H(k) against the energies of the model stored by JARVIS on its path: " +
          ("no stored path" if worst is None else f"largest difference {worst:.1e} eV"))
    print("   the model against the calculation it was fitted to, largest difference at each labelled point (eV): "
          + ", ".join(f"{k} {v:.3f}" for k, v in fidelity.items()))
    pts = at_points(model, window)
    show = lambda rows: ", ".join(f"{x:+.3f} ({m})" for x, m in rows)
    for r in pts:
        print(f"   at {r['point']} {r['k']}, with the number of states")
        print(f"        model:  {show(r['model'])}")
        print(f"        source: {show(r['source'])}")
    special, line = [], []
    if jid in K_LINE:                                        # the corner K of the hexagonal layers, along the stacking
        for k in K_LINE[jid]:
            line.append(dict(k=[round(float(x), 4) for x in k], model=levels(model.energies(k), window, tol=0)))
        print("   along the line through the corner K of the layers, the energies of the model in the window:")
        for r in line[::5]:
            print(f"        {r['k']}: " + ", ".join(f"{x:+.3f}" for x, m in r["model"]))
    else:
        special = search(model, dim, window, seeds=seeds or (18 if dim == 2 else 5))
        groups = []
        for r in special:
            if groups and r["energy"] - groups[-1][-1]["energy"] < 0.03:
                groups[-1].append(r)
            else:
                groups.append([r])
        print(f"   bottoms, tops and saddles found by the search: {len(special)}, in {len(groups)} groups of energies"
              f" closer than 0.03 eV")
        for r in special:
            print(f"      {r['energy']:+8.3f} eV  {r['kind']:9s} at k = {r['k']}  ({r['starts']} starts)")
    return dict(jid=jid, name=name, net=net, fermi=model.fermi, states=model.n, check=worst, fidelity=fidelity,
                points=pts, special=special, groups=len(groups) if special else 0, k_line=line)


def honeycomb(result):
    """the two bands of graphene that touch at K against the honeycomb net with one strength"""
    at = {r["point"]: [x for x, m in r["model"]] for r in result["points"]}
    dirac = min(at["K"], key=abs)
    below, above = max(e for e in at["M"] if e < dirac), min(e for e in at["M"] if e > dirac)
    t = (above - below) / 2
    print("\nGraphene against the honeycomb net with one strength t")
    print(f"   the two bands touch at K at {dirac:+.3f} eV; the saddles at M are at {below:+.3f} and {above:+.3f} eV")
    print(f"   the ideal net has its saddles at -t and +t: t = {t:.3f} eV from their distance; the saddles of the model"
          f" sit {dirac - below:.3f} below and {above - dirac:.3f} above the touching point")
    t2 = -(above + below - 2 * dirac) / 2
    src = {r["point"]: [x for x, m in r["source"]] for r in result["points"]}
    bottom = dirac - 3 * t - 9 * t2
    seen = min(src["Γ"], key=lambda e: abs(e - bottom))
    print(f"   with a second strength t' between second neighbours the energy is 3t' ± t sqrt(3 + F3) - t' F3, a function"
          f" of the triangular cell F3 alone; the saddles sit at -t - t' and t - t', so t' = {t2:.3f} eV")
    print(f"   that net puts the bottom of the lower band at Γ at -3t - 9t' = {bottom:+.3f} eV; the source calculation has"
          f" a state there at {seen:+.3f} eV: a difference of {seen - bottom:+.2f} eV")
    return dict(dirac=dirac, saddle_below=below, saddle_above=above, t=t, t2=t2, bottom_net=bottom, bottom_source=seen)


def diamond(n=12):
    """the lowest band of silicon against the lower branch of the diamond net, energy = e0 - t sqrt(R4), with
    R4 = |1 + X1 + X2 + X3|^2. Both e0 and t are fixed by two energies: X (R4 = 0) and Γ (R4 = 16)."""
    model = Model("JVASP-1002")
    low = lambda k: float(model.energies(k)[0])
    r4 = lambda k: abs(1 + sum(np.exp(2j * np.pi * x) for x in k)) ** 2
    e0, t = low((0.5, 0, 0.5)), (low((0.5, 0, 0.5)) - low((0, 0, 0))) / 4
    print("\nThe lowest band of silicon against the diamond net with one strength")
    print(f"   energy = e0 - t sqrt(R4), with e0 = {e0:.3f} eV from X and t = {t:.3f} eV from Γ")
    rows = []
    for name, k in (("L", (0.5, 0.5, 0.5)), ("K", (0.375, 0.375, 0.75)), ("W", (0.5, 0.25, 0.75))):
        rows.append(dict(point=name, net=e0 - t * np.sqrt(r4(k)), model=low(k)))
        print(f"   at {name}: the net gives {rows[-1]['net']:+.3f} eV, the model {rows[-1]['model']:+.3f} eV")
    grid = [(a / n, b / n, c / n) for a in range(n) for b in range(n) for c in range(n)]
    diff = np.array([low(k) - (e0 - t * np.sqrt(r4(k))) for k in grid])
    width = 4 * t
    print(f"   over {len(grid)} wave numbers: root mean square difference {np.sqrt(np.mean(diff ** 2)):.3f} eV, largest "
          f"{np.max(np.abs(diff)):.3f} eV; the band is {width:.2f} eV wide")
    touch = model.energies((0.5, 0, 0.5))
    print(f"   at X the net has its two branches touching; the model has {int(np.sum(np.abs(touch - touch[0]) < 5e-3))}"
          f" states at {touch[0]:+.3f} eV")
    return dict(e0=e0, t=t, points=rows, rms=float(np.sqrt(np.mean(diff ** 2))), largest=float(np.max(np.abs(diff))),
                width=width)


# measured energies in eV. Copper: averages over several experiments (R. Courths and S. Hüfner, Phys. Rep. 112, 53
# (1984)), as tabulated by Marini, Onida and Del Sole, arXiv:cond-mat/0110525, Table I; relative to the Fermi energy.
# Silicon: Landolt-Börnstein, as tabulated by Arnaud and Alouani, arXiv:cond-mat/9911313, Table IV; relative to the top
# of the filled bands. Graphene: the peak of the optical conductivity, Mak, Shan and Heinz, Phys. Rev. Lett. 106,
# 046401 (2011), and the saddle below the touching point in photoemission of a doped layer, arXiv:1012.0460.
MEASURED = {
    "JVASP-867": [("Γ", "top of the d states", "top d", -2.78), ("X", "top of the d states", "top d", -2.01),
                  ("L", "top of the d states", "top d", -2.25), ("Γ", "bottom of the band", "bottom", -8.60)],
    "JVASP-1002": [("Γ", "bottom of the filled bands", "bottom", -12.5), ("L", "lowest state", "L 1", -9.3),
                   ("L", "second state", "L 2", -6.7), ("X", "top filled state", "X top", -2.9),
                   ("L", "top filled state", "L top", -1.2), ("L", "lowest empty state", "L empty 1", 2.4),
                   ("L", "second empty state", "L empty 2", 4.15)],
}


def compare(out):
    """each measured energy against the special energy of the model and of its source at the same point"""
    rows = []

    def pick(levels, what, zero):
        e = sorted(x - zero for x, m in levels)
        filled, empty = [x for x in e if x <= 1e-3], [x for x in e if x > 1e-3]
        if what in ("bottom", "L 1"):
            return e[0]
        if what == "L 2":
            return e[1]
        if what in ("X top", "L top"):
            return filled[-1]
        if what == "L empty 1":
            return empty[0]
        if what == "L empty 2":
            return empty[1]
        if what == "top d":                                  # the highest state below -1 eV: above it lies the s band
            return max(x for x in e if x < -1.0)

    for jid, items in MEASURED.items():
        if jid not in out:
            continue
        at = {r["point"]: r for r in out[jid]["points"]}
        zero = {"model": 0.0, "source": 0.0}
        if jid == "JVASP-1002":                              # silicon: energies from the top of the filled bands
            for key in zero:
                zero[key] = max(x for x, m in at["Γ"][key] if x <= 0.05)
        for point, words, what, measured in items:
            rows.append(dict(material=out[jid]["name"], point=point, feature=words, measured=measured,
                             model=pick(at[point]["model"], what, zero["model"]),
                             source=pick(at[point]["source"], what, zero["source"])))
    if "JVASP-1002" in out:                                  # the gap of silicon: lowest empty bottom of the search
        r = out["JVASP-1002"]
        at = {q["point"]: q for q in r["points"]}
        top = max(x for x, m in at["Γ"]["model"] if x <= 0.05)
        low = min(x["energy"] for x in r["special"] if x["kind"] == "bottom" and x["energy"] > top + 0.1)
        rows.append(dict(material="silicon", point="near X", feature="gap: lowest empty bottom above the top filled state",
                         measured=1.17, model=low - top, source=None))
    if "honeycomb" in out:
        h = out["honeycomb"]
        src = {r["point"]: [x for x, m in r["source"]] for r in out["JVASP-667"]["points"]}
        s_below, s_above = max(x for x in src["M"] if x < -0.5), min(x for x in src["M"] if x > 0.5)
        rows.append(dict(material="graphene", point="M", feature="saddle to saddle (peak of the optical conductivity)",
                         measured=4.62, model=h["saddle_above"] - h["saddle_below"], source=s_above - s_below))
        rows.append(dict(material="graphene", point="M", feature="saddle below the touching point (doped layer)",
                         measured=-2.52, model=h["saddle_below"] - h["dirac"], source=s_below))
    print("\nMeasured energies against the special energies (eV)")
    print(f"   {'material':9s} {'point':6s} {'feature':52s} {'measured':>9s} {'model':>8s} {'source':>8s} {'model - measured':>17s}")
    for r in rows:
        src = "        " if r["source"] is None else f"{r['source']:8.2f}"
        print(f"   {r['material']:9s} {r['point']:6s} {r['feature']:52s} {r['measured']:9.2f} {r['model']:8.2f} "
              f"{src} {r['model'] - r['measured']:17.2f}")
    for tol in (0.3, 1.0):
        print(f"   the special energy of the model within {tol} eV of the measured energy: "
              f"{sum(abs(r['model'] - r['measured']) <= tol for r in rows)} of {len(rows)}")
    print(f"   the model within 0.1 eV of its source at these points: "
          f"{sum(abs(r['model'] - r['source']) <= 0.1 for r in rows if r['source'] is not None)} of "
          f"{sum(r['source'] is not None for r in rows)}")
    return rows


if __name__ == "__main__":
    path = os.path.join(HERE, "hopping_models.json")
    out = json.load(open(path)) if os.path.exists(path) else {}
    for jid in ([] if sys.argv[1:] == ["compare"] else sys.argv[1:] or MATERIALS):
        out[jid] = run(jid)
        if jid == "JVASP-667":
            out["honeycomb"] = honeycomb(out[jid])
        json.dump(out, open(path + f".{jid}", "w"), indent=1)   # one file for each material; merged below
    for jid in MATERIALS:
        part = path + f".{jid}"
        if os.path.exists(part):
            d = json.load(open(part))
            out.update({k: v for k, v in d.items() if k in (jid, "honeycomb") and (k != "honeycomb" or jid == "JVASP-667")})
    if all(j in out for j in MATERIALS):
        out["compare"] = compare(out)
        out["diamond"] = diamond()
    json.dump(out, open(path, "w"), indent=1)
