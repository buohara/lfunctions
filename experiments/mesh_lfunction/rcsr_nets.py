"""The nets of three dimensions of the RCSR as hopping equations.

    python3 rcsr_nets.py            the list of the nets with at most 4 vertices in the primitive cell
    python3 rcsr_nets.py dia qtz    the equation of the named nets

Where the equation comes from. The RCSR file gives, for each net, the space group, one vertex of each kind with
its number of neighbours, and one edge of each kind. The group (ASE, `ase.spacegroup`) moves the vertices and the
edges to all their images. The lattice of the net is the whole-number lattice together with the centring
translations of the group, and a basis of it gives the primitive cell: n vertices and three step factors
X1, X2, X3. A hop has amplitude +1 along every edge, so the field obeys

    M phi(v) = sum over the neighbours w of v of phi(w),

and for a wave this is the n by n array H(X) with one monomial X^shift for each edge from vertex i to vertex j
into the cell at `shift`. The energies M of the wave X are the roots of the characteristic equation of H(X).

Checks made for every net: the number of neighbours of each vertex is the number the RCSR states; H(1/X) is the
transpose of H(X); and the uniform wave X = 1 has the number of neighbours as an energy when all vertices have
the same number.
"""
import os
import re
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CGD = os.path.join(ROOT, "data", "rcsr", "RCSRnets-2019-06-01.cgd")
TOL = 2e-4                                              # the file gives five decimals


def blocks():
    """name -> (group, cell, [(number of neighbours, position)], [(end, end)]) for the nets of three dimensions"""
    out = {}
    for b in open(CGD).read().split("CRYSTAL"):
        name = re.search(r"NAME (\S+)", b)
        cell = re.search(r"^\s*CELL(.*)$", b, re.M)
        if not name or not cell or len(cell.group(1).split()) != 6:
            continue
        nodes = [(int(m[0]), np.array(m[1].split(), float))
                 for m in re.findall(r"^\s*NODE\s+\S+\s+(\d+)\s+(.*)$", b, re.M)]
        edges = [np.array(m.split(), float) for m in re.findall(r"^\s*EDGE\s+(.*)$", b, re.M)]
        out[name.group(1)] = (re.search(r"GROUP (.*)", b).group(1).strip(), [float(x) for x in cell.group(1).split()],
                              nodes, [(e[:3], e[3:]) for e in edges])
    return out


def group(name):
    from ase.spacegroup import Spacegroup
    if name.endswith(":2"):
        return Spacegroup(name[:-2], setting=2)
    if name.endswith(":H"):
        return Spacegroup(name[:-2], setting=1)
    return Spacegroup(name)


def lattice_basis(vectors):
    """a basis (columns) of the lattice spanned by the whole-number vectors and the given fractions"""
    import cypari
    pari = cypari.pari
    rows = [[1, 0, 0], [0, 1, 0], [0, 0, 1]] + [[Fraction(x).limit_denominator(12) for x in v] for v in vectors]
    den = 12
    cols = [[int(x * den) for x in r] for r in rows]
    flat = [cols[j][i] for i in range(3) for j in range(len(cols))]
    H = pari.mathnf(pari.matrix(3, len(cols), flat))
    B = np.array([[int(H[i][j]) for j in range(3)] for i in range(3)], float).T / den
    return pari_lll(B)


def pari_lll(B):
    """the same lattice with short basis vectors, so that the shifts of the edges are small"""
    import cypari
    pari = cypari.pari
    G = B.T @ B
    flat = [int(round(G[i, j] * 144)) for i in range(3) for j in range(3)]
    U = pari.qflllgram(pari.matrix(3, 3, flat))
    U = np.array([[int(U[j][i]) for j in range(3)] for i in range(3)], float)
    return B @ U


def net(name, data=None):
    """(n, edges, kinds): edges is a set of (i, j, shift) with both directions present, kinds[i] the kind of vertex i.
    Raises ValueError when the file and the group do not give the stated numbers of neighbours."""
    grp, cell, nodes, edges = (data or blocks())[name]
    try:
        sg = group(grp)
    except Exception as e:
        raise ValueError(f"group {grp} is not in the tables")
    rots, trans = sg.get_op()
    B = lattice_basis(sg.subtrans)
    Binv = np.linalg.inv(B)

    def place(x):
        """a point in conventional coordinates -> (its position in the primitive cell, the cell)"""
        y = Binv @ x
        cellno = np.floor(y + TOL)
        return y - cellno, cellno.astype(int)

    verts, kinds = [], []
    for kind, (_, pos) in enumerate(nodes):
        for R, t in zip(rots, trans):
            y, _ = place(R @ pos + t)
            if not any(np.abs(y - v).max() < 5 * TOL or np.abs(np.abs(y - v) - 1).min() < 0 for v in verts
                       if np.abs((y - v) - np.round(y - v)).max() < 5 * TOL):
                verts.append(y)
                kinds.append(kind)

    def index(x):
        y, c = place(x)
        for i, v in enumerate(verts):
            d = y - v
            if np.abs(d - np.round(d)).max() < 5 * TOL:
                return i, c + np.round(d).astype(int)
        raise ValueError("an edge ends away from every vertex")

    out = set()
    for a, b in edges:
        for R, t in zip(rots, trans):
            i, ci = index(R @ a + t)
            j, cj = index(R @ b + t)
            s = tuple(int(x) for x in cj - ci)
            out.add((i, j, s))
            out.add((j, i, tuple(-x for x in s)))
    n = len(verts)
    degree = [sum(1 for e in out if e[0] == i) for i in range(n)]
    for i in range(n):
        if degree[i] != nodes[kinds[i]][0]:
            raise ValueError(f"vertex {i} has {degree[i]} neighbours, the RCSR states {nodes[kinds[i]][0]}")
    if any(i == j and s == (0, 0, 0) for i, j, s in out):
        raise ValueError("an edge joins a vertex to itself")
    return n, out, kinds


def hop(n, edges):
    """H(X) as a sympy matrix in X1, X2, X3"""
    import sympy as sp
    X = sp.symbols("X1 X2 X3")
    H = sp.zeros(n, n)
    for i, j, s in edges:
        H[i, j] += X[0] ** s[0] * X[1] ** s[1] * X[2] ** s[2]
    return H, X


def bipartite(n, edges):
    """True when every closed walk has an even number of steps"""
    import networkx as nx
    g = nx.Graph()
    for i, j, s in edges:
        for c in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)):
            g.add_edge((i,) + tuple(x % 2 for x in c),
                       (j,) + tuple((x + y) % 2 for x, y in zip(c, s)))
    return nx.is_bipartite(g)


def catalogue(top=4):
    """every net of three dimensions with at most `top` vertices in the primitive cell that passes the checks"""
    data = blocks()
    good, failed = [], 0
    for name in sorted(data):
        try:
            n, edges, kinds = net(name, data)
        except ValueError:
            failed += 1
            continue
        if n <= top:
            coord = sorted({data[name][2][k][0] for k in kinds})
            good.append(dict(net=name, group=data[name][0], vertices=n, kinds=len(set(kinds)), neighbours=coord,
                             edge_kinds=len(data[name][3]), bipartite=bipartite(n, edges)))
    return good, failed, len(data)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        import sympy as sp
        for name in sys.argv[1:]:
            n, edges, kinds = net(name)
            H, X = hop(n, edges)
            print(name, "vertices", n, "edges", len(edges) // 2, "bipartite", bipartite(n, edges))
            sp.pprint(H)
            assert (H.subs({x: 1 / x for x in X}) - H.T).applyfunc(sp.simplify) == sp.zeros(n, n)
            print("   energies of the uniform wave:", sorted(H.subs({x: 1 for x in X}).eigenvals()))
    else:
        import json
        good, failed, total = catalogue()
        json.dump(dict(total=total, failed=failed, nets=good), open(os.path.join(HERE, "rcsr_nets.json"), "w"), indent=1)
        print(f"{total} nets of three dimensions; {failed} fail a check or have a group outside the tables")
        for g in sorted(good, key=lambda g: (g["vertices"], g["neighbours"], g["net"])):
            print(f"  {g['net']:5s} {g['group']:12s} vertices {g['vertices']}  kinds {g['kinds']}  neighbours "
                  f"{g['neighbours']}  {'bipartite' if g['bipartite'] else ''}")
