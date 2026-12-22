"""A triplet of fermions around a loop: the ways two unit steps of SU(3) fail to commute.

A fermion's full step along mu is S_mu = e_mu T_mu, the unit vector times the step with its group element. The vectors
anticommute, and T_mu T_nu = F T_nu T_mu, so S_mu S_nu = -F S_nu S_mu. F turns the three copies by three angles that sum
to zero. Here T_mu, T_nu run over the unit rotors of determinant 1 (constant on the mesh) and the pairs are sorted by the
three turns of F.

Run:  python3 triplet_loops.py        (seconds)
"""
import itertools, collections
import numpy as np

def units(roots):
    """monomial 3 x 3 arrays with entries among the given roots of 1, determinant 1"""
    out = []
    for perm in itertools.permutations(range(3)):
        for ph in itertools.product(roots, repeat=3):
            M = np.zeros((3, 3), dtype=complex)
            for r in range(3):
                M[r, perm[r]] = ph[r]
            if abs(np.linalg.det(M) - 1) < 1e-9:
                out.append(M)
    return out

def name(F):
    ev = np.linalg.eigvals(F)
    ang = sorted(int(round(np.angle(e) / (2 * np.pi) * 12)) % 12 for e in ev)      # in twelfths of a turn
    return tuple(ang)

for label, roots in (("Z[i] units (4th roots)", [1, 1j, -1, -1j]), ("Eisenstein units (6th roots)", [np.exp(2j * np.pi * k / 6) for k in range(6)])):
    U = units(roots)
    inv = [u.conj().T for u in U]
    tally = collections.Counter()
    for a, A in enumerate(U):
        for b, B in enumerate(U):
            tally[name(A @ B @ inv[a] @ inv[b])] += 1
    print(label, "of determinant 1:", len(U), " pairs:", len(U) ** 2)
    for k, v in sorted(tally.items(), key=lambda t: -t[1]):
        print("   turns of the three copies (twelfths of a full turn):", k, " pairs:", v)
