"""CHECK ONLY (standard calculation, not a step of the chain): linear spin-wave theory with Holstein-Primakoff
bosons and Colpa's paraunitary diagonalisation on an L x L torus, XXZ exchange J = diag(1,1,Delta), S = 1.
Compares the multiset of frequencies with the rule w^2 = eigenvalues of Q_n Q_u (board 86 for kagome).
Triangular 120 deg is run first to calibrate the checker. ~20 s."""
import numpy as np
L = 6

def lswt(sites, bonds, spins, Dl, S=1.0):
    N = len(sites); J = np.diag([1, 1, Dl])
    u = []; v = []
    for th in spins:                      # spin in the xy plane at angle th; local frame (e1, e2, e3 = spin)
        e3 = np.array([np.cos(th), np.sin(th), 0.]); e1 = np.array([0, 0, 1.]); e2 = np.cross(e3, e1)
        u.append(e1 + 1j*e2); v.append(e3)
    A = np.zeros((N, N), complex); B = np.zeros((N, N), complex)
    for i, j in bonds:
        A[i, j] += S/2*u[i] @ J @ u[j].conj(); A[j, i] += S/2*u[j] @ J @ u[i].conj()
        A[i, i] -= S*v[i] @ J @ v[j]; A[j, j] -= S*v[i] @ J @ v[j]
        B[i, j] += S/2*u[i] @ J @ u[j]; B[j, i] += S/2*u[i] @ J @ u[j]
    H = np.block([[A, B], [B.conj(), A.conj()]]); eta = np.diag([1]*N + [-1]*N)
    ev = np.linalg.eigvals(eta @ H)
    return np.sort(np.abs(ev.real))[::2] if True else None   # +- pairs: take one of each

def tri(Dl):
    idx = lambda a, b: (a % L)*L + (b % L)
    bonds = []; spins = []
    for a in range(L):
        for b in range(L):
            spins.append(2*np.pi/3*((a - b) % 3))      # x carries R, y carries R^2 (= R^-1)
            for da, db in ((1, 0), (0, 1), (1, -1)):
                bonds.append((idx(a, b), idx(a + da, b + db)))
    w = lswt(range(L*L), bonds, spins, Dl)
    pred = []
    for m in range(L):
        for n in range(L):
            x, y = np.exp(2j*np.pi*m/L), np.exp(2j*np.pi*n/L); P = abs(1 + x + y)**2
            pred.append(np.sqrt(max((Dl*P + 3*(1 - Dl))*(9 - P)/2, 0)))
    return w, np.sort(pred)

def kag(Dl):
    idx = lambda a, b, s: ((a % L)*L + (b % L))*3 + s
    bonds = []; spins = []
    for a in range(L):
        for b in range(L):
            spins += [0, 2*np.pi/3, 4*np.pi/3]
            bonds += [(idx(a, b, 0), idx(a, b, 1)), (idx(a, b, 0), idx(a, b, 2)), (idx(a, b, 1), idx(a, b, 2))]   # up
            bonds += [(idx(a, b, 0), idx(a - 1, b, 1)), (idx(a, b, 0), idx(a, b - 1, 2)), (idx(a - 1, b, 1), idx(a, b - 1, 2))]  # down
    w = lswt(range(3*L*L), bonds, spins, Dl)
    pred = []
    for m in range(L):
        for n in range(L):
            x, y = np.exp(2j*np.pi*m/L), np.exp(2j*np.pi*n/L); P = abs(1 + x + y)**2
            c = np.poly1d([1, -(6*(1 - Dl))]) * np.poly1d([1, -(6 + 3*Dl - Dl*P), ((2 + Dl)**2 - Dl**2*P)*(9 - P)/4])
            pred += [np.sqrt(max(r.real, 0)) for r in c.roots]
    return w, np.sort(pred)

for name, f in (('triangular', tri), ('kagome', kag)):
    for Dl in (1.0, 0.5, 0.0, 0.3):
        w, p = f(Dl)
        print(f'{name:10s} Delta={Dl}: modes {len(w)}, max |w_LSWT - w_rule| = {np.max(np.abs(w - p)):.2e}')
