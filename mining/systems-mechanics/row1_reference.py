"""Row 1, comparisons apart from the chain's script. Run time: about 5 s. Output: results_row1_reference.json.

(d) thermal expectation value, weight exp(-H/T), H the energy of the ring at unit mass and spring constant, the rigid turn held
    fixed: <u_0 u_j> by Gaussian integration (inverse of the potential on the moving modes, numpy) against L(2, chi):
    sum over the moving modes a of conj(chi)(a)/omega_a^2 = (N^2 / 2 pi^2) L(2, conj chi), chi even modulo a prime N.
(e) where N^2 sits: N = product over the primes p of the number of modes that Frobenius at p, repeated, carries to the rigid turn.
"""
import json
import numpy as np, sympy as sp, mpmath as mp
mp.mp.dps = 25
R = {}
good = tried = 0
for N in range(2, 61):
    V = 2 * np.eye(N) - np.roll(np.eye(N), 1, 0) - np.roll(np.eye(N), -1, 0)
    C = np.linalg.pinv(V)
    tried += 1; good += abs(C[0, 0] - (N * N - 1) / (12 * N)) < 1e-9 * N
R["mean_square"] = [good, tried]
print("<u_0^2>/T = (N^2-1)/(12 N): %d of %d rings" % (good, tried))
good = tried = 0; worst = 99
for N in (5, 7, 11, 13, 17, 19, 23):
    V = 2 * np.eye(N) - np.roll(np.eye(N), 1, 0) - np.roll(np.eye(N), -1, 0)
    C = np.linalg.pinv(V)[0]
    g = int(sp.primitive_root(N))
    lam = np.fft.fft(C).real                               # 1/omega_a^2 from the measured correlations
    for j in range(2, N - 1, 2):
        chi = [mp.mpf(0)] * N
        for e in range(N - 1): chi[pow(g, e, N)] = mp.expj(-2 * mp.pi * j * e / (N - 1))
        lhs = mp.fsum(chi[a] * mp.mpf(float(lam[a])) for a in range(1, N))
        rhs = N**2 / (2 * mp.pi**2) * mp.dirichlet(2, chi)
        tried += 1; err = abs(lhs - rhs) / abs(rhs); good += err < 1e-11; worst = min(worst, float(-mp.log10(err)))
R["correlations_L2"] = [good, tried, worst]
print("thermal correlations give L(2, chi): %d of %d even characters, at least %.1f digits (double precision)" % (good, tried, worst))
good = tried = 0
for N in range(2, 201):
    prod = 1
    for p in sp.primefactors(N):
        cnt = 0
        for k in range(N):
            m = k
            for _ in range(10): m = m * p % N
            cnt += m == 0
        prod *= cnt
    tried += 1; good += prod == N
R["modes_carried_to_rigid_turn"] = [good, tried]
print("N = product over p | N of the number of modes carried to the rigid turn: %d of %d" % (good, tried))
json.dump(R, open("results_row1_reference.json", "w"), indent=1, default=float)
