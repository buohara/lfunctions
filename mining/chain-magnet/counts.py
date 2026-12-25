"""Counts modulo p. (1) Kagome Delta = 1 (board 86): N(p) = #{(x,y,w) in F_p*^2 x F_p : det(w^2 - Q_n Q_u) = 0},
with Q_n Q_u built as the 3 x 3 matrix of the rule (not from its factorisation). Predicted:
N(p) - 2(p-1)^2 + #{P = 9} = sum chi(2(9-P)) = (2/p) a_p(24.3.h.a) + (2/p) p + 2p.
(2) Triangular in the normalisation of W, w^2 = P(9-P)/2: sum chi(P(9-P)/2) against (6/p) a_p(8.3.d.a) - (-2/p) p + 2p + 6(-2/p).
a_p of 24.3.h.a from its CM formula (w-kitaev), of 8.3.d.a from its eta product. ~30 s."""
import numpy as np, cypari
from sympy import primerange
pari = cypari.pari
pari.set_series_precision(300)
co = pari('Vec(eta(q)^2*eta(q^2)*eta(q^4)*eta(q^8)^2/q+O(q^300))'); c8 = [0] + [int(t) for t in co]
def leg(a, p): a %= p; return 0 if a == 0 else (1 if pow(a, (p - 1)//2, p) == 1 else -1)
def a24(p):
    for x in range(0, int(p**.5) + 1):
        for y in range(0, int(p**.5) + 1):
            if x*x + 6*y*y == p: return 2*(x*x - 6*y*y)
            if 2*x*x + 3*y*y == p: return -2*(2*x*x - 3*y*y)
    return 0
okk = okt = 0; tried = 0
for p in primerange(5, 110):
    tried += 1
    inv = np.array([0] + [pow(a, -1, p) for a in range(1, p)])
    xs = np.arange(1, p); X, Y = [g.ravel() for g in np.meshgrid(xs, xs)]
    Xi, Yi = inv[X], inv[Y]
    # kagome forms on (A, B, C): up corners (1,1,1), down (1,x,y); turns (1,R,R^2); Delta = 1
    # Q_n = N, Q_u = 3 - N/2, N = v_up v_up^* + v_dn v_dn^*, v_dn = (1, x, y), conj = inverse
    one = np.ones_like(X); vd = [one, X, Y]; vdc = [one, Xi, Yi]
    Nm = [[(1 + vd[i]*vdc[j]) % p for j in range(3)] for i in range(3)]
    h = inv[2]
    Qu = [[((3 if i == j else 0) - h*Nm[i][j]) % p for j in range(3)] for i in range(3)]
    M = [[sum(Nm[i][k]*Qu[k][j] for k in range(3)) % p for j in range(3)] for i in range(3)]
    N = 0
    for w in range(p):
        s = w*w % p
        A = [[((s if i == j else 0) - M[i][j]) % p for j in range(3)] for i in range(3)]
        det = (A[0][0]*((A[1][1]*A[2][2] - A[1][2]*A[2][1]) % p) - A[0][1]*((A[1][0]*A[2][2] - A[1][2]*A[2][0]) % p)
               + A[0][2]*((A[1][0]*A[2][1] - A[1][1]*A[2][0]) % p)) % p
        N += int(np.sum(det == 0))
    P = (1 + X + Y)*(1 + Xi + Yi) % p
    T = N - 2*(p - 1)**2 + int(np.sum((9 - P) % p == 0))
    predk = leg(2, p)*a24(p) + leg(2, p)*p + 2*p
    chi = np.array([0] + [leg(a, p) for a in range(1, p)])
    St = int(chi[P*(9 - P)*h % p].sum()); predt = leg(6, p)*c8[p] - leg(-2, p)*p + 2*p + 6*leg(-2, p)
    okk += T == predk; okt += St == predt
    print(p, 'kagome T =', T, 'pred', predk, '| triangular sum chi(P(9-P)/2) =', St, 'pred', predt)
print(f'kagome Delta=1: {okk} of {tried} primes; triangular normalised by W: {okt} of {tried}')
