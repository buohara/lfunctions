"""The first-order derivative on the field of the charges and of the flow, on one character. Run time: about 2 s.

Charges: the field is the vector E with nabla E = 4 pi rho (nabla.E = 4 pi rho, nabla^E = 0). On the character
exp(2 pi i k.x), nabla acts as 2 pi i k, so E_k = (4 pi rho_k / 2 pi i) k^-1, with k^-1 = k / k^2 the inverse of the
vector in the geometric product. Checked with the `clifford` package, for random whole k and quaternions q:
 (1) k k^-1 = 1, and k^-1 k^-1 = 1/k^2 is a scalar: the energy per character, the scalar part of E_k E_k^dagger,
     is the scalar Coulomb term 1/k^2, the same number the scalar nabla^2 gives;
 (2) under k -> q k q~ (q an even multivector with whole coefficients and norm p), k^-1 -> q k^-1 q~ / p^2:
     the field of the shell p^2 m is the rotated field of the shell m, scaled;
 (3) slow flow: u_k is proportional to k^-1 (k ^ f) / k^2, the rejection of the force f from k, a geometric product,
     and its average over the 48 symmetries of the cube is (2/3) f / k^2.
"""
import itertools, json, os, random
import numpy as np
from clifford import Cl

layout, blades = Cl(3)
e1, e2, e3 = blades["e1"], blades["e2"], blades["e3"]
I = e1 * e2 * e3
random.seed(1)
out = {}


def small(x):
    return float(np.max(np.abs(x.value))) < 1e-9


def vec(a):
    return a[0] * e1 + a[1] * e2 + a[2] * e3


ok1 = ok2 = ok3 = 0
T = 200
for _ in range(T):
    k = vec([random.randint(-9, 9) for _ in range(3)])
    while abs(float((k * k)[()])) < 1e-9:
        k = vec([random.randint(-9, 9) for _ in range(3)])
    ki = k / float((k * k)[()])
    ok1 += small(k * ki - 1) and small((ki * ki)(0) - ki * ki)
    # q = a + I (b e1 + c e2 + d e3): an even multivector, a whole quaternion
    a = [random.randint(-5, 5) for _ in range(4)]
    q = a[0] + I * vec(a[1:])
    p = float((q * ~q)[()])
    if p == 0:
        continue
    k2 = q * k * ~q
    k2i = k2 / float((k2 * k2)[()])
    ok2 += small(k2i - q * ki * ~q / p ** 2)
    f = vec([random.randint(-9, 9) for _ in range(3)])
    rej = ki * (k ^ f)
    kk = float((k * k)[()])
    fk = float((k | f)[()])
    ok3 += small(rej - (f - k * fk / kk))
out["(1) k k^-1 = 1 and (k^-1)^2 = 1/k^2 scalar"] = f"{ok1} of {T}"
out["(2) (q k q~)^-1 = q k^-1 q~ / p^2"] = f"{ok2} of {T}"
out["(3) k^-1 (k ^ f) = f - k (k.f)/k^2"] = f"{ok3} of {T}"
# average of the rejection over the cube group: the projector 1 - k k^T averaged gives (2/3) 1
k = np.array([1.0, 2.0, 3.0])
k /= np.linalg.norm(k)
acc = np.zeros((3, 3))
G = [np.diag(s) @ np.eye(3)[list(pm)] for pm in itertools.permutations(range(3)) for s in itertools.product([1, -1], repeat=3)]
for g in G:
    kg = g @ k
    acc += np.eye(3) - np.outer(kg, kg)
out["(3) cube-average of the rejection, as a multiple of f"] = np.round(acc / len(G), 12).tolist()
for kk_, v in out.items():
    print(kk_, ":", v)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "first_order.json"), "w"), indent=1)
