"""Two steps a, b whose closed word a b a^-1 b^-1 is a fixed number c = e(1/N): the gap as the angle of c.

The characters of this system have dimension 1 where c acts as 1, and dimension N where c has order N. In the
character of dimension N, a is the clock (the diagonal of the powers of c) and b is the shift. The operator
a + 1/a + b + 1/b has the top level 4 in a character of dimension 1 (a = b = 1). In the character of dimension N
the top level stops short of 4, and the shortfall is compared with phi - phi^2/8, phi = 2 pi/N being the angle of c
(the lowest level of the scalar in a uniform gear, su3_stencil.py).

Check of the equation: the closed word of the clock and the shift is the number c times the identity, for each N.
By hand at N = 3 the levels are the roots of E^3 - 6E - 4, which are -2 and 1 +- sqrt 3.
"""
import json
import math

import numpy as np

OUT = []
for N in (3, 5, 7, 11, 23, 47, 101):
    w = np.exp(2j * np.pi / N)
    a = np.diag(w ** np.arange(N))
    b = np.roll(np.eye(N), 1, axis=0)
    c = a @ b @ np.linalg.inv(a) @ np.linalg.inv(b)
    assert np.allclose(c, c[0, 0] * np.eye(N))
    top = float(np.linalg.eigvalsh(a + a.conj().T + b + b.T).max())
    phi = 2 * math.pi / N
    OUT.append({"N": N, "closed_word": [float(c[0, 0].real), float(c[0, 0].imag)], "top_level": top,
                "shortfall": 4 - top, "angle": phi, "angle_minus_angle2_over_8": phi - phi * phi / 8})
    print(N, "top %.5f  shortfall %.5f  angle %.5f  angle - angle^2/8 %.5f" % (top, 4 - top, phi, phi - phi * phi / 8))
with open(__file__.replace(".py", ".json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
