"""Integer relations for alpha1 (90 digits from roots140.out) at 80 digits, coefficients up to 10^6. Run time seconds."""
import mpmath as mp
mp.mp.dps = 85
a = mp.mpf('0.585663558389558605914250614690832010633095527420110514358935363316226564607825701497094709862312')
G = mp.gamma(mp.mpf(1)/3)**3 / mp.pi; pi = mp.pi; s3 = mp.sqrt(3)
for name, x in (('alpha', a), ('alpha^2', a**2), ('log alpha', mp.log(a))):
    r = mp.pslq([x, 1, pi, s3, pi * s3, mp.log(2), mp.log(3), G, G**2, 1/G], maxcoeff=10**6, maxsteps=10**6)
    print(name, 'basis {1, pi, sqrt3, pi sqrt3, log2, log3, G, G^2, 1/G}, G = Gamma(1/3)^3/pi:', r)
    print('  algebraic of degree <= 8:', mp.findpoly(x, 8, maxcoeff=10**6))
