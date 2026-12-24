"""The readings A, B, C of PREDICTIONS.md against published continuum lattice data. Run time 1 s.
Sources: 4D SU(N) arXiv:2106.00364 (Tables 14, 34, 35); 3D SU(N) arXiv:1609.03873 (Tables B2 to B9, masses as collected in arXiv:2004.11063, Table I);
4D Sp(N) arXiv:2004.11063 (Table I); 3D SO(N) arXiv:1701.06941 (Tables 28, 29). Masses are M(0++)/sqrt(sigma)."""
import numpy as np
SU = lambda N: (N, (N*N-1)/(2*N), N*N-1); SO = lambda N: (N-2, (N-1)/2, N*(N-1)//2); Sp = lambda m: (m/2+1, (m+1)/4, m*(m+1)//2)   # C(adjoint), C(fundamental), dimension
D4 = {('SU', n): v for n, v in {2: (3.781, .023), 3: (3.405, .021), 4: (3.271, .027), 5: (3.156, .031), 6: (3.102, .032), 8: (3.099, .026), 10: (3.102, .037), 12: (3.151, .033)}.items()}
D4sp = {('Sp', 4): (3.729, .089), ('Sp', 6): (3.430, .075), ('Sp', 8): (3.308, .098)}
D3 = {('SU', n): v for n, v in {2: (4.7369, .0055), 3: (4.3683, .0073), 4: (4.242, .009), 6: (4.164, .008), 8: (4.144, .010), 12: (4.140, .009), 16: (4.129, .011)}.items()}
D3so = {('SO', n): v for n, v in {3: (3.132, .034), 4: (3.343, .023), 5: (3.545, .017), 6: (3.656, .013), 7: (3.737, .010), 8: (3.788, .014), 12: (3.878, .024), 16: (3.973, .015)}.items()}
G = {'SU': SU, 'SO': SO, 'Sp': Sp}
def shape(kind, g):
    a, f, d = G[g[0]](g[1])
    return {'A: least D^2': np.sqrt(a*d/24/f), 'B: next label': np.sqrt(a/f), 'same for all G': 1.0}[kind]
def test(name, data):
    print('\n'+name); y = np.array([v[0] for v in data.values()]); e = np.array([v[1] for v in data.values()])
    for kind in ('A: least D^2', 'B: next label', 'same for all G'):
        s = np.array([shape(kind, g) for g in data]); c = (y*s/e**2).sum()/(s*s/e**2).sum(); r = y/(c*s)-1
        print(f'  {kind:15s} constant {c:.4f} (squared {c*c:.3f})  largest miss {100*abs(r).max():6.2f} %  rms {100*np.sqrt((r**2).mean()):6.2f} %  chi^2 {(((y-c*s)/e)**2).sum():9.1f} for {len(y)-1}')
        if kind[0] == 'B': print('     misses in %:', {g[0]+'(%d)' % g[1]: round(100*x, 1) for g, x in zip(data, r)})
if __name__ == '__main__':
    test('4D, SU(2) to SU(12)', D4); test('4D, SU(N) and Sp(N)', {**D4, **D4sp}); test('3D, SU(2) to SU(16)', D3); test('3D, SO(3) to SO(16)', D3so); test('3D, SU(N) and SO(N)', {**D3, **D3so})
    print('\nC: k = 2 strings in 4D, sigma_2/sigma_1; Casimir 2(N - 2)/(N - 1), sine 2 cos(pi/N), free 2')
    K = {4: (1.381, .014), 5: (1.551, .011), 6: (1.654, .013), 8: (1.794, .028), 10: (1.796, .029), 12: (1.857, .029)}
    for n, (v, s) in K.items(): c = 2*(n-2)/(n-1); q = 2*np.cos(np.pi/n); print(f'  SU({n}) {v} +- {s}  W {c:.3f} ({100*(v/c-1):+.1f} %, {(v-c)/s:+.1f} errors)  sine {q:.3f} ({(v-q)/s:+.1f} errors)')
    print('\n3D strings by label, sqrt(sigma_label/sigma_1) from Table B2 against sqrt(C(label)/C(fundamental)); added after A, B, C were scored')
    rho = {'adjoint': lambda N: 2*N*N/(N*N-1), '2A': lambda N: 2*(N-2)/(N-1), '2S': lambda N: 2*(N+2)/(N+1), '3A': lambda N: 3*(N-3)/(N-1), '4A': lambda N: 4*(N-4)/(N-1)}
    T = {'adjoint': {2: 1.497, 4: 1.4617, 6: 1.4297, 8: 1.4389, 12: 1.4311, 16: 1.4178}, '2A': {4: 1.1649, 6: 1.2753, 8: 1.3234, 12: 1.3626, 16: 1.3771}, '2S': {4: 1.5377, 6: 1.4961, 8: 1.4971, 12: 1.4921, 16: 1.4590},
         '3A': {6: 1.3573, 8: 1.4875, 12: 1.5920, 16: 1.6356}, '4A': {8: 1.5424, 12: 1.7385, 16: 1.8210}}
    m = [];
    for k, d in T.items(): z = {n: round(100*(v/np.sqrt(rho[k](n))-1), 1) for n, v in d.items()}; m += list(z.values()); print(f'  {k:8s} misses in % by N: {z}')
    print('  within 2.1 %:', sum(abs(x) <= 2.1 for x in m), 'of', len(m), ' largest', max(m, key=abs))
