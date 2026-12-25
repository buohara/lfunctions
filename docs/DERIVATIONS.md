# Derivations of the Computed Systems

Each computed system of the [README](../README.md) is derived here from the commutators of its group G and the number d of directions. One program does it for all of them. It reads the commutators and d, and it writes out the letters, I, D, D² and D⁻¹.

```sh
python3 experiments/mesh_lfunction/derive.py                                 # every group; under a second
python3 experiments/mesh_lfunction/derive.py graphene                        # one group
python3 experiments/mesh_lfunction/derive.py --write docs/DERIVATIONS.md     # writes the blocks of section 3 again
```

The commutators are in [groups.txt](../experiments/mesh_lfunction/groups.txt), and a new system is a few lines in the same form. The program works in fractions. It multiplies out every equation for D² and D⁻¹ before it prints it, and it gives the reason when the commutators contradict each other or do not fix the letters.

The blocks in section 3 are the output of the program. The text under a block takes a number out of D⁻¹. A second script, which shares no code with the first, derives D and D² again and compares every number with a separate sum. The marks at the right of a line, such as 5.4, name its checks.

```sh
python3 experiments/mesh_lfunction/derivations.py        # every check; a few seconds
python3 experiments/mesh_lfunction/derivations.py 6      # system 6 only
python3 experiments/mesh_lfunction/derivations.py break  # one ingredient changed in each copy; every copy has to fail
```

## 1. The Language

| Object | Meaning |
|---|---|
| G | Translations x, y, … or small motions X, Y, …, and turns r, with their commutators. With d, this is the only input. |
| gh − hg | The commutator. It is 0 when g and h commute. |
| eᵢ | One letter for each of d elements. The numbers eᵢeⱼ + eⱼeᵢ = 2 eᵢ·eⱼ are not chosen. G fixes them, up to one scale. |
| e∧, e· | The two halves of multiplication by e, e = e∧ + e·. They satisfy eᵢ∧eⱼ∧ = −eⱼ∧eᵢ∧, eᵢ·eⱼ· = −eⱼ·eᵢ· and eᵢ·eⱼ∧ + eⱼ∧eᵢ· = the number eᵢ·eⱼ. |
| I | The product of the letters, e₁∧e₂∧…. |
| ⟨a⟩ | The coefficient of the element 1 in a. |
| J | A number with J² = −1. On a state where x and x⁻¹ differ, it is (x − x⁻¹) divided by its size. |

**The derivative.** It is the difference between the elements xᵢ and 1:

```
D = Σ eᵢ∧(xᵢ − 1) + eᵢ·(1 − xᵢ⁻¹)          and for small motions, x = 1 + X,   D = Σ eᵢXᵢ
```

**The condition.** G keeps the number part of D²: r D² = D² r for every turn r. When G has no turns besides its own motions, these take their place.

**The assumption.** Every element of G keeps lengths, so the reverse of x is x⁻¹, and the reverse of a small motion X is −X.

## 2. The Rules

**D².** Multiplying out D times D with the products of e∧ and e· gives, in every group,

```
D² = − Σ (eᵢ·eⱼ)(1 − xⱼ⁻¹)(1 − xᵢ)                                             over all i, j
     + Σ [ eᵢ∧eⱼ∧ (xᵢxⱼ − xⱼxᵢ) + eᵢ·eⱼ· (xᵢ⁻¹xⱼ⁻¹ − xⱼ⁻¹xᵢ⁻¹) ]              over i < j
     − Σ eᵢ∧eⱼ· (xᵢxⱼ⁻¹ − xⱼ⁻¹xᵢ)                                              over i ≠ j       R4

D² = Σ (eᵢ·eⱼ) XᵢXⱼ + Σ eᵢ∧eⱼ (XᵢXⱼ − XⱼXᵢ)                                   small motions    R6
```

The first sum is the number part. Everything else is a letter times a commutator, so D² is a number on every character when G commutes.

**The letters.** The turns carry one element x to a set of elements, its neighbours. G keeps the number part only when every neighbour has the same coefficient in it and every other element has the coefficient 0. These are linear equations for the numbers eᵢ·eⱼ.

**The inverse.** D commutes with D², so an equation for D² with coefficients a, b that commute with G gives D⁻¹:

```
D² holds no letter            D⁻¹ = D/D²
D² = ID − C                   D(I − D) = C            D⁻¹ = (I − D)/C
D⁴ + aD² + b = 0              D · D(D² + a) = −b      D⁻¹ = −D(D² + a)/b
```

A state with Dψ = 0 is a residue, and D⁻¹ is taken on the other states.

**The inverse in space.** The places sᵢ satisfy Xᵢsⱼ − sⱼXᵢ = 1 for i = j, and 0 otherwise. Let v = Σ sᵢeⁱ with eⁱ·eⱼ = 1 for i = j, and 0 otherwise. Then

```
D|v|² − |v|²D = 2v,   so D acts on |v|ᵏ as k v|v|ᵏ⁻²                          R7
D(v|v|⁻ᵈ) = d|v|⁻ᵈ − d vv|v|⁻ᵈ⁻² = 0 away from v = 0                          R8
```

So D⁻¹ is v/|v|ᵈ, in the unit in which this is the answer to one source.

## 3. The Systems

### 1. Ring of N Masses

The block is for N = 12. The same lines hold for every N, with n/N − (N − 1)/2N in K.

<!-- derive: Ring of 12 Masses -->
```
d = 1

Commutators
  x¹² = 1

Neighbours of 1
  x and its inverse

Letters
  e₁ on x
  e₁² = 1

I
  I = e₁,   I² = 1

D
  D = e₁∧(x − 1) + e₁·(1 − x⁻¹)

D²
  D² = −e₁²(1 − x⁻¹)(1 − x)
  number part
    x + x⁻¹ − 2

D⁻¹
  D² holds no letter and commutes with G:
  D⁻¹ = D/D²,   D² = x + x⁻¹ − 2
  In closed form:
  (x − 1)(1 + x + … + x¹¹) = x¹² − 1 = 0
  P = (1 + x + … + x¹¹)/12 has (x − 1)P = 0 and DP = 0. It is the residue.
  K = Σ (n/12 − 11/24) xⁿ over n = 0, …, 11,   (x − 1)K = 1 − P
  D⁻¹ = e₁·K + e₁∧xK,   D D⁻¹ = 1 − P
```
<!-- end -->

The numbers. Let K̄ be K with x⁻¹ in place of x. Then ⟨KK̄⟩ = Σ (n/N − (N−1)/2N)² = (N² − 1)/12N. The product of −D² over the values of x other than 1 is N², because (xᴺ − 1)/(x − 1) is N at x = 1 (1.5).

Not from G: nothing.

### 2. Square Drum

<!-- derive: Square Drum -->
```
d = 2

Commutators
  XY − YX = 0
  rX − Yr = 0
  rY + Xr = 0

Letters
  e₁ on X,   e₂ on Y
  The turns keep one sum of products of two motions, up to scale. It is the number part of D²:
  X² + Y²
  e₁² = e₂² = 1
  e₁e₂ + e₂e₁ = 0

I
  I = e₁e₂,   I² = −1

D
  D = e₁X + e₂Y

D²
  D² = Σ (eᵢ·eⱼ) XᵢXⱼ + Σ eᵢ∧eⱼ (XᵢXⱼ − XⱼXᵢ), the second sum over i < j
  number part
    X² + Y²
  commutators
    every one is 0

D⁻¹
  Every commutator is 0, so D² holds no letter and commutes with G:
  D⁻¹ = D/D²,   D² = X² + Y²
```
<!-- end -->

The states. The walls a and b belong to G, with aX + Xa = 0, aY − Ya = 0, bX − Xb = 0 and bY + Yb = 0, and they act as −1. Two parallel walls give the translation by 2π, which is therefore (−1)(−1) = 1. So X = mJ and Y = nJ with whole m and n. If m = 0, the wall a changes nothing in ψ and ψ = aψ = −ψ = 0, so m and n start at 1.

```
−D² = m² + n² = (m + nI)(m − nI),   m, n = 1, 2, 3, …                        2.2
```

Not from G: that the walls act as −1.

### 3. Triangular Drum

<!-- derive: Triangular Drum -->
```
d = 2

Commutators
  XY − YX = 0
  rX − Yr = 0
  rY + Xr + Yr = 0

Letters
  e₁ on X,   e₂ on Y
  The turns keep one sum of products of two motions, up to scale. It is the number part of D²:
  X² + XY + Y²
  e₁² = e₂² = 1
  e₁e₂ + e₂e₁ = 1

I
  I = e₁∧e₂,   I² = −3/4

D
  D = e₁X + e₂Y

D²
  D² = Σ (eᵢ·eⱼ) XᵢXⱼ + Σ eᵢ∧eⱼ (XᵢXⱼ − XⱼXᵢ), the second sum over i < j
  number part
    X² + XY + Y²
  commutators
    every one is 0

D⁻¹
  Every commutator is 0, so D² holds no letter and commutes with G:
  D⁻¹ = D/D²,   D² = X² + XY + Y²
```
<!-- end -->

With e₁e₂ + e₂e₁ = 0 in place of 1, the turn does not keep D² (3.3, control).

The states. The wall X → −X, Y → X + Y keeps D² as well (3.2). As for the square, X = mJ and Y = nJ with m, n from 1.

```
−D² = m² + mn + n² = (m − nω)(m − nω²),   m, n = 1, 2, 3, …                  3.4
ω = −e₁e₂:   ω² + ω + 1 = 0
```

Not from G: that the walls act as −1.

### 4. Heat in a Ring

This is system 1 with x = x(2π/N) and N without bound, so that X = (N/2π)(x − 1) and x(2π) = 1.

<!-- derive: Heat in a Ring -->
```
d = 1

Commutators
  X alone

Letters
  e₁ on X
  Every motion commutes with one sum of products of two motions, up to scale. It is the number part of D²:
  X²
  e₁² = 1

I
  I = e₁,   I² = 1

D
  D = e₁X

D²
  number part
    X²

D⁻¹
  D² holds no letter and commutes with G:
  D⁻¹ = D/D²,   D² = X²
```
<!-- end -->

The equation (x − 1)K = 1 − P of system 1 becomes XK = 1 − P, with K = Σ (t/2π − ½) x(t) over the circle, and D⁻¹ = e₁K.

The number. The sum of 1/|x − 1|² over the N − 1 values of x other than 1 is N⟨KK̄⟩ = (N² − 1)/12. In terms of X it is

```
(2π/N)² (N² − 1)/12  →  π²/3                                                 4.1
```

Not from G: nothing.

### 5. Electron in a Square Crystal

<!-- derive: Electron in a Square Crystal -->
```
d = 2

Commutators
  xy − yx = 0
  rx − yr = 0
  ry − x⁻¹ r = 0

Neighbours of 1
  x, y, and their inverses. The turns carry them into each other.

Letters
  e₁ on x,   e₂ on y
  Coefficients in the number part of D². The neighbours have one and the same, and every other element has 0:
    x      e₁² + e₁·e₂ = 1
    y      e₁·e₂ + e₂² = 1
    xy⁻¹   −e₁·e₂ = 0
  e₁² = e₂² = 1
  e₁e₂ + e₂e₁ = 0

I
  I = e₁e₂,   I² = −1

D
  D = e₁∧(x − 1) + e₁·(1 − x⁻¹)
    + e₂∧(y − 1) + e₂·(1 − y⁻¹)

D²
  D² = −Σ (eᵢ·eⱼ)(1 − xⱼ⁻¹)(1 − xᵢ) + Σ [ eᵢ∧eⱼ∧(xᵢxⱼ − xⱼxᵢ) + eᵢ·eⱼ·(xᵢ⁻¹xⱼ⁻¹ − xⱼ⁻¹xᵢ⁻¹) ]
       − Σ eᵢ∧eⱼ·(xᵢxⱼ⁻¹ − xⱼ⁻¹xᵢ), the second sum over i < j and the third over i ≠ j
  number part
    x + x⁻¹ + y + y⁻¹ − 4
  commutators
    every one is 0

D⁻¹
  Every commutator is 0, so D² holds no letter and commutes with G:
  D⁻¹ = D/D²,   D² = x + x⁻¹ + y + y⁻¹ − 4
```
<!-- end -->

The number. Let S = x + x⁻¹ + y + y⁻¹. With the energy E, 1/(E − 4 − D²) = 1/(E − S) = 1/E + S/E² + S²/E³ + …. Write x = uv and y = uv⁻¹ with uv − vu = 0.

```
S = (u + u⁻¹)(v + v⁻¹)                                                       5.2
⟨S²ⁿ⟩ = C(2n, n)²:   1, 4, 36, 400, 4900, …                                   5.3
⟨1/(E − S)⟩ = 1/E + 4/E³ + 36/E⁵ + 400/E⁷ + …
            = 0.2540498400 at E = 5                                          5.4
```

Not from G: the energy E.

### 6. Square Crystal in Half a Unit of Field

<!-- derive: Square Crystal in Half a Unit of Field -->
```
d = 2

Commutators
  xy + yx = 0
  rx − yr = 0
  ry − x⁻¹ r = 0

Neighbours of 1
  x, y, and their inverses. The turns carry them into each other.

Letters
  e₁ on x,   e₂ on y
  Coefficients in the number part of D². The neighbours have one and the same, and every other element has 0:
    x      e₁² + e₁·e₂ = 1
    y      e₁·e₂ + e₂² = 1
    xy⁻¹   e₁·e₂ = 0
  e₁² = e₂² = 1
  e₁e₂ + e₂e₁ = 0

I
  I = e₁e₂,   I² = −1

D
  D = e₁∧(x − 1) + e₁·(1 − x⁻¹)
    + e₂∧(y − 1) + e₂·(1 − y⁻¹)

D²
  D² = −Σ (eᵢ·eⱼ)(1 − xⱼ⁻¹)(1 − xᵢ) + Σ [ eᵢ∧eⱼ∧(xᵢxⱼ − xⱼxᵢ) + eᵢ·eⱼ·(xᵢ⁻¹xⱼ⁻¹ − xⱼ⁻¹xᵢ⁻¹) ]
       − Σ eᵢ∧eⱼ·(xᵢxⱼ⁻¹ − xⱼ⁻¹xᵢ), the second sum over i < j and the third over i ≠ j
  number part
    x + x⁻¹ + y + y⁻¹ − 4
  commutators
    e₁∧e₂∧ (xy − yx)         = e₁∧e₂∧ 2xy
    e₁·e₂· (x⁻¹y⁻¹ − y⁻¹x⁻¹) = e₁·e₂· 2x⁻¹y⁻¹
    −e₁∧e₂· (xy⁻¹ − y⁻¹x)    = −e₁∧e₂· 2xy⁻¹
    −e₂∧e₁· (yx⁻¹ − x⁻¹y)    = e₂∧e₁· 2x⁻¹y

D⁻¹
  D² times D² holds nothing but D² and sums a, b that commute with G:
  D⁴ + aD² + b = 0
  a = 8
  b = −x² − x⁻² − y² − y⁻² + 8
  D · D(D² + a) = −b
  D⁻¹ = −D(D² + a)/b
```
<!-- end -->

The number. Write b = 8 − T with T = x² + x⁻² + y² + y⁻². The equation for D² gives (−D²)⁻¹ = (D² + 8)/(8 − T). Here ⟨8 + D²⟩ = 4 (6.7), and T is the S of system 5 for the translations x² and y², which commute.

```
⟨(−D²)⁻¹⟩ = 4⟨1/(8 − T)⟩ = 4(1/8 + 4/8³ + 36/8⁵ + 400/8⁷ + …)
          = 0.5365910036                                                     6.8
```

No energy is put in. (D² + 4)² = 16 − b = 8 + T is at most 12, so the least −D² is 4 − 2√3 (6.5, 6.9).

The card uses the number part alone, S − 4 with S as in system 5. Here S² = 4 + T (6.4), so ⟨1/(E − S)⟩ = E⟨1/(E² − 4 − T)⟩. At E = 3 this is 3⟨1/(5 − T)⟩ = 3 · 0.2540498400 = 0.7621495201.

Not from G: E = 3, for the number on the card.

### 7. Graphene

Three half turns h, uh, vh carry an atom to its three neighbours, and u, v are the translations.

<!-- derive: Graphene -->
```
d = 2

Commutators
  uv − vu = 0
  h² = 1
  hu − u⁻¹ h = 0
  hv − v⁻¹ h = 0
  rh − uhr = 0
  ru − vu⁻¹ r = 0
  rv − u⁻¹ r = 0

Neighbours of 1
  h, uh, vh. The turns carry them into each other.

Letters
  e₁ on h,   e₂ on uh,   e₃ on vh
  The turns carry the 3 letters into each other and keep no direction, so e₁ + e₂ + e₃ = 0.
  The product with e₁ gives 1 + 2 e₁·e₂ = 0.
  e₁² = e₂² = e₃² = 1
  e₁e₂ + e₂e₁ = e₁e₃ + e₃e₁ = e₂e₃ + e₃e₂ = −1

I
  I = e₁∧e₂,   I² = −3/4

D
  D = e₁∧(h − 1) + e₁·(1 − h)
    + e₂∧(uh − 1) + e₂·(1 − uh)
    + e₃∧(vh − 1) + e₃·(1 − vh)

D²
  D² = −Σ (eᵢ·eⱼ)(1 − xⱼ⁻¹)(1 − xᵢ) + Σ [ eᵢ∧eⱼ∧(xᵢxⱼ − xⱼxᵢ) + eᵢ·eⱼ·(xᵢ⁻¹xⱼ⁻¹ − xⱼ⁻¹xᵢ⁻¹) ]
       − Σ eᵢ∧eⱼ·(xᵢxⱼ⁻¹ − xⱼ⁻¹xᵢ), the second sum over i < j and the third over i ≠ j
  number part
    (1/2)u + (1/2)u⁻¹ + (1/2)v + (1/2)v⁻¹ + (1/2)uv⁻¹ + (1/2)u⁻¹v − 3
  commutators
    e₁∧e₂∧ (huh − uhh)    = e₁∧e₂∧ (−u + u⁻¹)
    e₁·e₂· (huh − uhh)    = e₁·e₂· (−u + u⁻¹)
    −e₁∧e₂· (huh − uhh)   = −e₁∧e₂· (−u + u⁻¹)
    −e₂∧e₁· (uhh − huh)   = −e₂∧e₁· (u − u⁻¹)
    e₁∧e₃∧ (hvh − vhh)    = e₁∧e₃∧ (−v + v⁻¹)
    e₁·e₃· (hvh − vhh)    = e₁·e₃· (−v + v⁻¹)
    −e₁∧e₃· (hvh − vhh)   = −e₁∧e₃· (−v + v⁻¹)
    −e₃∧e₁· (vhh − hvh)   = −e₃∧e₁· (v − v⁻¹)
    e₂∧e₃∧ (uhvh − vhuh)  = e₂∧e₃∧ (uv⁻¹ − u⁻¹v)
    e₂·e₃· (uhvh − vhuh)  = e₂·e₃· (uv⁻¹ − u⁻¹v)
    −e₂∧e₃· (uhvh − vhuh) = −e₂∧e₃· (uv⁻¹ − u⁻¹v)
    −e₃∧e₂· (vhuh − uhvh) = −e₃∧e₂· (−uv⁻¹ + u⁻¹v)

D⁻¹
  D² times D² holds nothing but D² and sums a, b that commute with G:
  D⁴ + aD² + b = 0
  a = −u − u⁻¹ − v − v⁻¹ − uv⁻¹ − u⁻¹v + 6
  b = −u − u⁻¹ − v − v⁻¹ + u² − uv − uv⁻¹ + u⁻² − u⁻¹v − u⁻¹v⁻¹ + v² + v⁻² − u²v⁻¹ − uv⁻² − u⁻²v − u⁻¹v² + u²v⁻²
      + u⁻²v² + 6
  D · D(D² + a) = −b
  D⁻¹ = −D(D² + a)/b
```
<!-- end -->

The factors. The two values of −D² at given u, v have the product b. With a number w that satisfies w² + w + 1 = 0, and the bar for u⁻¹, v⁻¹, w² in place of u, v, w,

```
b = f f̄ g ḡ,   f = 1 + wu + w²v,   g = 1 + w²u + wv                          7.9
```

Dψ = 0 needs f = 0 or g = 0. This happens at u = v = 1, at u = w, v = w² and at u = w², v = w. At u = v = 1 both vanish. No energy is put in.

The number. The mean of ½ ln(−D²) is a quarter of the mean of ln b, so it is the mean of ln|1 + x + y| over numbers x, y of size 1. The mean over y of ln|a + y| is the larger of ln|a| and 0, which leaves the mean of ln|1 + x| where |1 + x| > 1.

```
(√3/2π)(1 + 1/2² − 1/4² − 1/5² + 1/7² + 1/8² − …) = 0.3230659472              7.8
```

Not from G: nothing.

### 8. Vortex Lattice of a Superconductor

<!-- derive: Vortex Lattice -->
```
d = 2

Commutators
  XY − YX = Z
  XZ − ZX = 0
  YZ − ZY = 0
  rX − Yr = 0
  rY + Xr = 0
  rZ − Zr = 0

Letters
  e₁ on X,   e₂ on Y
  The turns keep one sum of products of two motions, up to scale. It is the number part of D²:
  X² + Y²
  e₁² = e₂² = 1
  e₁e₂ + e₂e₁ = 0

I
  I = e₁e₂,   I² = −1

D
  D = e₁X + e₂Y

D²
  D² = Σ (eᵢ·eⱼ) XᵢXⱼ + Σ eᵢ∧eⱼ (XᵢXⱼ − XⱼXᵢ), the second sum over i < j
  number part
    X² + Y²
  commutators
    e₁e₂ (XY − YX) = e₁e₂ Z

D⁻¹
  D commutes with D², so D⁻¹ = D/D² wherever D² is not 0.
  With [a, b] = ab − ba:
  [D², X] = −2YZ
  [D², [D², X]] = −4Z²X
  So X changes the value of D² by a root of λ² = −4Z², and the values of D² lie at equal distances.
```
<!-- end -->

The levels. Z is a number on the states. Lengths are kept, so Z = BJ, and λ = ±2B. Let a = X − JY and b = X + JY.

```
ab = X² + Y² + J(XY − YX) = X² + Y² − B
ba = X² + Y² − J(XY − YX) = X² + Y² + B
ab − ba = −2B                                                                8.2
(e₁e₂J)² = 1,   so D² = ba where e₁e₂J = 1, and D² = ab where e₁e₂J = −1     8.3
(ba)bⁿ − bⁿ(ba) = −2nB bⁿ                                                    8.4
```

Starting from aψ = 0, the values of −D² are 2nB with n = 0, 1, 2, ….

```
D⁻¹ = −D/2nB for n ≥ 1
Dψ = 0 for n = 0:   aψ = 0, the pattern
```

The number. Let Λ be a crystal whose translations commute with X and Y and act on ψ by numbers of size 1. Its cell has the area 2π/B. A wave in |ψ|² acts on ψ as such a number times x(g) = exp(sX + tY), with g = (s, t) in Λ. Write sX + tY = αa + βb, so αβ = |g|²/4.

```
exp(αa + βb) = exp(βb) exp(αa) exp(−½αβ(ba − ab)) = exp(βb) exp(αa) exp(−B|g|²/4)
```

aψ = 0 removes exp(αa), and its reverse removes exp(βb). The wave therefore has the size exp(−B|g|²/4), and the sum of the squares is

```
mean of |ψ|⁴ / (mean of |ψ|²)² = Σ exp(−B|g|²/2) over g in Λ
    quarter turn   1.1803405990
    three turns    1.1595952670                                              8.5
```

Not from G: the equation of the superconductor, which asks for the least value of this ratio, and one unit of field for each vortex.

### 9. Rock Salt

<!-- derive: Space of Three Directions -->
```
d = 3

Commutators
  X₁X₂ − X₂X₁ = 0
  X₁X₃ − X₃X₁ = 0
  X₂X₃ − X₃X₂ = 0
  rX₁ − X₂r = 0
  rX₂ + X₁r = 0
  rX₃ − X₃r = 0
  sX₁ − X₂s = 0
  sX₂ − X₃s = 0
  sX₃ − X₁s = 0
  Xᵢsⱼ − sⱼXᵢ = 1 for i = j, and 0 otherwise

Letters
  e₁ on X₁,   e₂ on X₂,   e₃ on X₃
  The turns keep one sum of products of two motions, up to scale. It is the number part of D²:
  X₁² + X₂² + X₃²
  e₁² = e₂² = e₃² = 1
  e₁e₂ + e₂e₁ = e₁e₃ + e₃e₁ = e₂e₃ + e₃e₂ = 0

I
  I = e₁e₂e₃,   I² = −1

D
  D = e₁X₁ + e₂X₂ + e₃X₃

D²
  D² = Σ (eᵢ·eⱼ) XᵢXⱼ + Σ eᵢ∧eⱼ (XᵢXⱼ − XⱼXᵢ), the second sum over i < j
  number part
    X₁² + X₂² + X₃²
  commutators
    every one is 0

D⁻¹
  Every commutator is 0, so D² holds no letter and commutes with G:
  D⁻¹ = D/D²,   D² = X₁² + X₂² + X₃²
  On functions of the places, let v = Σ sᵢeⁱ with eⁱ·eⱼ = 1 for i = j and 0 otherwise:
  |v|² = vv = s₁² + s₂² + s₃²
  Dv = 3,   D|v|² = 2v
  D(v/|v|³) = 3/|v|³ − 3vv/|v|⁵ = 0 away from v = 0
  D⁻¹ = v/|v|³, up to the number that sets the size of one source
```
<!-- end -->

The number. The translations of the crystal, g = (a, b, c) in whole numbers, act on the charges as (−1)^(a+b+c). With D⁻¹ = −D(1/|v|), the potential at one charge is the sum over G of that sign over |g|, taken over growing cubes:

```
Σ (−1)^(a+b+c)/|g| = −1.7475645946     over g ≠ 1                            9.2
```

Not from G: the charges ±1.

### 10. Caesium Chloride

D⁻¹ = v/|v|³ is that of system 9. The crystal is generated by the half translations along the four diagonals of the cube, whose own letters are in system 11:

```
vᵢvⱼ − vⱼvᵢ = 0,   v₁v₂v₃v₄ = 1                                              10.1
```

Each vᵢ changes the sign of the charge. This is allowed because (−1)⁴ = 1.

```
Σ ±1/|g| = −1.7626747731     in units of the nearest distance                10.2
```

Not from G: the charges ±1.

### 11. The Three Cubic Crystals

**Edges of the cube.**

<!-- derive: Cubic Crystal, Edges -->
```
d = 3

Commutators
  xy − yx = 0
  xz − zx = 0
  yz − zy = 0
  rx − yr = 0
  ry − x⁻¹ r = 0
  rz − zr = 0
  sx − ys = 0
  sy − zs = 0
  sz − xs = 0

Neighbours of 1
  x, y, z, and their inverses. The turns carry them into each other.

Letters
  e₁ on x,   e₂ on y,   e₃ on z
  Coefficients in the number part of D². The neighbours have one and the same, and every other element has 0:
    x      e₁² + e₁·e₂ + e₁·e₃ = 1
    y      e₁·e₂ + e₂² + e₂·e₃ = 1
    z      e₁·e₃ + e₂·e₃ + e₃² = 1
    xy⁻¹   −e₁·e₂ = 0
    xz⁻¹   −e₁·e₃ = 0
    yz⁻¹   −e₂·e₃ = 0
  e₁² = e₂² = e₃² = 1
  e₁e₂ + e₂e₁ = e₁e₃ + e₃e₁ = e₂e₃ + e₃e₂ = 0

I
  I = e₁e₂e₃,   I² = −1

D
  D = e₁∧(x − 1) + e₁·(1 − x⁻¹)
    + e₂∧(y − 1) + e₂·(1 − y⁻¹)
    + e₃∧(z − 1) + e₃·(1 − z⁻¹)

D²
  D² = −Σ (eᵢ·eⱼ)(1 − xⱼ⁻¹)(1 − xᵢ) + Σ [ eᵢ∧eⱼ∧(xᵢxⱼ − xⱼxᵢ) + eᵢ·eⱼ·(xᵢ⁻¹xⱼ⁻¹ − xⱼ⁻¹xᵢ⁻¹) ]
       − Σ eᵢ∧eⱼ·(xᵢxⱼ⁻¹ − xⱼ⁻¹xᵢ), the second sum over i < j and the third over i ≠ j
  number part
    x + x⁻¹ + y + y⁻¹ + z + z⁻¹ − 6
  commutators
    every one is 0

D⁻¹
  Every commutator is 0, so D² holds no letter and commutes with G:
  D⁻¹ = D/D²,   D² = x + x⁻¹ + y + y⁻¹ + z + z⁻¹ − 6
```
<!-- end -->

**Diagonals of the cube.** The fourth diagonal is v₄⁻¹ = v₁v₂v₃.

<!-- derive: Cubic Crystal, Diagonals of the Cube -->
```
d = 3

Commutators
  v₁v₂ − v₂v₁ = 0
  v₁v₃ − v₃v₁ = 0
  v₂v₃ − v₃v₂ = 0
  rv₁ − v₂⁻¹ r = 0
  rv₂ − v₁v₂v₃ r = 0
  rv₃ − v₁⁻¹ r = 0
  sv₁ − v₁s = 0
  sv₂ − v₃s = 0
  sv₃ − v₁⁻¹ v₂⁻¹ v₃⁻¹ s = 0

Neighbours of 1
  v₁, v₂, v₁v₂v₃, v₃, and their inverses. The turns carry them into each other.

Letters
  e₁ on v₁,   e₂ on v₁v₂,   e₃ on v₁v₂v₃
  Coefficients in the number part of D². The neighbours have one and the same, and every other element has 0:
    v₁       e₁² + e₁·e₂ + e₁·e₃ = 1/2
    v₁v₂     e₁·e₂ + e₂² + e₂·e₃ = 0
    v₁v₂v₃   e₁·e₃ + e₂·e₃ + e₃² = 1/2
    v₂       −e₁·e₂ = 1/2
    v₂v₃     −e₁·e₃ = 0
    v₃       −e₂·e₃ = 1/2
  e₁² = e₂² = e₃² = 1
  e₁e₂ + e₂e₁ = e₂e₃ + e₃e₂ = −1
  e₁e₃ + e₃e₁ = 0

I
  I = e₁∧e₂∧e₃,   I² = −1/2

D
  D = e₁∧(v₁ − 1) + e₁·(1 − v₁⁻¹)
    + e₂∧(v₁v₂ − 1) + e₂·(1 − v₁⁻¹v₂⁻¹)
    + e₃∧(v₁v₂v₃ − 1) + e₃·(1 − v₁⁻¹v₂⁻¹v₃⁻¹)

D²
  D² = −Σ (eᵢ·eⱼ)(1 − xⱼ⁻¹)(1 − xᵢ) + Σ [ eᵢ∧eⱼ∧(xᵢxⱼ − xⱼxᵢ) + eᵢ·eⱼ·(xᵢ⁻¹xⱼ⁻¹ − xⱼ⁻¹xᵢ⁻¹) ]
       − Σ eᵢ∧eⱼ·(xᵢxⱼ⁻¹ − xⱼ⁻¹xᵢ), the second sum over i < j and the third over i ≠ j
  number part
    (1/2)v₁ + (1/2)v₁⁻¹ + (1/2)v₂ + (1/2)v₂⁻¹ + (1/2)v₃ + (1/2)v₃⁻¹ + (1/2)v₁v₂v₃ + (1/2)v₁⁻¹v₂⁻¹v₃⁻¹ − 4
  commutators
    every one is 0

D⁻¹
  Every commutator is 0, so D² holds no letter and commutes with G:
  D⁻¹ = D/D²,   D² = (1/2)v₁ + (1/2)v₁⁻¹ + (1/2)v₂ + (1/2)v₂⁻¹ + (1/2)v₃ + (1/2)v₃⁻¹ + (1/2)v₁v₂v₃ + (1/2)v₁⁻¹v₂⁻¹v₃⁻¹ − 4
```
<!-- end -->

**Diagonals of the faces.** With w₁ = xy, w₂ = xz and w₃ = yz, the other three are the quotients, such as w₁w₂⁻¹ = yz⁻¹.

<!-- derive: Cubic Crystal, Diagonals of the Faces -->
```
d = 3

Commutators
  w₁w₂ − w₂w₁ = 0
  w₁w₃ − w₃w₁ = 0
  w₂w₃ − w₃w₂ = 0
  rw₁ − w₃w₂⁻¹ r = 0
  rw₂ − w₃r = 0
  rw₃ − w₃w₁⁻¹ r = 0
  sw₁ − w₃s = 0
  sw₂ − w₁s = 0
  sw₃ − w₂s = 0

Neighbours of 1
  w₁, w₂⁻¹w₃, w₃, w₁⁻¹w₂, w₁⁻¹w₃, w₂, and their inverses. The turns carry them into each other.

Letters
  e₁ on w₁,   e₂ on w₂,   e₃ on w₃
  Coefficients in the number part of D². The neighbours have one and the same, and every other element has 0:
    w₁       e₁² + e₁·e₂ + e₁·e₃ = 1/3
    w₂       e₁·e₂ + e₂² + e₂·e₃ = 1/3
    w₃       e₁·e₃ + e₂·e₃ + e₃² = 1/3
    w₁⁻¹w₂   −e₁·e₂ = 1/3
    w₁⁻¹w₃   −e₁·e₃ = 1/3
    w₂⁻¹w₃   −e₂·e₃ = 1/3
  e₁² = e₂² = e₃² = 1
  e₁e₂ + e₂e₁ = e₁e₃ + e₃e₁ = e₂e₃ + e₃e₂ = −2/3

I
  I = e₁∧e₂∧e₃,   I² = −16/27

D
  D = e₁∧(w₁ − 1) + e₁·(1 − w₁⁻¹)
    + e₂∧(w₂ − 1) + e₂·(1 − w₂⁻¹)
    + e₃∧(w₃ − 1) + e₃·(1 − w₃⁻¹)

D²
  D² = −Σ (eᵢ·eⱼ)(1 − xⱼ⁻¹)(1 − xᵢ) + Σ [ eᵢ∧eⱼ∧(xᵢxⱼ − xⱼxᵢ) + eᵢ·eⱼ·(xᵢ⁻¹xⱼ⁻¹ − xⱼ⁻¹xᵢ⁻¹) ]
       − Σ eᵢ∧eⱼ·(xᵢxⱼ⁻¹ − xⱼ⁻¹xᵢ), the second sum over i < j and the third over i ≠ j
  number part
    (1/3)w₁ + (1/3)w₁⁻¹ + (1/3)w₂ + (1/3)w₂⁻¹ + (1/3)w₃ + (1/3)w₃⁻¹ + (1/3)w₁w₂⁻¹ + (1/3)w₁w₃⁻¹ + (1/3)w₁⁻¹w₂ + (1/3)w₁⁻¹w₃
    + (1/3)w₂w₃⁻¹ + (1/3)w₂⁻¹w₃ − 4
  commutators
    every one is 0

D⁻¹
  Every commutator is 0, so D² holds no letter and commutes with G:
  D⁻¹ = D/D²,   D² = (1/3)w₁ + (1/3)w₁⁻¹ + (1/3)w₂ + (1/3)w₂⁻¹ + (1/3)w₃ + (1/3)w₃⁻¹ + (1/3)w₁w₂⁻¹ + (1/3)w₁w₃⁻¹ + (1/3)w₁⁻¹w₂
         + (1/3)w₁⁻¹w₃ + (1/3)w₂w₃⁻¹ + (1/3)w₂⁻¹w₃ − 4
```
<!-- end -->

The numbers. Let S be the sum of the n neighbours, inverses included. Then n/(n − S) = 1 + S/n + S²/n² + …, and ⟨Sᵏ⟩ is a whole number.

```
edges                    1, 0, 6,  0,  90, …      ⟨6/(6 − S)⟩   = 1.516386
diagonals of the cube    1, 0, 8,  0, 216, …      ⟨8/(8 − S)⟩   = 1.393204
diagonals of the faces   1, 0, 12, 48, 540, …     ⟨12/(12 − S)⟩ = 1.344661   11.5, 11.6
```

For the diagonals S = (u + u⁻¹)(v + v⁻¹)(w + w⁻¹), so ⟨S²ⁿ⟩ = C(2n, n)³ (11.7).

Not from G: nothing.

### 12. Checkerboard of Charges

D⁻¹ = v/|v|³ is that of system 9 (12.1). The charges are moved by the translations x, y of a plane, which commute and act as −1.

```
Σ (−1)^(a+b)/|g| = −1.6155426267     over g = xᵃyᵇ ≠ 1                       12.2
```

Not from G: the charges ±1.

### 13. Rock Salt in Four Dimensions

<!-- derive: Space of Four Directions -->
```
d = 4

Commutators
  X₁X₂ − X₂X₁ = 0
  X₁X₃ − X₃X₁ = 0
  X₁X₄ − X₄X₁ = 0
  X₂X₃ − X₃X₂ = 0
  X₂X₄ − X₄X₂ = 0
  X₃X₄ − X₄X₃ = 0
  rX₁ − X₂r = 0
  rX₂ + X₁r = 0
  rX₃ − X₃r = 0
  rX₄ − X₄r = 0
  sX₁ − X₂s = 0
  sX₂ − X₃s = 0
  sX₃ − X₄s = 0
  sX₄ − X₁s = 0
  Xᵢsⱼ − sⱼXᵢ = 1 for i = j, and 0 otherwise

Letters
  e₁ on X₁,   e₂ on X₂,   e₃ on X₃,   e₄ on X₄
  The turns keep one sum of products of two motions, up to scale. It is the number part of D²:
  X₁² + X₂² + X₃² + X₄²
  e₁² = e₂² = e₃² = e₄² = 1
  every eᵢeⱼ + eⱼeᵢ = 0

I
  I = e₁e₂e₃e₄,   I² = 1

D
  D = e₁X₁ + e₂X₂ + e₃X₃ + e₄X₄

D²
  D² = Σ (eᵢ·eⱼ) XᵢXⱼ + Σ eᵢ∧eⱼ (XᵢXⱼ − XⱼXᵢ), the second sum over i < j
  number part
    X₁² + X₂² + X₃² + X₄²
  commutators
    every one is 0

D⁻¹
  Every commutator is 0, so D² holds no letter and commutes with G:
  D⁻¹ = D/D²,   D² = X₁² + X₂² + X₃² + X₄²
  On functions of the places, let v = Σ sᵢeⁱ with eⁱ·eⱼ = 1 for i = j and 0 otherwise:
  |v|² = vv = s₁² + s₂² + s₃² + s₄²
  Dv = 4,   D|v|² = 2v
  D(v/|v|⁴) = 4/|v|⁴ − 4vv/|v|⁶ = 0 away from v = 0
  D⁻¹ = v/|v|⁴, up to the number that sets the size of one source
```
<!-- end -->

The number, with D⁻¹ = −½D(1/|v|²):

```
Σ (−1)^(a+b+c+f)/|g|² = −2.7725887222     over g ≠ 1                         13.2
```

Not from G: the charges ±1.

### 14. Grids of Resistors

The square is the group of system 5 (14.1). The triangle has a third of a turn.

<!-- derive: Triangular Grid -->
```
d = 2

Commutators
  xy − yx = 0
  rx − yr = 0
  ry − x⁻¹ y⁻¹ r = 0

Neighbours of 1
  x, y, xy, and their inverses. The turns carry them into each other.

Letters
  e₁ on x,   e₂ on xy
  Coefficients in the number part of D². The neighbours have one and the same, and every other element has 0:
    x    e₁² + e₁·e₂ = 1/2
    xy   e₁·e₂ + e₂² = 1/2
    y    −e₁·e₂ = 1/2
  e₁² = e₂² = 1
  e₁e₂ + e₂e₁ = −1

I
  I = e₁∧e₂,   I² = −3/4

D
  D = e₁∧(x − 1) + e₁·(1 − x⁻¹)
    + e₂∧(xy − 1) + e₂·(1 − x⁻¹y⁻¹)

D²
  D² = −Σ (eᵢ·eⱼ)(1 − xⱼ⁻¹)(1 − xᵢ) + Σ [ eᵢ∧eⱼ∧(xᵢxⱼ − xⱼxᵢ) + eᵢ·eⱼ·(xᵢ⁻¹xⱼ⁻¹ − xⱼ⁻¹xᵢ⁻¹) ]
       − Σ eᵢ∧eⱼ·(xᵢxⱼ⁻¹ − xⱼ⁻¹xᵢ), the second sum over i < j and the third over i ≠ j
  number part
    (1/2)x + (1/2)x⁻¹ + (1/2)y + (1/2)y⁻¹ + (1/2)xy + (1/2)x⁻¹y⁻¹ − 3
  commutators
    every one is 0

D⁻¹
  Every commutator is 0, so D² holds no letter and commutes with G:
  D⁻¹ = D/D²,   D² = (1/2)x + (1/2)x⁻¹ + (1/2)y + (1/2)y⁻¹ + (1/2)xy + (1/2)x⁻¹y⁻¹ − 3
```
<!-- end -->

The letters on x and y instead give the neighbours x, y and xy⁻¹, which the turn does not carry into each other (14.3, control).

The resistance to g is R(g) = ⟨(2 − g − g⁻¹)/(n − S)⟩, with n = 4 or 6. This is (2 − g − g⁻¹) times (−D²)⁻¹, up to the scale of D².

```
square     R(x) + R(y) = ⟨(4 − S)/(4 − S)⟩ = 1,  R(x) = R(y):       R(x) = 1/2     14.6
triangle   R(x) + R(y) + R(xy) = 1, all three equal:                R(x) = 1/3     14.8
triangle   Σ over the six neighbours u of R(xu) − R(x) is 0:
           R(1) + 2R(x) + 2R(xy⁻¹) + R(x²) = 6R(x)                                  
```

With x = uv, y = uv⁻¹, p = u + u⁻¹ and q = v + v⁻¹, the two that are left are means over one number u of size 1:

```
square     R(xy)   = ⟨(4 − p²)/(4 − pq)⟩ = mean of ½√(4 − p²) = 2/π                14.7
triangle   6 − S = 8 − p² − pq,   2 − xy⁻¹ − x⁻¹y = 4 − q²                         14.4
           (8 − p²)² − 4p² = (16 − p²)(4 − p²)                                     14.5
           R(xy⁻¹) = mean of (8 − p² − √((16 − p²)(4 − p²)))/p² = 2√3/π − 2/3      14.9
           R(x²)   = 4R(x) − 2R(xy⁻¹) = 8/3 − 4√3/π                                14.10
```

Not from G: nothing.

### 15. Particle on a Ring, With a Full Turn of Value c

The block cuts the circle into 5 parts. The same lines hold for every number N of parts. The value c is a number of size 1 other than 1.

<!-- derive: Ring With a Full Turn c -->
```
d = 1

Commutators
  x⁵ = c
  xc − cx = 0

Neighbours of 1
  x and its inverse

Letters
  e₁ on x
  e₁² = 1

I
  I = e₁,   I² = 1

D
  D = e₁∧(x − 1) + e₁·(1 − x⁻¹)

D²
  D² = −e₁²(1 − x⁻¹)(1 − x)
  number part
    x + x⁻¹ − 2

D⁻¹
  D² holds no letter and commutes with G:
  D⁻¹ = D/D²,   D² = x + x⁻¹ − 2
  In closed form:
  (x − 1)(1 + x + … + x⁴) = x⁵ − 1 = c − 1
  K = (1 + x + … + x⁴)/(c − 1),   (x − 1)K = 1
  D⁻¹ = e₁·K + e₁∧xK,   D D⁻¹ = 1
```
<!-- end -->

There is no residue. The coefficients of K are one number, 1/(c − 1), at every place.

The number. The sum of 1/|x − 1|² over the N values of x is N⟨KK̄⟩ = N²/|1 − c|² (15.2). For small motions it is multiplied by (2π/N)², and N drops out: 4π²/|1 − c|².

```
c⁵ = 1:   1 + c + c² + c³ + c⁴ = 0
u = |1 − c|² = 2 − c − c⁻¹:   u² − 5u + 5 = 0,   u = ½(5 ∓ √5)               15.3
4π²/u = 28.56685134 for the smaller u                                        15.4
```

Not from G: the value c.

### 16. Slow Flow Past a Cubic Array of Spheres

D⁻¹ = v/|v|³ is that of system 9 (16.1). The flow u and the force f are vectors, with −D²u + Dp = f and D·u = 0.

One source f at v = 0:

```
D(v·f/|v|)   = f/|v| − v(v·f)/|v|³
D²(v·f/|v|)  = −2 v·f/|v|³ = −2p,   p = v·f/|v|³
u            = f/|v| − ½D(v·f/|v|) = ½(f/|v| + v(v·f)/|v|³)
D²u          = −½D(−2p) = Dp   away from v = 0
D·u          = −p + p = 0                                                    16.2
```

The mean over the turns of the cube carries v(v·f) to ⅓|v|²f (16.3), so u becomes ⅔ f/|v|.

```
Σ 1/|g| over g ≠ 1, less its mean = −2.8372974795                            16.4
```

Not from G: the condition D·u = 0, the equal forces, and the spheres.

### 17. Rotations of a Molecule

<!-- derive: Rotations -->
```
d = 3

Commutators
  X₁X₂ − X₂X₁ = X₃
  X₂X₃ − X₃X₂ = X₁
  X₃X₁ − X₁X₃ = X₂

Letters
  e₁ on X₁,   e₂ on X₂,   e₃ on X₃
  Every motion commutes with one sum of products of two motions, up to scale. It is the number part of D²:
  X₁² + X₂² + X₃²
  e₁² = e₂² = e₃² = 1
  e₁e₂ + e₂e₁ = e₁e₃ + e₃e₁ = e₂e₃ + e₃e₂ = 0

I
  I = e₁e₂e₃,   I² = −1

D
  D = e₁X₁ + e₂X₂ + e₃X₃

D²
  D² = Σ (eᵢ·eⱼ) XᵢXⱼ + Σ eᵢ∧eⱼ (XᵢXⱼ − XⱼXᵢ), the second sum over i < j
  number part
    X₁² + X₂² + X₃²
  commutators
    e₁e₂ (X₁X₂ − X₂X₁) = e₁e₂ X₃
    e₁e₃ (X₁X₃ − X₃X₁) = −e₁e₃ X₂
    e₂e₃ (X₂X₃ − X₃X₂) = e₂e₃ X₁

D⁻¹
  I commutes with every letter, and the commutators add up to ID.
  C = −X₁² − X₂² − X₃² commutes with G.
  D² = ID − C
  D(I − D) = C
  D⁻¹ = (I − D)/C
```
<!-- end -->

The levels. Let M = X₁ + JX₂.

```
X₃M − MX₃ = −JM                    so M raises JX₃ by 1
(X₁ − JX₂)M = X₁² + X₂² + JX₃                                                17.5
Mψ = 0, JX₃ψ = lψ:   0 = −C + l² + l,   C = l(l + 1)
(D − ½I)² = −C − ¼ = −(l + ½)²,   −D² = l² or (l + 1)²
```

The card uses the number part, C.

Not from G: the moment of inertia, the temperature, and the weights 1 and 3 of the nuclei. The shares of the two kinds of hydrogen use them, so they are not derived.

### 18. SU(3)

Let Tᵢⱼ carry the state j to the state i, with

```
TᵢⱼTₖₗ − TₖₗTᵢⱼ = Tᵢₗ for j = k,  less Tₖⱼ for i = l                          18.1
```

The 8 small motions are Xₖ = Tᵢⱼ − Tⱼᵢ and Yₖ = J(Tᵢⱼ + Tⱼᵢ) for ij = 12, 23, 13, with H₁ = J(T₁₁ − T₂₂) and H₂ = J(T₂₂ − T₃₃).

<!-- derive: SU(3) -->
```
d = 8

Commutators
  X₁X₂ − X₂X₁ = X₃
  X₁X₃ − X₃X₁ = −X₂
  X₁Y₁ − Y₁X₁ = 2H₁
  X₁Y₂ − Y₂X₁ = Y₃
  X₁Y₃ − Y₃X₁ = −Y₂
  X₁H₁ − H₁X₁ = −2Y₁
  X₁H₂ − H₂X₁ = Y₁
  X₂X₃ − X₃X₂ = X₁
  X₂Y₁ − Y₁X₂ = −Y₃
  X₂Y₂ − Y₂X₂ = 2H₂
  X₂Y₃ − Y₃X₂ = Y₁
  X₂H₁ − H₁X₂ = Y₂
  X₂H₂ − H₂X₂ = −2Y₂
  X₃Y₁ − Y₁X₃ = −Y₂
  X₃Y₂ − Y₂X₃ = Y₁
  X₃Y₃ − Y₃X₃ = 2H₁ + 2H₂
  X₃H₁ − H₁X₃ = −Y₃
  X₃H₂ − H₂X₃ = −Y₃
  Y₁Y₂ − Y₂Y₁ = −X₃
  Y₁Y₃ − Y₃Y₁ = −X₂
  Y₁H₁ − H₁Y₁ = 2X₁
  Y₁H₂ − H₂Y₁ = −X₁
  Y₂Y₃ − Y₃Y₂ = X₁
  Y₂H₁ − H₁Y₂ = −X₂
  Y₂H₂ − H₂Y₂ = 2X₂
  Y₃H₁ − H₁Y₃ = X₃
  Y₃H₂ − H₂Y₃ = X₃
  H₁H₂ − H₂H₁ = 0

Letters
  e₁ on X₁,   e₂ on X₂,   e₃ on X₃,   e₄ on Y₁,   e₅ on H₁,   e₆ on Y₂,   e₇ on Y₃,   e₈ on H₂
  Every motion commutes with one sum of products of two motions, up to scale. It is the number part of D²:
  X₁² + X₂² + X₃² + Y₁² + (4/3)H₁² + (4/3)H₁H₂ + Y₂² + Y₃² + (4/3)H₂²
  e₁² = e₂² = e₃² = e₄² = e₆² = e₇² = 1,   e₅² = e₈² = 4/3
  e₅e₈ + e₈e₅ = 4/3
  every other eᵢeⱼ + eⱼeᵢ = 0

I
  I = e₁∧e₂∧e₃∧e₄∧e₅∧e₆∧e₇∧e₈,   I² = 4/3

D
  D = e₁X₁ + e₂X₂ + e₃X₃ + e₄Y₁ + e₅H₁ + e₆Y₂ + e₇Y₃ + e₈H₂

D²
  D² = Σ (eᵢ·eⱼ) XᵢXⱼ + Σ eᵢ∧eⱼ (XᵢXⱼ − XⱼXᵢ), the second sum over i < j
  number part
    X₁² + X₂² + X₃² + Y₁² + (4/3)H₁² + (4/3)H₁H₂ + Y₂² + Y₃² + (4/3)H₂²
  commutators
    e₁e₂ (X₁X₂ − X₂X₁) = e₁e₂ X₃
    e₁e₃ (X₁X₃ − X₃X₁) = −e₁e₃ X₂
    e₁e₄ (X₁Y₁ − Y₁X₁) = e₁e₄ 2H₁
    e₁e₅ (X₁H₁ − H₁X₁) = −e₁e₅ 2Y₁
    e₁e₆ (X₁Y₂ − Y₂X₁) = e₁e₆ Y₃
    e₁e₇ (X₁Y₃ − Y₃X₁) = −e₁e₇ Y₂
    e₁e₈ (X₁H₂ − H₂X₁) = e₁e₈ Y₁
    e₂e₃ (X₂X₃ − X₃X₂) = e₂e₃ X₁
    e₂e₄ (X₂Y₁ − Y₁X₂) = −e₂e₄ Y₃
    e₂e₅ (X₂H₁ − H₁X₂) = e₂e₅ Y₂
    e₂e₆ (X₂Y₂ − Y₂X₂) = e₂e₆ 2H₂
    e₂e₇ (X₂Y₃ − Y₃X₂) = e₂e₇ Y₁
    e₂e₈ (X₂H₂ − H₂X₂) = −e₂e₈ 2Y₂
    e₃e₄ (X₃Y₁ − Y₁X₃) = −e₃e₄ Y₂
    e₃e₅ (X₃H₁ − H₁X₃) = −e₃e₅ Y₃
    e₃e₆ (X₃Y₂ − Y₂X₃) = e₃e₆ Y₁
    e₃e₇ (X₃Y₃ − Y₃X₃) = e₃e₇ (2H₁ + 2H₂)
    e₃e₈ (X₃H₂ − H₂X₃) = −e₃e₈ Y₃
    e₄e₅ (Y₁H₁ − H₁Y₁) = e₄e₅ 2X₁
    e₄e₆ (Y₁Y₂ − Y₂Y₁) = −e₄e₆ X₃
    e₄e₇ (Y₁Y₃ − Y₃Y₁) = −e₄e₇ X₂
    e₄e₈ (Y₁H₂ − H₂Y₁) = −e₄e₈ X₁
    e₅e₆ (H₁Y₂ − Y₂H₁) = e₅e₆ X₂
    e₅e₇ (H₁Y₃ − Y₃H₁) = −e₅e₇ X₃
    e₆e₇ (Y₂Y₃ − Y₃Y₂) = e₆e₇ X₁
    e₆e₈ (Y₂H₂ − H₂Y₂) = e₆e₈ 2X₂
    e₇e₈ (Y₃H₂ − H₂Y₃) = e₇e₈ X₃

D⁻¹
  D commutes with D², so D⁻¹ = D/D² wherever D² is not 0.
  Let S_k be the sum of products of two letters whose commutators turn the letters as X_k turns the motions.
  Write (A, B) = Σ gᵢⱼAᵢBⱼ with gᵢⱼ = eᵢ·eⱼ, and C = −(X, X), which commutes with G.
  D² = −C − 2(S, X)
  −(S, S) = 12
  S + X has the commutators of X. C′ = −(S + X, S + X) = C − 2(S, X) + 12
  −D² = C + 2(S, X) = 2C + 12 − C′
  D⁻¹ = −D/(2C + 12 − C′)
```
<!-- end -->

The numbers. The card counts with half of each motion, so its C, C′ and −D² are a quarter of those in the block, and −D² = 2C + 3 − C′. Then C is ½ Σ TᵢⱼTⱼᵢ, less the part of T₁₁ + T₂₂ + T₃₃. On the top state, where T₁₂, T₁₃, T₂₃ give 0, let T₁₁ − T₂₂ = m and T₂₂ − T₃₃ = n. The commutators TᵢⱼTⱼᵢ − TⱼᵢTᵢⱼ = Tᵢᵢ − Tⱼⱼ give

```
C = ⅓(m² + mn + n²) + m + n
```

| States | C | Tops (m, n) of S + X | C′ | −D² |
|---|---|---|---|---|
| 1 | 0 | (1, 1) | 3 | 0 |
| 3 | 4/3 | (1, 0), (0, 2), (2, 1) | 4/3, 10/3, 16/3 | 13/3, 7/3, 1/3 |
| 8 | 3 | (0, 0), (1, 1), (3, 0), (2, 2) | 0, 3, 6, 8 | 9, 6, 3, 1 |

The table is line 18.4. The card uses the number part C, 4/3 and 3 (18.2).

The field. The program also takes the generators Tᵢⱼ, H₁ = T₁₁ − T₂₂ and H₂ = T₂₂ − T₃₃ themselves, whose commutators 18.1 hold no J (`derive.py "generators t"`). Their letters give I² = −1/3, so √I² lies in Q(√−3) = Q(ω), the field on the card. In the block above five of the eight motions carry a factor J, which changes the sign of I² and gives 4/3. For SU(3) the field is read from the commutators of the Tᵢⱼ.

Not from G: nothing. The half of each motion is the scale.

## 4. What Is Not Derived

| Item | State |
|---|---|
| Orbit about a black hole; expanding universe | Both start from Einstein's equation. No G is known here whose commutators give their D. |
| The element x that the turns carry around | Part of G. For a material, that only the nearest atoms matter is an assumption. |
| The four sums over a crystal (9.2, 10.2, 12.2, 16.4) and 13.2 | They follow from D⁻¹ as sums over G. No closed form is derived. |

**Comparison.** These numbers have other names in the literature. The names are not used above.

| Line | Number | Known As |
|---|---|---|
| 5.4 | 0.2540498400 | 1/agm(5, 3), with agm the arithmetic-geometric mean |
| 6.8 | 0.5365910036 | 4/agm(8, 4√3) |
| 7.8 | 0.3230659472 | 3√3 L(2, χ₋₃)/4π |
| 11.6 | 1.516386, 1.393204, 1.344661 | the integrals of Watson (1939) |
| 13.2 | −2.7725887222 | −4 ln 2 |

## 5. The Frobenius Step (Open)

The same objects are used: x, K, I. The step is not settled, and four lines are a starting point.

```
(x − 1)ᵖ = xᵖ − 1   modulo p                                                 F.1
x → xᵖ carries the coefficient Kₙ of xⁿ to xᵖⁿ,
      and multiplies Σ χ(n)Kₙ by χ(p)                                        F.3
−(π/√N) Σ χ(n)Kₙ = 1 + χ(2)/2 + χ(3)/3 + …                                   F.2
I  = e₁e₂, I² = −1:           Iᵖ = I for p = 1 and −I for p = 3 modulo 4
ω  = e₁e₂, ω² + ω + 1 = 0:    ωᵖ = ω for p = 1 and ω² for p = 2 modulo 3     F.4
```

F.2 and F.3 are for the ring of N = 3, 4, 7, 8 and the signs χ with χ(−1) = −1. By hand for N = 3: K₁ − K₂ = −1/3, and 1 − 1/2 + 1/4 − 1/5 + … = π/(3√3).

For d = 1, Frobenius acts on the elements. For d = 2 it acts on the elements and on the letters. One rule that carries D as a whole is the open question.
