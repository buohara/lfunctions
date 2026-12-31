# lfunctions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902116.svg)](https://doi.org/10.5281/zenodo.24902116)

Each field of physics has its own equations and its own methods for solving them. A crystal, a drum, a molecule and an
orbit about a black hole look unrelated on paper, and the calculations for each can become long and specialised. What
these systems have in common is geometry and symmetry.

This repository takes geometry and symmetry as the starting point. The inputs are the motions that leave a system
unchanged and the number of its directions. The aim is to obtain from these the numbers that are measured, such as
frequencies, energies and resistances. The numbers of one system are collected in a partition function, which gives its
averages, and in an L-function, which is a product with one factor for each prime number. Twenty systems are computed
below, each on its own card.

## Directions and Neighbours

The positions in a system are treated as elements of its symmetry group. A direction is a label for one of the neighbours
of an element, and the coordinates count how many times each label is used. Two directions need not be at 90 degrees. The
symmetry decides the angle between them, and the squared length records it.

<img src="docs/figures/directions.svg" width="100%" alt="Directions as labels of neighbours, for a quarter turn and for a third of a turn">

Here 1 is the starting element, x and y are the two directions, and 1/x undoes x. The element with s factors x and t
factors y has the squared length written below each picture. The term −st is the angle of 120 degrees.

## Method

```
(G, d) ─► field K ─► geometric algebra over K ─► D ─► D² ─┬─► D⁻¹ ─► constant
                                                          ├─► coins ─► Z ─► expectation value
                                                          └─► Frobenius ─► L-function ─► constant
```

| Step | Meaning |
|---|---|
| (G, d) | G is the symmetry group of the system, given by its generators and their relations, and d is the number of its directions. |
| Field K | A character replaces the elements of G by numbers and keeps their products. These numbers and the fractions generate a field K, in which differences and division are defined. |
| Geometric algebra over K | Each direction has a letter, and the coefficients are numbers of K. The products of the letters are the metric: the squared lengths and the angles that G leaves unchanged. The product I of all the letters is an element of area or volume, and for even d the field Q(√I²) holds the numbers that factor D². |
| D | The derivative, an element of this algebra. Each letter stands beside the differences of the number of its generator, so D compares each element with its neighbours. |
| D² | On each character it is a number of K, and −D² is the value of the character. Where G does not commute, D² also holds the commutators. |
| D⁻¹ | The Cauchy formula, D/D². The division is defined because K is a field. It gives the response of the system to a source at one element. |
| Coins, Z | Each character is a coin with the factor 1 + qᵛ, where v is its value. The partition function Z is the product of the coins, and an expectation value is a sum over them. |
| Frobenius | The symmetry of K that raises every root of 1 to the power p. For each prime p it permutes the characters with a given value of D², or the numbers that factor D². |
| L-function | The record of these permutations over all the primes. |
| Constant | A number read from D⁻¹, from Z or from a value of the L-function, compared with a known number. |

The sections below take the steps in this order, each with a case by hand. The definitions and the derivations are in
[docs/CHAIN.md](docs/CHAIN.md). The conjecture is that these steps can be carried out for a physical system given by its
group and its dimension. It concerns one system at a time, and it makes no claim that systems or forces are unified.

## The Field of G

A group has products and no sums. D takes differences, and its inverse needs division, so the elements of G are first
replaced by numbers. A character is a number c(g) for each element g, with c(gh) = c(g)c(h), and the relations of G
decide which numbers are possible. The numbers of the characters, together with the fractions, generate a field K: every
sum, difference, product and quotient of its numbers stays in it.

| G | Characters | Field K |
|---|---|---|
| x³ = 1 | x becomes 1, ω or ω², with ω² + ω + 1 = 0 | Q(ω), the numbers a + bω with fractions a and b |
| x⁴ = 1 | x becomes 1, i, −1 or −i | Q(i) |
| x⁶ = 1 | x becomes a power of r = e^(2πi/6), with r² = r − 1 | Q(ω) again, since r = −ω² |
| x with no relation | x becomes any number other than 0 | Q(x), the quotients of polynomials in x |

Every number of K other than 0 has an inverse in K. In Q(ω), 1/ω = ω² and 1/(1 − ω) = (1 − ω²)/3. Where the elements of
G do not commute, numbers cannot stand for all of them, since numbers commute. The numbers then go on the class sums,
which are the sums of the elements of one kind and commute with every element.

## D in the Geometric Algebra

The geometric algebra of the system has one letter eᵢ for each direction, and its elements are sums of products of
letters with coefficients in K. A letter multiplies in two halves: eᵢ∧ puts the letter into a product, and eᵢ· takes it
out. The halves obey three rules.

```
(eᵢ∧)(eⱼ∧) + (eⱼ∧)(eᵢ∧) = 0        (eᵢ·)(eⱼ·) + (eⱼ·)(eᵢ·) = 0        (eᵢ∧)(eⱼ·) + (eⱼ·)(eᵢ∧) = gᵢⱼ
```

The numbers gᵢⱼ are the metric: gᵢᵢ is the squared length of direction i, and gᵢⱼ holds the angle between directions i
and j. Where G has turns, the condition that G leaves D² unchanged fixes them. The product I of all the letters is an
element of area or volume, and I² is computed from the metric.

D is an element of this algebra. It is a finite sum over the generators xᵢ of G, each written for its number, so it is
defined for every G:

D = Σ eᵢ ∧ (xᵢ − 1) + eᵢ · (1 − xᵢ⁻¹).

For one direction of length 1, on the character that sends x to c:

```
D  = e∧ (c − 1) + e· (1 − c⁻¹)
D² = (c − 1)(1 − c⁻¹) = −(2 − c − c⁻¹)
```

The first two rules remove the squares of the two terms, and the third leaves their product. D² is a number of K with no
letter, and v(c) = −D² is the value of the character. Because K is a field, D has the inverse D⁻¹ = D/D² wherever D² is
not 0.

| Character c of x⁶ = 1 | 1 | r | r² | r³ | r⁴ | r⁵ |
|---|---|---|---|---|---|---|
| Value v(c) = −D² | 0 | 1 | 3 | 4 | 3 | 1 |

On c = r, where r − 1 = r² and 1 − r⁻¹ = r, D = r² e∧ + r e·, D² = r³ = −1 and D⁻¹ = −D. On c = 1 both differences
vanish and D = 0. Where the generators do not commute, their differences are sums of elements and not numbers, and D²
also holds letters beside the commutators.

## The Inverse of D and Its Gap

The inverse D⁻¹ = D/D² needs D² to stay away from 0. The gap is the least value of −D². A number of size 1 in front of a
generator changes no commutator, so the least value is taken over all such numbers as well.

**Theorem.** On an irreducible character of G of finite dimension, the gap is greater than 0 exactly when two of the
generators do not commute there.

The proof uses E = Σ (eᵢ ∧ − eᵢ ·), the part of D that contains no element of G. The rules of the letters give

E D + D E = Σ (2 − xᵢ − xᵢ⁻¹),

and no commutator is left in it. If Dψ = 0, the mean of the left side on ψ is 0, and the mean of the right side is
Σ |xᵢψ − ψ|². So every generator, with its number in front, leaves ψ unchanged. The multiples of ψ are then the whole
character, and the generators commute. When they do not commute, −D² is never 0, and it has a least value because the
numbers and the states of length 1 form a closed and bounded set. When they commute, each xᵢ is itself a number of size 1,
and its inverse in front gives D = 0.

| Rule | Gap |
|---|---|
| xy = yx | 0 |
| x² = y² = 1 and xy = −yx | 4 − 2√3 = 0.536 |

One gap holds for all characters with a commutator that is not 0 when the commutators generate a finite subgroup of G. It
does not hold for every G: for two turns by an angle t about perpendicular axes, the gap goes to 0 with t.

The letters here are perpendicular and of length 1, and the generators keep lengths. The theorem and the finite case are
proved in [CauchyCondition.lean](lean/CauchyCondition.lean), and the derivation is in
[docs/SEARCH.md](docs/SEARCH.md#the-proof-of-the-cauchy-condition-25-december-2026).

## The Partition Function: Characters as Coin Flips

For independent copies of a system, each character is a coin. Let v be the value of −D² on the character. Its factor in
the partition function is 1 + qᵛ, where 1 stands for "not taken" and qᵛ for "taken", and q is a marker between 0 and 1,
which the temperature of a physical system sets. Divided by its own sum, the factor is (1 − b) + b with the bias b =
qᵛ/(1 + qᵛ). The partition function is the product of the coins. Multiplied out, it gives the probability of each total
value, in the way that (b + (1 − b))ⁿ gives the number of heads in n tosses. With many coins in play, the totals follow
a bell curve.

<img src="docs/figures/coins.svg" width="100%" alt="The six coins of x⁶ = 1 with their factors, and the probability of each total for the 36 coins of x⁶ = y⁶ = 1 at q = 1 and q = 0.8, each beside the bell curve with the same centre and width">

The ring x⁶ = 1 has six characters, with the values 0, 1, 3, 4, 3, 1. Two directions with x⁶ = y⁶ = 1 have 36
characters, and each value is the sum of two of these. For the 36 coins the probability differs from the bell curve by at
most 1.2% of its peak at q = 1 and by 6.8% at q = 0.8. Lowering q, which is cooling, tilts every coin toward "not taken" and
moves the curve to the left. At q = ½ few coins are in play, and the difference is 21%.

An expectation value is a sum over the coins: the mean total is Σ b(c) v(c). For the ring of six at q = ½ the values
0, 1, 3, 4 have the biases 1/2, 1/3, 1/9, 1/17, and the mean total is 2 · 1/3 + 6 · 1/9 + 4 · 1/17 = 80/51. With
q = e^(−1/T) the bias is 1/(e^(v/T) + 1), the occupation of Fermi and Dirac. A coin that can be taken any number of times
has the factor 1/(1 − qᵛ), which gives the occupation of Bose and Einstein. Both products follow from the exchange of
identical copies, with one definition: only what the exchange leaves unchanged is counted.

## Frobenius and the L-Function

Frobenius at a prime p is the symmetry of the field K that raises every root of 1 to the power p. A character is a choice
of numbers of K, so Frobenius carries each character to another, and it carries the value of D² along. The L-function
records, at every prime, how the characters with a given value of D² are permuted.

<img src="docs/figures/characters.svg" width="100%" alt="The three characters of x³ = 1, Frobenius at 7 and at 5, and the number of solutions of D² = −3 at each prime">

| Term | Definition |
|---|---|
| Frobenius at p | The symmetry of K that raises every root of 1 to the power p. Modulo p it is the map x → xᵖ. It permutes the solutions of D² = v, for a whole number v, and it keeps those that are whole numbers modulo p. |
| Extension field | The fractions together with the numbers that solve D² = v, or that factor D². For a turn in the plane it is K. Each card lists it. |
| L-function | The product over the primes of one factor for each permutation. |

In the picture d = 1, G is x³ = 1 and K = Q(ω). D² = x + x⁻¹ − 2 has the value −3 on ω and on ω². Let χ(p) be 1 when
Frobenius keeps ω, −1 when it exchanges ω and ω², and 0 at p = 3, where they coincide. There are 1 + χ(p) solutions, the
factor is 1/((1 − p⁻ˢ)(1 − χ(p)p⁻ˢ)), and the product is ζ(s)L(s, χ₋₃).

There are two ways to count.

| Counted | Example |
|---|---|
| one value of D² | For the square crystal at energy 1, D² = −3 is the curve x + x⁻¹ + y + y⁻¹ = 1. With p + 1 − a points modulo p, the factor is 1/(1 − az + pz²), where z = p⁻ˢ. At p = 11 there are 16 points, 4 of them at infinity, and a = −4. |
| all values, as the sum of (−D²)⁻ˢ | For the triangular drum, −D² = m² + mn + n² = (m − nω)(m − nω²) with ω = −e₁e₂. The value p occurs 1 + χ₋₃(p) times: twice for 7 and never for 5. The primes give the count at every value, because the numbers m + nω factor into primes in only one way. |

### The Group That a Prime Induces

A wave is a character of a ring xᴺ = 1, and its order is the least m with cᵐ = 1. A prime p that does not divide N
shuffles the waves: Frobenius carries c to cᵖ, and each wave returns after some repeats. Frobenius at p and its repeats
form a group, and the waves that it carries around together form a cycle.

<img src="docs/figures/prime_groups.svg" width="100%" alt="The six waves of x⁶ = 1 with their values; Frobenius at 5 exchanges two pairs of them and Frobenius at 7 keeps each one; below, the number of elements in the group of each prime, and the primes 2 and 3, which build the ring">

Each cycle is a coin that can be taken any number of times. A cycle of n waves has the factor 1/(1 − tⁿ) = 1 + tⁿ + t²ⁿ
+ …, where t = p⁻ˢ, and the factor of the L-function at p is the product of the coins of its cycles. The L-function
therefore needs G and Frobenius alone.

A cycle of n waves is itself a ring of n places, with Frobenius as its generator. Its characters are the numbers c with
cⁿ = 1, and they split its coin into one factor each, since 1 − tⁿ is the product of the factors 1 − ct.

| Cycle | A ring of | Its characters | The coin splits as |
|---|---|---|---|
| {r, r⁵} of x⁶ = 1 at the prime 5 | 2 places | 1, −1 | 1 − t² = (1 − t)(1 + t) |
| {c, c², c⁴, c³} of x⁵ = 1 at the prime 2 | 4 places | 1, −1, i, −i | 1 − t⁴ = (1 − t)(1 + t)(1 − it)(1 + it) |

Splitting by characters is Fourier analysis, and it is applied here twice: to G, which gives the values, and to the
groups that the primes induce, which gives the pieces of the L-function. For the pair r, r⁵, let χ(p) be 1 at the primes
that keep it and −1 at the primes that exchange it. The coins of the pair then multiply to 1/((1 − t)(1 − χ(p)t)) at
every prime. Over the primes the first factors collect into ζ(s) and the second into L(s, χ₋₃). The pair r², r⁴ gives
the same two pieces and the waves 1 and r³ give ζ(s) each, so the L-function of x⁶ = 1 is ζ(s)⁴L(s, χ₋₃)².

### The Two Roles of a Prime

For the waves of order m, every prime has one of two roles.

| The prime p | Its role | Its rule |
|---|---|---|
| does not divide m | It shuffles the waves, c → cᵖ. | Each cycle is one coin. |
| divides m | It builds the waves: the ring of m places is the ring of m/p places with each place divided in p. | Each value w of the smaller ring splits into the p solutions of F_p(v) = w. |

F_p is the polynomial that carries the value of c to the value of cᵖ: F₂(v) = v(4 − v) and F₃(v) = v(3 − v)². Modulo p
it is vᵖ, because (1 − c)ᵖ is 1 − cᵖ modulo p: every middle coefficient of the binomial is divisible by p.

The primes 2 and 3 build the six values of x⁶ = 1 from the one value 0 of x = 1. The values are written as a count, with
one term qᵛ for each wave of value v:

```
1    ── prime 3 ──►    1 + 2q³    ── prime 2 ──►    (1 + q⁴) + 2(q + q³)  =  1 + 2q + 2q³ + q⁴
```

The prime 3 splits 0 into the solutions 0, 3, 3 of v(3 − v)² = 0. The prime 2 splits 0 into 0 and 4, and each 3 into the
solutions 1 and 3 of v(4 − v) = 3. The count is built from 1 by one application for each prime, as the count of n tosses
is built by n applications of one coin. Each term qᵛ is the "taken" side of a coin of the partition function, so the
primes of N fix every bias.

### An Expectation Value From the Primes

A whole number k carries the basic wave r to rᵏ, by the Frobenius of its primes one after another, and it is said to
land on that wave. Every whole number built from the shuffling primes lands on one wave, and the value of a wave is
fixed by the numbers that land on it. For x⁶ = 1 the numbers that land on r or on r⁵, which have one value, are 1, 5, 7,
11, 13, …:

```
1/v(r)  =  (9/π²) (1 + 1/5² + 1/7² + 1/11² + 1/13² + …)
        =  (9/π²) (1 + 1/5² + 1/5⁴ + …) (1 + 1/7² + 1/7⁴ + …) (1 + 1/11² + 1/11⁴ + …) …
        =  1
```

Each bracket is the coin of one shuffling prime, taken any number of times, and the result is the value v(r) = 1. Summed
over the waves of one order, the inverse values are a product over the building primes:

```
sum of 1/v(c) over the waves of order m  =  (m²/12) · product of (1 − 1/p²) over the primes p of m
```

| Order m | Values | Sum of 1/v | From the primes of m |
|---|---|---|---|
| 2 | 4 | 1/4 | (4/12)(3/4) |
| 3 | 3, 3 | 2/3 | (9/12)(8/9) |
| 6 | 1, 1 | 2 | (36/12)(3/4)(8/9) |

Both forms follow from the formula π²/sin²(πx) = Σ 1/(x + n)², summed over all whole numbers n, and from ζ(2) = π²/6.
The total over the waves, 35/12, is read from the count: it is 2q + 2q³ + q⁴ with each coefficient divided by its
exponent. The number 1/v is −D⁻², and in a ring of N masses on springs the total, (N² − 1)/12, determines the mean
squared distance of a warm mass from its place.

The second character of a cycle brings in the second piece of the L-function. On the cycle {r², r⁴}, with the sign + on
r² and − on r⁴,

```
D⁻¹(r²) − D⁻¹(r⁴)  =  −(3i/π) · L(1, χ₋₃) · (e∧ + e·),        L(1, χ₋₃) = 1 − 1/2 + 1/4 − 1/5 + … = π/(3√3)
```

### Conjecture: The Partition Function and the L-Function

The conjecture is that the cycles of Frobenius are the common source of the partition function and the L-function of a
physical system, and that the two are tied through D²: the L-function holds the cycles, D² places a value on each
character of a cycle, and the partition function is the product of the coins with those values. The partition function
counts the waves on a large number of sites at every value of D². The L-function counts the waves on p − 1 sites, and on
the extensions pᵏ − 1, at one value of D² modulo p, for every prime p.

In its sharper form the conjecture concerns expectation values. An expectation value is a sum over the characters, and
when it is split by the characters of the groups that the primes induce, each part is a value of one piece of the
L-function. The two results above, for the inverse of D² and for the inverse of D, are cases of it on a ring. One
relation between the two products themselves is also established: for signs on N × M places with N and M odd, the
partition function at q = i is a power of 2 times the sign of the permutation that Frobenius at 2 makes on the NM
characters, which is 128 for 3 × 3, 256 for 3 × 5 and −2048 for 3 × 7.

The next targets are an expectation value at a general q, and a group that does not commute, where Frobenius still
permutes the values and does not build the whole list. Worked examples, with measurements beside them, are in
[docs/lfunction/tally.pdf](docs/lfunction/tally.pdf), and `experiments/mesh_lfunction/tally_systems.py` recomputes the
numbers of this section. The worked case of the waves and the open questions are in [docs/WAVES.md](docs/WAVES.md).

## Example: The Triangular Grid and Q(ω)

<img src="docs/figures/example_grid.svg" width="100%" alt="The three turns, the squared lengths 7 and 5, and the resistances of the triangular grid">

| Step | Result |
|---|---|
| (G, d) | two translations x and y, and a third of a turn that carries x to y; d = 2 |
| Field K | The third of a turn has the characters 1, ω and ω², with ω² + ω + 1 = 0, and the field is Q(ω). |
| Geometric algebra | The letters satisfy e₁² = e₂² = 1 and e₁e₂ + e₂e₁ = −1, which is the metric s² − st + t². The product e₁e₂ satisfies the equation of ω, and I² = −3/4. |
| Derivative | D² = ½ (the sum of the six neighbours − 6) |
| Frobenius | At 7 the equation for ω has the solution 2, since 4 + 2 + 1 = 7. At 5 it has none. |
| L-function | 6 ζ(s)L(s, χ₋₃) counts the elements of each squared length: twelve for 7 and none for 5. |
| Constant | On a grid of unit resistors, the resistance is 1/3 to a neighbour and 8/3 − 4/(3 L(1, χ₋₃)) to x². |

The metric has no factors with fractions alone. With ω it factors as (s + tω)(s + tω²), which is why the extension field
is Q(ω), the field of the turn. The value 1/3 follows from the symmetry: the resistances to x, y and 1/xy add to 1, and
the turn makes them equal. The formula for the counts is classical and holds for every squared length. The resistances
agree with a direct integral to 18 digits ([group_derivative.py](experiments/mesh_lfunction/group_derivative.py)).

## Example: Rotations and the Spherical Harmonics

<img src="docs/figures/example_sphere.svg" width="100%" alt="The spherical harmonics of degree 0 to 3, with their signs under a half turn">

| Step | Result |
|---|---|
| (G, d) | the rotations and translations of space; d = 3 |
| Field K | Two half turns make a full turn, which the words in the letters record as −1. A half turn therefore has order 4, its characters are the powers of i, and the field is Q(i). |
| Geometric algebra | The three letters are perpendicular, with the metric s² + t² + u², so e₁e₂ = −e₂e₁. The product I = e₁e₂e₃ has I² = −1 and stands for the number i. |
| Cauchy formula | x/\|x\|³, up to the factor 4π. Its residues are the spherical harmonics, which come in groups of 1, 3, 5, 7, … |
| Frobenius | The map I → Iᵖ gives I³ = −I, I⁵ = I and I⁷ = −I. |
| L-function | 1 − 1/3ˢ + 1/5ˢ − 1/7ˢ + … = L(s, χ₋₄) |
| Constant | π/4 at s = 1, which agrees with a direct integral over the sphere |

A half turn keeps some of the harmonics and reverses the others. The signs in each group add to +1, −1, +1, −1, …, and these
are the signs of Frobenius and of the L-function. Other turns give other extension fields.

| Turn | Extension Field | L-Value |
|---|---|---|
| half | Q(i) | L(1, χ₋₄) = π/4 |
| third | Q(ω) | L(1, χ₋₃) = π/(3√3) |
| quarter | Q(√−2) | L(1, χ₋₈) = π/(2√2) |

The signs agree for every degree, because both sides repeat with the same period. The integrals agree to 20 digits
([metric_of_g.py](experiments/mesh_lfunction/metric_of_g.py)). The harmonics and the values are classical. The same signs
separate the two kinds of hydrogen molecule, on its card below. The derivation is in [docs/CHAIN.md](docs/CHAIN.md), and it
is the model for the write-up of every system.

## The Table by Group and Dimension

The square of the pseudoscalar I gives the extension. For even d it is Q(√I²), and G alone fixes it. For
d = 3 it changes with the squared length m.

| G | d | Metric | I² | Extension | L-Function | Systems |
|---|---|---|---|---|---|---|
| quarter turn | 2 | s² + t² | −1 | Q(i) | ζ(s)L(s, χ₋₄) | square drum, checkerboard of charges, square vortex lattice |
| three turns | 2 | s² − st + t² | −3/4 | Q(ω) | ζ(s)L(s, χ₋₃) | triangular drum, triangular vortex lattice, graphene, SU(3) |
| turns of the cube | 3 | s² + t² + u² | −1 | Q(√−m) | one for each m | rock salt, caesium chloride, slow flow past spheres |
| quaternions | 4 | s² + t² + u² + w² | 1 | Q | ζ(s)ζ(s − 1), with a changed factor at 2 | rock salt in four dimensions |

The L-functions are those of the number of whole vectors of each squared length. Their factors at
the primes are classical for these four metrics, and [metric_of_g.py](experiments/mesh_lfunction/metric_of_g.py) compares
them with direct counts. In a crystal the energy E, measured
from the edge of the band, is added to D², and the solutions of D² + E = 0 form a curve or a surface with an L-function of
its own.

## Computed Systems

Each card is one physical system: the number d of directions, the group G, the group W of words in its letters, the
extension field and the L-function. The picture shows the system, labelled by what its L-function or its partition
function says. Beside it are the whole numbers of the field.

The second table of a card holds −D², the governing equation in its standard form, its constants and its source, and the
value of s at which the L-function gives the constant of the system. A translation x of a crystal enters −D² as
|1 − x|² = 2 − x − x⁻¹, and Σ is the sum of the neighbours of 1. Where the translations can be as small as one likes, D is
the limit of small x − 1, and a character with wave number k has −D² = k². In grade 0 means that the part of D² with the
commutators is left out. The constants of 18 cards were computed again from D and agree with the record
([cards_from_d.py](experiments/mesh_lfunction/cards_from_d.py)). For the orbit and the universe D is not known from G.

**From G to D⁻¹.** The third table of a card derives D and its inverse from the commutators of G and the number d. One program
does this for every card, and it reads nothing else: [derive.py](experiments/mesh_lfunction/derive.py) with
[groups.txt](experiments/mesh_lfunction/groups.txt).

| Part | How It Follows |
|---|---|
| Commutators | gh − hg for the translations, or XY − YX for small motions, and what each turn r makes of them. The elements that the turns make of x, and their inverses, are the neighbours of 1. |
| Letters | One letter eᵢ on each of d elements xᵢ. The numbers eᵢeⱼ + eⱼeᵢ = 2 eᵢ·eⱼ are the solution of linear equations: in the number part of D² every neighbour has the same coefficient, and every other element has 0. |
| I | The product of the letters, e₁∧e₂∧… |
| D | Σ eᵢ∧(xᵢ − 1) + eᵢ·(1 − xᵢ⁻¹), or Σ eᵢXᵢ for small motions |
| D² | The number part −Σ (eᵢ·eⱼ)(1 − xⱼ⁻¹)(1 − xᵢ), and letters times commutators, such as e₁∧e₂∧(xy − yx). When G commutes, only the number part is left. |
| D⁻¹ | D/D². When the commutators are not 0, an equation such as D⁴ + aD² + b = 0, with a and b that commute with G, gives −D(D² + a)/b. |

The output of the program and the numbers taken from it are in [docs/DERIVATIONS.md](docs/DERIVATIONS.md), with what G does
not supply. A second script derives D² again with separate code and compares each number with a separate sum
([derivations.py](experiments/mesh_lfunction/derivations.py)).

Z² and Z³ are the translations of a crystal, Cₙ is the turns of order n, Dₙ adds the reflections, and A ⋊ B means that B turns
A. W is the same as G when every closed word has the value 1. The full record is
[mining/SYSTEMS.md](mining/SYSTEMS.md), and the groups were named and checked in [mining/ROUND_G.md](mining/ROUND_G.md).

**Reading a field.** Each point is a whole number of the field, coloured by Frobenius when it belongs to a prime. The
horizontal line holds the rational numbers, and the swap of the two roots is the reflection in it. A hollow point is a
prime that splits or ramifies although no whole number of the field has it as norm.

![Whole numbers of six extension fields, coloured by Frobenius](docs/figures/extension_fields.svg)

### Vibrations and Heat

#### Ring of N Masses

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 1 | D_N, the turns and reflections of N places | the same as G | Q(ζ_N) | the product of the zeta functions of Q(ζ_m), m dividing N |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| 2 − x − x⁻¹, with xᴺ = 1 | q̈ₙ = qₙ₊₁ − 2qₙ + qₙ₋₁ | mass 1, spring 1 | none | 1 |

| From G to D⁻¹ | [Derivation 1](docs/DERIVATIONS.md#1-ring-of-n-masses) |
|---|---|
| Commutators | xᴺ = 1 for one translation x |
| Letters and I | e₁² = 1; I = e₁ and I² = 1 |
| D² | x + x⁻¹ − 2 |
| D⁻¹ | e₁·K + e₁∧xK, with K = Σ (n/N − (N − 1)/2N) xⁿ over n = 0, …, N − 1. The residue is (1 + x + … + xᴺ⁻¹)/N |
| Not from G | nothing; the mass and the spring set the scale |

<img src="docs/figures/cards/ring.svg" width="68%" alt="Ring of N Masses"> <img src="docs/figures/cards/field_12.svg" width="30%" alt="The field of the 12th roots of 1">

**Each factor of the L-function is one family of motions.** The product of −D² over the characters other than 1 is N² for every N, as derived above and by [Miezaki and Tamura](https://arxiv.org/abs/2605.09229).

#### Square Drum

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | Z² ⋊ D₄: translations, quarter turn, reflections | the same as G | Q(i) | ζ(s)L(s, χ₋₄) − ζ(2s) |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| m² + n² on the character (m, n); each mirror acts as −1 | ∂²u/∂t² = ∇²u, with u = 0 on the edge | speed 1 | none | 1, ½ and 0: area, edge, corners |

| From G to D⁻¹ | [Derivation 2](docs/DERIVATIONS.md#2-square-drum) |
|---|---|
| Commutators | XY − YX = 0; the quarter turn r gives rX − Yr = 0 and rY + Xr = 0 |
| Letters and I | e₁² = e₂² = 1 and e₁e₂ + e₂e₁ = 0; I = e₁e₂ and I² = −1 |
| D² | X² + Y² |
| D⁻¹ | D/(X² + Y²) |
| Numbers | −D² = m² + n² with m, n = 1, 2, 3, … |
| Not from G | that the walls act as −1 |

<img src="docs/figures/cards/drum_square.svg" width="68%" alt="Square Drum"> <img src="docs/figures/cards/field_i_drum.svg" width="30%" alt="Q(i)">

**The notes know the area, the edge and the corners.** Compared with a separate solution by Bessel functions for 16 levels and the number of modes at each.

#### Triangular Drum

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | Z² ⋊ S₃: translations and the reflections of the edges | the same as G | Q(ω) | ζ(s)L(s, χ₋₃) − ζ(2s) |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| m² + mn + n² on the character (m, n); each mirror acts as −1 | ∂²u/∂t² = ∇²u, with u = 0 on the edge | speed 1 | none | 1, ½ and 0: area, edge, corners |

| From G to D⁻¹ | [Derivation 3](docs/DERIVATIONS.md#3-triangular-drum) |
|---|---|
| Commutators | XY − YX = 0; the third of a turn r gives rX − Yr = 0 and rY + (X + Y)r = 0 |
| Letters and I | e₁² = e₂² = 1 and e₁e₂ + e₂e₁ = 1; I = e₁∧e₂ and I² = −3/4 |
| D² | X² + XY + Y² |
| D⁻¹ | D/(X² + XY + Y²) |
| Numbers | −D² = m² + mn + n² with m, n = 1, 2, 3, … |
| Not from G | that the walls act as −1 |

<img src="docs/figures/cards/drum_triangle.svg" width="68%" alt="Triangular Drum"> <img src="docs/figures/cards/field_w_drum.svg" width="30%" alt="Q(ω)">

**Three sharper corners give 1/3 in place of 1/4.** Compared with the levels 3, 7, 12, 13, 19, …, 57 in [Bérard and Helffer](https://arxiv.org/abs/1503.00117).

#### Heat in a Ring, the Problem of Fourier

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 1 | O(2) | the same as G | none: Q | 2ζ(2s) |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| k² on the character k | ∂u/∂t = ∂²u/∂x² | conductivity 1 | one point of heat at t = 0 | 1: the excess heat at that point, added over all time, is π²/3 |

| From G to D⁻¹ | [Derivation 4](docs/DERIVATIONS.md#4-heat-in-a-ring) |
|---|---|
| Commutators | one small motion X, with x(2π) = 1 for the translation by 2π |
| Letters and I | e₁² = 1; I = e₁ and I² = 1 |
| D² | X² |
| D⁻¹ | e₁K, with K = Σ (t/2π − 1/2) x(t) over the circle |
| Numbers | the sum of 1/n² over n ≠ 0 is π²/3 |
| Not from G | nothing; the conductivity sets the scale |

<img src="docs/figures/cards/heat.svg" width="100%" alt="Heat in a Ring, the Problem of Fourier">

**Early and late are mirror images, and they meet at t = π.** The mirror relation is [DLMF 20.7.32](https://dlmf.nist.gov/20.7).

### Materials in Two Dimensions

#### Electron in a Square Crystal

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | Z² ⋊ D₄ | the same as G | Q(i) | inside the band, that of the curve, 15.a at energy 1; outside, its twist 15.a ⊗ χ₋₄ at energy 5 |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| 4 − x − x⁻¹ − y − y⁻¹ | −∇²ψ + Vψ = Eψ | V, a deep well on each atom; E = 5 in units of the coupling of neighbours | one point, for the response | 1 |

| From G to D⁻¹ | [Derivation 5](docs/DERIVATIONS.md#5-electron-in-a-square-crystal) |
|---|---|
| Commutators | xy − yx = 0; the quarter turn r gives rx − yr = 0 and ry − x⁻¹r = 0 |
| Letters and I | e₁² = e₂² = 1 and e₁e₂ + e₂e₁ = 0; I = e₁e₂ and I² = −1 |
| D² | S − 4, with S = x + x⁻¹ + y + y⁻¹ |
| D⁻¹ | D/(S − 4) |
| Numbers | the coefficient of 1 in 1/(E − S) is 1/E + 4/E³ + 36/E⁵ + 400/E⁷ + …, which is 0.2540498400 at E = 5 |
| Not from G | the energy E |

<img src="docs/figures/cards/electron.svg" width="68%" alt="Electron in a Square Crystal"> <img src="docs/figures/cards/field_i.svg" width="30%" alt="Q(i)">

**Inside the band the wave travels, and outside it dies out.** Compared with the classical elliptic integrals at the energies 5 to 40.

#### Square Crystal in a Magnetic Field

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | Z² ⋊ C₄ | the Heisenberg group ⋊ C₄: the two translations commute up to a root of 1 | Q(i); at a fifth of a unit the curve also needs Q(√5) | as without the field, at the energy P(E) |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| 4 − x − x⁻¹ − y − y⁻¹ with xy = −yx, in grade 0 | −(∇ − IA)²ψ + Vψ = Eψ | as above, with half a unit of field; E = 3 | one point, for the response | 1 |

| From G to D⁻¹ | [Derivation 6](docs/DERIVATIONS.md#6-square-crystal-in-half-a-unit-of-field) |
|---|---|
| Commutators | xy + yx = 0, so xy − yx = 2xy; the same quarter turn |
| Letters and I | e₁² = e₂² = 1 and e₁e₂ + e₂e₁ = 0; I = e₁e₂ and I² = −1 |
| D² | S − 4 + e₁∧e₂∧(xy − yx) + e₁·e₂·(x⁻¹y⁻¹ − y⁻¹x⁻¹) − e₁∧e₂·(xy⁻¹ − y⁻¹x) − e₂∧e₁·(yx⁻¹ − x⁻¹y) |
| D⁻¹ | −D(D² + 8)/(8 − T), with T = x² + x⁻² + y² + y⁻², because D⁴ + 8D² + 8 − T = 0 |
| Numbers | the coefficient of 1 in (−D²)⁻¹ is 0.5365910036, with no energy put in; the number part alone gives 0.7621495201 at E = 3 |
| Not from G | nothing for the first number; E = 3 for the second |

<img src="docs/figures/cards/magnetic.svg" width="68%" alt="Square Crystal in a Magnetic Field"> <img src="docs/figures/cards/field_i.svg" width="30%" alt="Q(i)">

**Half a unit of field makes energy 3 act as energy 5.** Compared with the direct solution, 10 digits.

#### Graphene

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | Z² ⋊ D₆ | the same as G | Q(ω) | ζ(s)L(s, χ₋₃) |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| \|1 + ωx + ω²y\|², with translations x and y of the crystal; it is 0 where the bands touch | −∇²ψ + Vψ = Eψ | V, a deep well on each atom; E = 0 where the bands touch | none | 2 |

| From G to D⁻¹ | [Derivation 7](docs/DERIVATIONS.md#7-graphene) |
|---|---|
| Commutators | uv − vu = 0, h² = 1, hu − u⁻¹h = 0 and hv − v⁻¹h = 0; the third of a turn carries h to uh to vh |
| Letters and I | letters on h, uh, vh: eᵢ² = 1, e₁ + e₂ + e₃ = 0, so eᵢeⱼ + eⱼeᵢ = −1; I = e₁∧e₂ and I² = −3/4 |
| D² | ½(u + u⁻¹ + v + v⁻¹ + uv⁻¹ + u⁻¹v) − 3, and letters times the commutators u − u⁻¹, v − v⁻¹, uv⁻¹ − u⁻¹v |
| D⁻¹ | −D(D² + a)/b, because D⁴ + aD² + b = 0, with a = 6 − u − u⁻¹ − v − v⁻¹ − uv⁻¹ − u⁻¹v and b = \|1 + ωu + ω²v\|² \|1 + ω²u + ωv\|² |
| Numbers | the residues are where b = 0, the places where the bands touch; the mean of ½ ln(−D²) is 0.3230659472 |
| Not from G | nothing |

<img src="docs/figures/cards/graphene.svg" width="68%" alt="Graphene"> <img src="docs/figures/cards/field_w_graphene.svg" width="30%" alt="Q(ω)">

**The bands touch at the two roots ω and ω².** Compared with [Castro Neto et al.](https://arxiv.org/abs/0709.1163) and [Wu](https://arxiv.org/abs/cond-mat/0303251).

#### Vortex Lattice of a Superconductor

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | the translations and turns of the plane, with the field; C₄ for the square | the Heisenberg group of the plane; Z² on the vortices | Q(i) | ζ(s)L(s, χ₋₄) |
| 2 | the same, with C₆ for the triangle | the same | Q(ω) | ζ(s)L(s, χ₋₃) |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| small translations with a commutator B; the pattern solves Dψ = 0 | −(∇ − IA)²ψ = αψ − b\|ψ\|²ψ | α and b; one unit of field for each vortex | the condensate itself, through \|ψ\|² | 0, through the slope of L(s, χ) |

| From G to D⁻¹ | [Derivation 8](docs/DERIVATIONS.md#8-vortex-lattice-of-a-superconductor) |
|---|---|
| Commutators | XY − YX = Z, and Z commutes with X and Y |
| Letters and I | e₁² = e₂² = 1 and e₁e₂ + e₂e₁ = 0; I = e₁e₂ and I² = −1 |
| D² | X² + Y² + e₁e₂Z |
| D⁻¹ | D/D². [D², [D², X]] = −4Z²X, so the values of D² lie at equal distances: −D² = 2Bn with Z² = −B² and n = 0, 1, 2, … |
| Numbers | the residue at n = 0 is the pattern, Dψ = 0. The mean of \|ψ\|⁴ over the square of the mean of \|ψ\|² is 1.1803405990 for the square and 1.1595952670 for the triangle |
| Not from G | the equation of the superconductor, which makes this ratio the quantity to be least; one unit of field for each vortex |

<img src="docs/figures/cards/vortex.svg" width="79%" alt="Vortex Lattice of a Superconductor"> <img src="docs/figures/cards/field_i_w.svg" width="19%" alt="Q(i) and Q(ω)">

**The triangle is the pattern that wins.** Compared with the [published values](https://arxiv.org/abs/2206.01227) 1.1803 and 1.1596.

### Materials in Three Dimensions

#### Rock Salt

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 3 | Z³ ⋊ O_h, each translation changing the sign: the 48 turns and reflections of the cube | the same as G | Q(√−m) at distance √m | one for each m, L(s, χ) of Q(√−m) |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| k², whose inverse is 1/(4πr); each translation of the crystal acts as −1 | −∇²φ = 4πρ | unit charge | ρ, charges ±1 that alternate | ½, since the potential is 1/r |

| From G to D⁻¹ | [Derivation 9](docs/DERIVATIONS.md#9-rock-salt) |
|---|---|
| Commutators | XᵢXⱼ − XⱼXᵢ = 0 for three small motions; the quarter turns carry each to every other |
| Letters and I | eᵢ² = 1 and eᵢeⱼ + eⱼeᵢ = 0; I = e₁e₂e₃ and I² = −1 |
| D² | X₁² + X₂² + X₃² |
| D⁻¹ | v/\|v\|³, with v the place |
| Numbers | Σ (−1)^(a+b+c)/\|g\| over g = (a, b, c) not 0 is −1.7475645946 |
| Not from G | the charges ±1; the sum has no closed form here |

<img src="docs/figures/cards/rocksalt.svg" width="68%" alt="Rock Salt"> <img src="docs/figures/cards/field_rocksalt.svg" width="30%" alt="Q(i), Q(√−2), Q(ω), Q(√−5)">

**Each distance brings its field.** Compared with [Borwein, Borwein and Pinner](https://doi.org/10.1090/S0002-9947-98-02228-X): 1.7475645946.

#### Caesium Chloride

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 3 | Z³ ⋊ O_h, with a half translation ½(1, 1, 1) that changes the sign | the same as G | Q(√−m) | one for each m, as for rock salt |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| k², whose inverse is 1/(4πr); a half translation acts as −1 | −∇²φ = 4πρ | unit charge | ρ, charges ±1 at the centres and the corners | ½ |

| From G to D⁻¹ | [Derivation 10](docs/DERIVATIONS.md#10-caesium-chloride) |
|---|---|
| Commutators | XᵢXⱼ − XⱼXᵢ = 0 for three small motions; the quarter turns carry each to every other |
| Letters and I | eᵢ² = 1 and eᵢeⱼ + eⱼeᵢ = 0; I = e₁e₂e₃ and I² = −1 |
| D² | X₁² + X₂² + X₃² |
| D⁻¹ | v/\|v\|³, with v the place |
| Numbers | the half translations along the diagonals of the cube commute, with v₁v₂v₃v₄ = 1, and change the sign of the charge; Σ ±1/\|g\| is −1.7626747731 in units of the nearest distance |
| Not from G | the charges ±1; the sum has no closed form here |

<img src="docs/figures/cards/caesium.svg" width="68%" alt="Caesium Chloride"> <img src="docs/figures/cards/field_caesium.svg" width="30%" alt="Q(ω), Q(i), Q(√−2), Q(√−11)">

**A half translation moves the charges to other distances and other fields.** Compared with the published 1.762675.

#### The Three Cubic Crystals

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 3 | simple: Z³ ⋊ O_h, 6 neighbours | the same as G | Q(√−6) | 24.3.h.a |
| 3 | body-centred: Z³ ⋊ O_h, 8 neighbours | the same as G | Q(i) | 16.3.c.a |
| 3 | face-centred: Z³ ⋊ O_h, 12 neighbours | the same as G | Q(ω) | 12.3.c.a |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| 6 − Σ, 8 − Σ and 12 − Σ | −∇²ψ + Vψ = Eψ | V, a deep well on each atom; E at the edge of the band | one point, for the response | 1 |

| From G to D⁻¹ | [Derivation 11](docs/DERIVATIONS.md#11-the-three-cubic-crystals) |
|---|---|
| Commutators | three translations commute; the turns of the cube carry x to the 3 edges, the 4 diagonals of the cube or the 6 diagonals of the faces |
| Letters and I | eᵢ² = 1. Edges: every eᵢeⱼ + eⱼeᵢ = 0, I² = −1. Diagonals of the cube: −1, 0, −1, I² = −1/2. Diagonals of the faces: −2/3 each, I² = −16/27 |
| D² | S − 6, ½(S − 8) and ⅓(S − 12), with S the sum of the neighbours |
| D⁻¹ | D/D² |
| Numbers | the coefficients of 1 in 6/(6 − S), 8/(8 − S) and 12/(12 − S) are 1.516386, 1.393204 and 1.344661 |
| Not from G | nothing |

<img src="docs/figures/cards/cubic.svg" width="100%" alt="The Three Cubic Crystals">

**One set of turns acts on the translations in three ways, and gives three crystals.** Compared with [Guttmann](https://arxiv.org/abs/1004.1435). The three groups differ in their commutators, so each has its own D². How D² decides the field is the next target.

### Electromagnetism

#### Checkerboard of Charges

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | Z² ⋊ D₄, each translation changing the sign of the charge | the same as G | Q(i) | ζ(s)L(s, χ₋₄), changed at the prime 2 |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| k² in the three directions of space; each translation of the plane acts as −1 | −∇²φ = 4πρ, in space of three dimensions | unit charge | ρ, charges ±1 that alternate on a plane | ½, since the potential is 1/r |

| From G to D⁻¹ | [Derivation 12](docs/DERIVATIONS.md#12-checkerboard-of-charges) |
|---|---|
| Commutators | XᵢXⱼ − XⱼXᵢ = 0 for three small motions; the quarter turns carry each to every other |
| Letters and I | eᵢ² = 1 and eᵢeⱼ + eⱼeᵢ = 0; I = e₁e₂e₃ and I² = −1 |
| D² | X₁² + X₂² + X₃² |
| D⁻¹ | v/\|v\|³, with v the place |
| Numbers | Σ (−1)^(a+b)/\|g\| over the translations g = xᵃyᵇ of the plane, not 1, is −1.6155426267 |
| Not from G | the charges ±1; the closed form of the sum needs the Frobenius step |

<img src="docs/figures/cards/charges.svg" width="68%" alt="Checkerboard of Charges"> <img src="docs/figures/cards/field_i.svg" width="30%" alt="Q(i)">

**The L-function adds up every push and pull on one charge.** Compared with a direct sum over the charges, 9 digits.

#### Rock Salt in Four Dimensions

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 4 | Z⁴ ⋊ W(B₄), of order 384, each translation changing the sign | the same as G | none: Q, with letters in the quaternions of Hamilton | ζ(s)ζ(s − 1), changed at the prime 2 |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| k², whose inverse is 1/(4π²r²); each translation of the crystal acts as −1 | −∇²φ = 4π²ρ | unit charge | ρ, charges ±1 that alternate | 1, since the potential is 1/r² |

| From G to D⁻¹ | [Derivation 13](docs/DERIVATIONS.md#13-rock-salt-in-four-dimensions) |
|---|---|
| Commutators | XᵢXⱼ − XⱼXᵢ = 0 for four small motions; the quarter turns carry each to every other |
| Letters and I | eᵢ² = 1 and eᵢeⱼ + eⱼeᵢ = 0; I = e₁e₂e₃e₄ and I² = 1 |
| D² | X₁² + X₂² + X₃² + X₄² |
| D⁻¹ | v/\|v\|⁴ |
| Numbers | Σ (−1)^(a+b+c+f)/\|g\|² over g not 0 is −2.7725887222, which is −4 ln 2 |
| Not from G | the charges ±1; the proof of 4 ln 2 needs the Frobenius step |

<img src="docs/figures/cards/rocksalt4.svg" width="100%" alt="Rock Salt in Four Dimensions">

**In four dimensions the sum closes.** Compared with a direct sum, 31 digits, and the closed form of Borwein and Borwein ([Lattice Sum](https://mathworld.wolfram.com/LatticeSum.html)).

#### Grids of Resistors

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | square: Z² ⋊ D₄ | the same as G | Q(i) | L(s, χ₋₄) |
| 2 | triangular: Z² ⋊ D₆ | the same as G | Q(ω) | L(s, χ₋₃) |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| 4 − Σ and 6 − Σ | −∇²V = J, with differences between neighbours for ∇² | resistance 1 | J, a current in at one point and out at another | 1 |

| From G to D⁻¹ | [Derivation 14](docs/DERIVATIONS.md#14-grids-of-resistors) |
|---|---|
| Commutators | xy − yx = 0 and rx − yr = 0, with ry − x⁻¹r = 0 for the square and ry − x⁻¹y⁻¹r = 0 for the triangle |
| Letters and I | square, letters on x and y: e₁e₂ + e₂e₁ = 0, I² = −1. Triangle, letters on x and xy: e₁e₂ + e₂e₁ = −1, I² = −3/4 |
| D² | S − 4 and ½(S − 6), with S the sum of the neighbours |
| D⁻¹ | D/D² |
| Numbers | the resistance to g is the coefficient of 1 in (2 − g − g⁻¹)/(n − S), with n = 4 or 6. Square: 1/2 to x and 2/π to xy. Triangle: 1/3 to x, 2√3/π − 2/3 to xy⁻¹ and 8/3 − 4√3/π to x² |
| Not from G | nothing; the resistance of one bond sets the scale |

<img src="docs/figures/cards/resistors.svg" width="79%" alt="Grids of Resistors"> <img src="docs/figures/cards/field_i_w.svg" width="19%" alt="Q(i) and Q(ω)">

**Each number is the resistance to the black point.** Compared with [Cserti](https://arxiv.org/abs/cond-mat/9909120).

#### Particle on a Ring, with A = 1/5

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 1 | SO(2) | the full turn of the ring is e^(2πI/5) | Q(√5) | ζ(2s) and L(2s, χ₅) |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| (k + 1/5)² on the character k | −(d/dθ − IA)²ψ = Eψ | A = 1/5 | one point, for the response | 1 |

| From G to D⁻¹ | [Derivation 15](docs/DERIVATIONS.md#15-particle-on-a-ring-with-a-full-turn-of-value-c) |
|---|---|
| Commutators | xᴺ = c and xc − cx = 0, with N without bound |
| Letters and I | e₁² = 1; I = e₁ and I² = 1 |
| D² | x + x⁻¹ − 2 |
| D⁻¹ | e₁·K + e₁∧xK, with K = (1 + x + … + xᴺ⁻¹)/(c − 1), because (x − 1)K = 1. There is no residue |
| Numbers | 4π²/\|1 − c\|², which is 28.56685134 for c⁵ = 1 with \|1 − c\|² = (5 − √5)/2 |
| Not from G | the value c of the full turn |

<img src="docs/figures/cards/ring_a.svg" width="68%" alt="Particle on a Ring, with A = 1/5"> <img src="docs/figures/cards/field_5.svg" width="30%" alt="Q(√5)">

**The character χ₅ tells the ring with 1/5 from the ring with 2/5.** Compared with the direct solution, 30 digits.

### Fluids

#### Slow Flow Past a Cubic Array of Spheres

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 3 | Z³ ⋊ O_h | the same as G | Q(√−m), as for rock salt | as for rock salt, with every sign + |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| k², with D · u = 0 | μ∇²u = ∇p − f, with ∇·u = 0 | viscosity μ | f, the same force at each sphere | ½ |

| From G to D⁻¹ | [Derivation 16](docs/DERIVATIONS.md#16-slow-flow-past-a-cubic-array-of-spheres) |
|---|---|
| Commutators | XᵢXⱼ − XⱼXᵢ = 0 for three small motions; the quarter turns carry each to every other |
| Letters and I | eᵢ² = 1 and eᵢeⱼ + eⱼeᵢ = 0; I = e₁e₂e₃ and I² = −1 |
| D² | X₁² + X₂² + X₃² |
| D⁻¹ | v/\|v\|³, with v the place |
| Numbers | from −D²u + Dp = f and D·u = 0, one force f gives u = ½(f/\|v\| + v(v·f)/\|v\|³); Σ 1/\|g\| over the array, less its mean, is −2.8372974795 |
| Not from G | the condition D·u = 0, the equal forces and the spheres; the sum has no closed form here |

<img src="docs/figures/cards/flow.svg" width="68%" alt="Slow Flow Past a Cubic Array of Spheres"> <img src="docs/figures/cards/field_rocksalt.svg" width="30%" alt="Q(i), Q(√−2), Q(ω), Q(√−5)">

**Spheres that fall together fall slower.** Compared with Hasimoto, J. Fluid Mech. 5, 317 (1959): 1.7601, from 2.8372974795.

### Molecules

#### Molecule at a Half, a Third and a Quarter of a Turn

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 3 | SO(3), at a half turn | SU(2) | Q(i) | L(2s, χ₋₄) |
| 3 | at a third of a turn | SU(2) | Q(ω) | (1 + 2^(−2s)) L(2s, χ₋₃) |
| 3 | at a quarter of a turn | SU(2) | Q(√−2) | L(2s, χ₋₈) |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| l(l + 1) on the harmonics of degree l, in grade 0 | −(ħ²/2J) ∇²ψ = Eψ on the rotations | moment of inertia J | none | 0, −1, −2, … for a warm gas |

| From G to D⁻¹ | [Derivation 17](docs/DERIVATIONS.md#17-rotations-of-a-molecule) |
|---|---|
| Commutators | X₁X₂ − X₂X₁ = X₃, X₂X₃ − X₃X₂ = X₁ and X₃X₁ − X₁X₃ = X₂ |
| Letters and I | eᵢ² = 1 and eᵢeⱼ + eⱼeᵢ = 0; I = e₁e₂e₃, I² = −1, and I commutes with every letter |
| D² | X₁² + X₂² + X₃² + e₁e₂X₃ − e₁e₃X₂ + e₂e₃X₁ = ID − C, with C = −(X₁² + X₂² + X₃²) |
| D⁻¹ | (I − D)/C, because D(I − D) = C |
| Numbers | C = l(l + 1), and the values of −D² are l² and (l + 1)²; the card uses the number part C |
| Not from G | the moment of inertia, the temperature and the nuclear weights, so the shares of hydrogen are not derived |

<img src="docs/figures/cards/molecule.svg" width="68%" alt="Molecule at a Half, a Third and a Quarter of a Turn"> <img src="docs/figures/cards/field_turns.svg" width="30%" alt="Q(i), Q(ω), Q(√−2)">

**The signs of χ₋₄ sort hydrogen gas into two kinds.** Compared with [published shares](https://arxiv.org/abs/quant-ph/0509046) 99.81%, 50.47% and 25.06%; computed 99.82%, 50.62% and 25.07%.

### Nuclear

#### SU(3)

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 8 | SU(3) | the same as G, with centre Z/3 | Q(ω) | ζ(s)L(s, χ₋₃) − ζ(2s) |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| C on each character, in grade 0 | −∇²ψ = Cψ on the group | none | none | none: 4/3 and 3 are levels C |

| From G to D⁻¹ | [Derivation 18](docs/DERIVATIONS.md#18-su3) |
|---|---|
| Commutators | TᵢⱼTₖₗ − TₖₗTᵢⱼ is Tᵢₗ for j = k, less Tₖⱼ for i = l; the 8 small motions are combinations of the Tᵢⱼ ([all 28 commutators](docs/DERIVATIONS.md#18-su3)) |
| Letters and I | for the generators Tᵢⱼ, T₁₁ − T₂₂ and T₂₂ − T₃₃, whose commutators are whole combinations of each other, I² = −1/3, and Q(√I²) = Q(ω) |
| D² | −C + Σ eᵢeⱼ(XᵢXⱼ − XⱼXᵢ) over i < j = C′ − 2C − 3, with C = −Σ Xᵢ², and C′ the same number for the states and the letters taken together |
| D⁻¹ | −D/(2C + 3 − C′) |
| Numbers | the values of −D² are 13/3, 7/3 and 1/3 on the character of dimension 3, and 9, 6, 3 and 1 on that of dimension 8. On the trivial character D = 0. The card uses the number part C, 4/3 and 3 |
| Not from G | nothing; half of each motion sets the scale |

<img src="docs/figures/cards/su3.svg" width="68%" alt="SU(3)"> <img src="docs/figures/cards/field_w_su3.svg" width="30%" alt="Q(ω)">

**The states of SU(3) have the L-function of the triangular drum.** Compared with the [Particle Data Group](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-qcd.pdf): 4/3 and 3.

**The residue is not 1 when G does not commute.** Take a closed surface with two independent cycles that carry a and b in G, and one point left out. The Cauchy formula leaves a single residue at that point,

a b a⁻¹ b⁻¹,

which is 1 exactly when a and b commute. The conductor counts the independent solutions that the residue changes. It is 0 for the trivial character and at least 2 for every other irreducible character of SU(3), when the words in a and b are dense in SU(3). The residue and the conductor are proved in [OneResidue.lean](lean/OneResidue.lean) and [Conductor.lean](lean/Conductor.lean). For a finite G, a residue that is not 1 means that the extension made by the solutions of Dψ = 0 is ramified at the point, by Riemann's existence theorem. The same reading for SU(3) is a conjecture ([details](docs/SEARCH.md#gauge-is-galois-and-the-residue-is-the-commutator-24-december-2026)).

**The rank drops from 2 to 0 at once.** Take A₁ = aT₁ and A₂ = aT₂ in the doublet of SU(2), which SU(3) contains. Here m² is the least value of D·D, without the curvature.

| a | Rank of [A₁, A₂] | m |
|---|---|---|
| 1 | 2 | 0.5 |
| 0.1 | 2 | 0.05 |
| 0.01 | 2 | 0.005 |
| 0 | 0 | 0 |

The mass m = a/2 decreases with a and is 0 only at a = 0, where A₁ and A₂ commute. The rank does not decrease with a. It stays at 2 for every a ≠ 0 and is 0 at a = 0.

The rule [A₁, A₂] = iA₃, in cyclic order, fixes the scale, because it holds for tA only at t = 0 and t = 1. The mass then jumps as well: m² = (d − 1)/2 for the irreducible solution of dimension d, which is 0 for d = 1 and at least 1/2 for every other d. This is proved in [Size.lean](lean/Size.lean), with the rule as an input ([details](docs/SEARCH.md#the-rule-that-fixes-the-size-24-december-2026)).

**Conjecture.** For SU(3), D itself fixes the scale of A, and the mass is not 0 because the residue is not 1.

### Gravity

#### Orbit About a Black Hole

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 4 | the translations of time × O(3) × the reversal of time | the same as G | none for this orbit | that of the orbit curve, 57.c between 13M and 5M |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| not reached; the equation is an input | d²u/dφ² + u = M/L² + 3Mu², with u = 1/r | mass M, angular momentum L | the mass, M/L² | 1 |

<img src="docs/figures/cards/orbit.svg" width="100%" alt="Orbit About a Black Hole">

**The L-function gives the angle of one lap.** Compared with the formula of Darwin, Proc. R. Soc. A 249, 180 (1959), and for Mercury, 42.98″ per century, Nobili and Will, Nature 320, 39 (1986).

#### Expanding Universe of Matter and a Constant Λ

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 4 | E(3), the motions of flat space | the same as G | Q(ω) | that of y² = x³ + Ωₘ²Ω_Λ, a twist of 36.a |

| −D² | Governing Equation | Constants | Source | s |
|---|---|---|---|---|
| not reached; the equation is an input | (da/dt)² = H₀²(Ωₘ/a + Ω_Λ a²) | H₀, Ωₘ, Ω_Λ | matter and Λ | 1 |

<img src="docs/figures/cards/universe.svg" width="68%" alt="Expanding Universe of Matter and a Constant Λ"> <img src="docs/figures/cards/field_w.svg" width="30%" alt="Q(ω)">

**Light can cross only so much space, ever.** Compared with the formula of [Coquereaux](https://arxiv.org/abs/1411.2192), and for the age [Planck](https://arxiv.org/abs/1807.06209), 13.797 ± 0.023 billion years.

### What Follows From G

| Follows From (G, d) | Systems |
|---|---|
| field and L-function | the ring of masses, both drums, heat, both grids of resistors, graphene, the ring with A = 1/5, the molecule, SU(3) |
| field; the L-function is from the earlier record and agrees | the checkerboard, rock salt in three and four dimensions, caesium chloride, the flow past spheres, the electron with and without a field |
| neither; both are from the earlier record and agree | the vortex lattice |
| D²; the field and the L-function are from the earlier record | the three cubic crystals |
| neither, and no D is known yet | the orbit, the universe |

| Systems | Assumptions and Outside Inputs |
|---|---|
| electron, graphene, the crystals | translations between nearest atoms only; for the simple and face-centred crystals, the pair of elliptic curves from known theory |
| vortex lattice | one unit of field for each vortex |
| molecule | the measured rotational constant and the nuclear weights 1 and 3 |
| heat, rock salt, caesium chloride, flow | Poisson summation over the characters |
| orbit, universe | Einstein's equation; for the universe also flat space, no radiation, and the measured Ωₘ, Ω_Λ and H₀ |

| Prediction Made Before Its Check | Result |
|---|---|
| Q(ω) for the triangular grid of resistors | held: the resistances contain √3/π, where those of the square grid contain 1/π |
| the fields of the cubic crystals at three further energies: Q(√−2), Q(ω), Q(√−7) | held at all three |
| no twist in the density of states of the square crystal, where both characters turn | held at the energies 1, 2 and 3 |

## Systems Under Test

In these systems one or more steps of the chain are open. Known values that were already reproduced are stated.
The groups are those of the computed systems.

| # | System | Derivative D | Known Result to Match | Reached So Far | Open Step |
|---|---|---|---|---|---|
| | **Materials in Two Dimensions** | | | | |
| 11 | Kagome crystal | ∇ with the wells of the atoms | the flat band | the band, with Q(ω); an elliptic curve at a general energy | a published constant at a general energy |
| 13 | Ising magnet | the characters of the group Z/2 at each atom | the critical temperature of Onsager, 2.2691853142 | T_c = √2/L(1, χ₈), 25 digits, with Q(√2) | that the transition is unique |
| | **Materials in Three Dimensions** | | | | |
| 15 | Silicon | ∇ with the wells of the atoms | the measured band energies | the numbers of states | the energies |
| | **Electromagnetism** | | | | |
| 18 | Hydrogen atom | ∇ + A on a spinor, in the form of Hestenes | levels −1/2n² with n² states; the fine structure | both, and the [published energies](https://arxiv.org/abs/1506.01885) from Z = 1 to 110, which contain √((j + ½)² − α²) | an L-function for the energies |
| 20 | Photon | ∇ in four dimensions | k² = 0 with two states | both, from the action | a constant to compare with its L-function |
| | **Nuclear** | | | | |
| 19 | Oscillator in three dimensions, and bands of light nuclei | D on SU(3) | 1, 3, 6, 10 states per level; the band of ²⁰Ne | the levels; Q(√2), Q(√5) and Q(√3) at a quarter, a fifth and a sixth of a turn; the spins 0, 2, 4, 6 and 8 of the band | a published value at a turn; the spacing of the band, which the present form does not reproduce |
| 21 | Gauge field on a surface | D on SU(2) and SU(3) | the exact partition function as a sum over characters | ζ(2g − 2) for SU(2) with g handles, 20 digits | the surface, which comes from topology |
| 22 | Running of the gluon coupling | ∇ + A | −11n/3 for SU(n) | 11n/3 as a coefficient of D², for n = 2 to 8 | the sum over all fields |

A system moves to the cards above when its extension and L-function come from the characters and a known value is
matched with no step open. Earlier results on some of these systems, obtained by counting on a mesh, are in
[docs/RESULTS.md](docs/RESULTS.md) and [NOTES.md](experiments/mesh_lfunction/NOTES.md), and the approaches that failed
are in [TRIED.md](experiments/mesh_lfunction/TRIED.md).

The steps for each system are those of [docs/CHAIN.md](docs/CHAIN.md). The predicted extension is recorded before
anything is counted. The systems were computed through an earlier form of the chain, which started from the action and
its derivative D, and the table of systems under test keeps its terms. That form, with the earlier table of the
computed systems, is kept at the end of [docs/RESULTS.md](docs/RESULTS.md).

## Exploration Directions

1. The systems under test, one open step at a time.
2. The partition function and the expectation values of a system, built from the factors of the primes.
3. The gauge field of SU(3) and its extension ladder, described below.
4. Gravity: the orbits of the spinning (Kerr) mass, whose innermost stable orbit has a Galois group S₄ containing Q(ω), and the derivative of the Kerr field itself.
5. Crystal nets: the 55 fields Q(√D) that no net has reached, and the six constants without a formula.
6. Interacting QED on a cell of four sites of the mesh of four dimensions.
7. Real materials: whether materials with one L-function share a measured curve.
8. The step from D² to the field for the three cubic crystals.
9. The materials of the round of 24 December 2026, taken again through (G, d).

The plan of the search is in [docs/SEARCH.md](docs/SEARCH.md).

### The Gauge Field of SU(3) and Its Extension Ladder

The rotations of spacetime and the rotations of SU(3) each give an extension of Q, and the two together give a third.

```
                      Q(i, ω)                 the 12th roots of 1: both rotations together
                    /    |    \
                Q(i)   Q(√3)   Q(ω)
           rotations   stretch   rotations
          of spacetime            of SU(3)
                    \    |    /
                         Q                    the gauge choices
```

![The primes modulo 12, coloured by the field in which they split](docs/figures/clock12.svg)

The results are for one copy of the group. The full record is in the last section of [docs/RESULTS.md](docs/RESULTS.md).

| Object | Rotations of SU(3), Q(ω) | Rotations of Spacetime, Q(i) | Basis |
|---|---|---|---|
| Vacuum | √−3, the prime where the two roots coincide | 1 + i, the same | exact |
| Gauge choices | rational numbers times the units | the same | exact |
| Energy D² | norm(β) − 1, for the character √−3 β | (norm − 1)/2 | exact |
| First state above the vacuum | the gluon's character, D² = 3 | the bivector, D² = 2 | |
| Sum of D over one class of characters | η(3z)⁸ | η(4z)⁶ | compared for the first 2,500 terms |

| Further Result | Basis |
|---|---|
| Frobenius at p keeps ω for p = 1 and swaps it for p = 2 modulo 3, which gives ζ(s)L(s, χ₋₃) | exact |
| A wave on Q(i, ω) has three frequencies: j₄ (spacetime), j₃ (SU(3)) and N (stretch), with N + j₄ + j₃ even | a wave does not see the unit (1 + √3)/(1 + i); compared numerically |
| The two sums of D multiply, prime by prime, into one wave of Q(i, ω) | compared at the primes from 5 to 2,500; not proved |
| The product of two characters shifts the whole number of one by the terms of the other | the rule for products of characters |

**A possible mass gap, by hand.** The vacuum is √−3 times 1, with D² = 1 − 1 = 0, and the gluon's character is √−3
times 2, with D² = 4 − 1 = 3. Nothing lies between: no number of Q(ω) has norm 2, and norm 3 gives √−3 · √−3 = −3,
which is rational and so gauge. Whether this is the gap of the field in four dimensions is open. The test is the
seven ratios of states measured in simulations of the gluon field.

## Repository Layout

| Folder | Contents |
|---|---|
| [kb](kb/) | The knowledge base: systems by area of physics ([INDEX.md](kb/INDEX.md)) and by L-function ([LFUNCTIONS.md](kb/LFUNCTIONS.md)), and the counting techniques ([COUNTING.md](kb/COUNTING.md)). |
| [route](route/) | The code that takes a planar system through the chain and writes the knowledge base. |
| [mining](mining/) | One folder for each agent run, and the list of pieces found to date ([CARDS.md](mining/CARDS.md)). |
| [experiments/mesh_lfunction](experiments/mesh_lfunction/) | Scripts ([index](experiments/mesh_lfunction/INDEX.md)), measured results ([NOTES.md](experiments/mesh_lfunction/NOTES.md)), and the approaches that failed ([TRIED.md](experiments/mesh_lfunction/TRIED.md)). |
| [docs](docs/) | The chain and the translation of a standard equation into it ([CHAIN.md](docs/CHAIN.md)), the plan of the search ([SEARCH.md](docs/SEARCH.md)), the detailed tables and the earlier sections of this page ([RESULTS.md](docs/RESULTS.md)), and the article [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) with an [interactive figure](docs/lfunction/waves.html). A separate note, [The Intelligence Net](docs/intelligence_net/README.md), treats a model written into matter as a code with costs. |
| [archive](archive/) | Earlier work: hardware from algebras, integer rotors, a learning-cell chip, and two [earlier threads](archive/docs/lfunction_threads.md) of the L-function work. |

```sh
pip install -r requirements.txt       # numpy, scipy, mpmath, sympy, cypari, psycopg2-binary, numba, ase
python3 -m route fetch                # download the RCSR files into data/rcsr (not kept in git)
python3 -m route build                # run every system through the chain and rewrite kb/ (about 3 minutes)
python3 -m route check                # rebuild in a scratch folder and report every entry that differs
```

## Citation and Licence

The repository is archived on Zenodo under the DOI [10.5281/zenodo.24902116](https://doi.org/10.5281/zenodo.24902116), which
resolves to the latest version. The citation is in [CITATION.cff](CITATION.cff). The licence is MIT, in [LICENSE](LICENSE).
