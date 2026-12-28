# Waves, Frobenius and the Partition Function

Written on 27 December 2026. The conjecture is the user's. The tables are checked by
[waves_frobenius.py](../experiments/mesh_lfunction/waves_frobenius.py).

## The Conjecture

D is a rule at one site, and it gives the characters, which are the kinds of waves the system can have. When each of the d
directions is divided into N sites, N waves are allowed along it. Frobenius at a prime p shuffles the characters and
so divides the waves into cycles. The cycles are a combinatorial pattern, and counting with them gives a partition function.

The conjecture is that this holds for a physical system given by G, d and the coefficients n: its partition function and
its L-function are two counts of one set of waves.

| Count | Sites | Value of D² |
|---|---|---|
| partition function | one large N | all values |
| L-function | p − 1 and its extensions pᵏ − 1, for every prime p | one value, taken modulo p |

## The Rule at One Site

For two commuting directions with e₁² = 1 and e₂² = n,

−D² = (2 − x − 1/x) + n(2 − y − 1/y).

The coefficient n enters here and nowhere else.

## The Waves on N Sites

N sites in a ring mean xᴺ = 1 and yᴺ = 1. The number of waves at each value of −D² is:

| Value | 0 | 2 | 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|---|---|
| n = 1, 2 × 2 sites | 1 | | 2 | | 1 | | |
| n = 1, 4 × 4 sites | 1 | 4 | 6 | 4 | 1 | | |
| n = 2, 2 × 2 sites | 1 | | 1 | | 1 | | 1 |
| n = 2, 4 × 4 sites | 1 | 2 | 3 | 4 | 3 | 2 | 1 |

With a letter q that marks the value, Z = Σ N(v) qᵛ. Since x and y commute, Z = z(q) z(qⁿ), where z is the count for one
direction. For the long waves on many sites, with values in units of the smallest one along x, z(q) = 1 + 2q + 2q⁴ + 2q⁹ + …, and

- n = 1: Z = 1 + 4q + 4q² + 4q⁴ + 8q⁵ + …
- n = 2: Z = 1 + 2q + 2q² + 4q³ + 2q⁴ + 4q⁶ + …

The coefficient of qᵐ, divided by 4 for n = 1 and by 2 for n = 2, is the coefficient of 1/mˢ in the L-function ζ(s)L(s, χ),
where χ(p) is 1 when Frobenius at p keeps I = e₁e₂, with I² = −n, and −1 when it changes its sign.

## Frobenius Shuffles the Waves

If xᴺ = 1, then xᵖ satisfies the same equation. For p not dividing N, Frobenius therefore permutes the waves. On five
sites, Frobenius at 2 sends x → x² → x⁴ → x³ → x and exchanges the two values (5 ± √5)/2 of −D². Frobenius at 11 keeps every wave.

The waves that Frobenius at p keeps satisfy xᵖ⁻¹ = 1. They are the waves on p − 1 sites, and the numbers 1, …, p − 1 modulo p are
these waves. Modulo 5 they give 2 − x − 1/x = 0, 2, 2, 4, the same list as the waves on four sites.

## The Cycles Are Necklaces

On pᵏ − 1 sites the number of a wave has k digits in base p, and Frobenius rotates the digits. A cycle is a string
of digits up to rotation, which is called a necklace. For p = 2 and seven sites:

| Cycle | Digits |
|---|---|
| 0 | 000 |
| 1 → 2 → 4 | 001 → 010 → 100 |
| 3 → 6 → 5 | 011 → 110 → 101 |

A ring of N sites lies inside a ring of M sites when N divides M, and its cycles are kept.

| Sites, p = 2 | Cycles of Length 1, 2, 3, 4 |
|---|---|
| 1 | 1, 0, 0, 0 |
| 3 | 1, 1, 0, 0 |
| 7 | 1, 0, 2, 0 |
| 15 | 1, 1, 0, 3 |

## The Partition Function of the Cycles

Let every cycle occur any number of times, and let T mark its length. The count of all collections is

∏ 1/(1 − T^length), with one factor for each cycle.

When n is a whole number, D² of (xᵖ, yᵖ) is the p-th power of D² of (x, y) modulo p, so the waves with one whole value of D² form
complete cycles. The product over those cycles gives the factor of the L-function at p. By hand for x + 1/x + y + 1/y = 1 at p = 11, there are
12 waves on 10 × 10 sites. With the 4 points at infinity this is 16 = 11 + 1 + 4, so a = −4 and the factor is 1/(1 + 4T + 11T²).
The cycles of length 2, on 120 × 120 sites, give the same a.

The coefficient n leaves the cycles of the waves as they are. It decides which cycles have a given value of D².

## What Is Known and What Is Conjectured

| Statement | State |
|---|---|
| Frobenius permutes the waves on N sites, and its cycles on pᵏ − 1 sites are necklaces | elementary, shown above |
| the product over the cycles with one value of D² gives the factor at p | the zeta function of Artin and Weil, for commuting x and y |
| the coefficients of Z and of the L-function agree for the long waves | shown for n = 1 and 2; for n = 5, Z alone has no product over the primes |
| the same for a physical system with its measured coefficients, and for G that does not commute | the conjecture |

A measured coefficient that is not a fraction has no value modulo p. How Frobenius acts there is the first open question.
The second is the form of the cycles when the characters are matrices.
