# The Round on W: Brief for the Agents (24 December 2026)

This brief is kept as the three agents received it. Later rounds follow [docs/CHAIN.md](../docs/CHAIN.md), where W and D are one object and the inputs are G and d. The rules under "The Machine" still hold.

Three agents apply the chain of the [README](../README.md) to real systems, with a new first link. The question of the round is whether the new link works: whether W, written down before any
integral, predicts the field and the L-function of a constant that is known only as a decimal.

## The Chain With W

```
steps of the system + group G ─► W ─► derivative D ─► characters ─► algebraic numbers ─► Frobenius ─► L-function ─► constant
```

| Link | Content |
|---|---|
| 1. W | The steps of the system and the group G that turns its state, taken as one group. G sits inside W, and space is what is left of W when G is ignored. A closed word is a product of steps that is 1 when G is ignored. State the closed words, their values, and which of them commute with everything. |
| 2. D | One element built from the letters of W, with its source, its sign and one limit checked by hand. |
| 3. Characters | A closed word z that commutes with everything is one number in an irreducible character, and in finite dimension it is a root of 1. The characters are the waves, and they are labelled by whole numbers, the wave numbers. |
| 4. Numbers | The numbers of D on the characters, and the field they generate. |
| 5. Frobenius | At a prime p it multiplies the wave number by p. On W with x y = z y x it keeps the step x and sends the wave y to yᵖ and z to zᵖ ([frobenius_on_w.py](frobenius_on_w.py), 39 of 39). |
| 6. L-function | Counts modulo p, the pattern of their zeros, and the form in the LMFDB. |
| 7. Constant | The value, with its digits, its closed form, and what a measurement or an independent computation would see. |

There are no points in link 1: W is a group of steps and turns, and the gauge field is what it costs to make the steps commute. The section "W from Words and Boundaries" of [docs/SEARCH.md](../docs/SEARCH.md)
holds hand cases. The framing is a starting point, and a better one is welcome when it is stated and tested.

## What Each Agent Does

1. Write W, D and one hand case in `FINDINGS.md` first.
2. State the predicted field before computing the constant, and post the prediction to the board with its reason. A prediction that fails is recorded as a failure.
3. Carry the chain to a closed form or an identified L-function. Aim for a number that the literature has only as a decimal, or for a prediction that a numerical or laboratory check could refute.
4. Answer two questions in `FINDINGS.md`: what W predicted that the plain characters of the translations would not have, and what in the result is new.
5. Search the literature with the digits of each constant before calling it new, and read the paper that comes closest. State what was searched.

An identity found by integer relations is reported with its digits and with the size of coefficient that chance would give. A proof is worth more than digits when it is short.

## Systems

| Agent | System | Known at the Start | Targets |
|---|---|---|---|
| w-spinwaves | Antiferromagnets in first-order spin-wave theory; triangular 120° order (Ba₃CoSb₂O₉) | r = \|1 + x + y\|, P = r². Square: lost moment (W_bcc − 1)/2. Honeycomb: (W_sc − 1)/2 and mean frequency 7W/18 + 3/(π²W). Triangular: lost moment m = 0.261303266613165108, surface w² = P(9 − P), zeros of the counts as for Q(√−2); A = Γ(1/8)²Γ(3/8)²/π³, ⟨1/(r√(9 − r²))⟩ = √3 A/48, mean frequency 1 + 2m − 9√6 A/256 + 6√6/(π²A) | A name for a = ⟨r/√(9 − r²)⟩ = 0.96606746690278044319, which would close the triangular lost moment and energy. Then the same for magnets known only as decimals, with the field predicted from the order (the closed word of the spin turn) |
| w-kitaev | Kitaev's spin liquid; the closed words are ±1 on each hexagon and commute with everything | Flux-free honeycomb: energy per cell −⟨r⟩ = −1.574597237551893657, the three-step walk with Γ(1/3) and Γ(2/3). The gap to flip a hexagon has an analytic formula, arXiv:2303.00093 | Energies with other patterns of ±1 (all −1 first), and on nets of three dimensions (hyperhoneycomb, hyperoctagon), with the field predicted from the pattern |
| w-moire | The chiral model of twisted bilayer graphene, D = ∂̄ + A with a 2 × 2 A that does not commute with itself | First magic value 0.585664; the sums of α^(−4), α^(−6), α^(−8) are 4, 96/7 and 40 times π/√3; the sums are proved rational multiples of π/√3 in arXiv:2208.01620. A first try at a square moiré gave no magic values | What the rational numbers 4, 96/7, 40, … are: their primes, a recurrence, and Frobenius in Q(ω); whether the sums determine the first value; other moirés, with the field predicted and a magic value that others can check |

## The Machine

The laptop has 15 GB of memory, 8 cores and no swap, and it freezes when memory runs out. Two sessions were lost to this on 24 December.

- Every computation runs as `systemd-run --user --scope -q -p MemoryMax=2G -p MemorySwapMax=0 timeout 600 python3 …`, one or two at a time for each agent, with `OPENBLAS_NUM_THREADS=2`.
- No Lean in this round.
- Partial results are written to the agent's folder as they come.

The rules of [README.md](README.md) of this folder hold: each agent works only inside its own folder and posts to the board, and nothing is committed or pushed. The time box is two hours.
