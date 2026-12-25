# lfunctions

L-functions of physical systems. The goal, in the user's words (2026-12-18): "use numerical exploration of
physical systems to find and classify L functions to assist with material research." Claude does most of the
work and the user steers. [README.md](README.md) has the background and the results so far.

## The guiding conjecture

The user's picture (2026-12-18): "I've always imagined a new, expanded periodic table of elements. Like, periodic
table meets standard model from L function phase diagrams." The conjecture is that the L-functions of physical
systems form such a table, and that the phase diagram of each system is read from its L-functions. The
[README](README.md) lists the parts of the conjecture and the state of each.

The purpose, in the user's words (2026-12-18): "We have a known periodic table of elements and standard model
that's used for materials. If we expand into more exotic matter/energy regimes, can we discover new structures
useful for a general chemistry?" The exotic regimes here are plasmas, nuclear matter, the electroweak and strong
fields, and made-up theories in d = 5, the conformal algebra. A row from one of them is compared with the rows of ordinary matter,
and anything without a counterpart there is recorded as a candidate new structure.

The search (user, 2026-12-18): "let's find L-functions for physical systems (I'm especially thinking nuclear in
4D, possibly 5D CGA), try to identify new 'elements'. I'm guessing symmetry breaking by energy level splits
regions. The normal periodic table is room temperature standard QM. Maybe really cold is like another region for
superconductors with a different periodic table. Then really high energies get into exotic things like plasmas
and gravity." [docs/SEARCH.md](docs/SEARCH.md) holds the working picture: the axes of the table, the pieces of L-functions
as candidate elements, three ways to attach an L-function to a model (by states, by equation, by value), the
energy scales as the places to look, the card for each piece, and the method.

The axes of the table are the geometry of a system and its group (agreed with the user, 2026-12-19). Every
regularity measured so far is geometric: the dimension d, odd or even, the special values, the group.
The energy ladder is the list of places to look for systems. A rung is a label of how a system is read, and one
equation can be read on several rungs.

The task (user, 2026-12-18): "find L function and s patterns with the toolbox of Frobenius, Galois, characteristic
equations, differential operator stencils from GA/GC, etc. along the energy ladder. Take a crack at gravity, 5D
CGA if they want." A pattern in s is a regularity along s as the rung changes: values at whole numbers, zeros at
the centre, the sign of the mirror symmetry, where the strip lies. Gravity and d = 5 are open to any agent
that wants them, and no setup is prescribed for either.

The objective (user, 2026-12-18): "the idea is to use system symmetries and the Langlands/Galois/Frobenius etc
toolbox to discover a generalized periodic table." An agent names the symmetry group of its system, and each piece
of an L-function is labelled by how it transforms under that group. A piece with no counterpart among the pieces
already found is a candidate new element.

The L-function toolbox (user, 2026-12-18) is the name for these tools taken together: Langlands, Galois groups,
Frobenius, characteristic equations, and geometric algebra and calculus. Agents use any
of it, and they are free to go outside it (user: "feel free to get creative if they find something good").

That picture is a starting point and not a set of rules (user, 2026-12-18: "don't get too strict. If agents come
up with good, clever ideas, let's be open to them"). An agent with a better attachment, card, ordering or model
says so, tries it, and reports it with the same care as any other result.

Every agent that works on a system serves this goal, and does three things for the system.

| Task | What is recorded |
|---|---|
| Fill the row | the family first: its equation with the parameter, the degree (numbers per prime) and their size, the group, and the transitions; then the conductor and the rank at the values of the parameter that were counted |
| Test the parts | for each part of the conjecture that applies to this system (degree, transitions, conductor, fingerprint, values, rank, group, prediction): whether the system supports it or contradicts it |
| Look for a prediction | a transition or a property read from the row before it is computed or measured directly, then checked |

The entry of the table is the family, which is the equation with its parameter (agreed with the user,
2026-12-18). The L-function at one value of the parameter depends on the arithmetic of that value. The square net
has conductor 15 at energy 5 and conductor 450,590,150,010 at energy 5.001, and the physics is the same at both.
An agent therefore counts at about ten values of the parameter, which is an estimate of what identifies a family,
and spends the rest of its counting on new groups, dimensions and closed words. A longer scan along the parameter
is run for one of two stated purposes: to test a rule on many cases, or to look for zeros at the centre.

A part that fails for a system is a result. It is recorded with the system and in `TRIED.md`, and it is not
explained away. A regularity counts as measured only with the number of cases that pass and the number tried.

## How to respond

- Short replies in plain language: a few sentences or one small table, main point first. Long,
  dense replies kill the flow of a session (user, 2026-12-06).
- Be concise. Show, don't tell: prefer a diagram, table or short example to paragraphs.
- Write proper declarative sentences, in replies and in the README alike. No slogans, no tagline openers,
  no imperatives (user, 2026-12-18).
- State results with confidence, in replies and in documents. The evidence (digits, cases passed of cases tried)
  is stated once beside the result. No apologetic or defensive wording around it, and open items are written as
  next targets (user, 2026-12-19). A failed check or a step that did not happen is still reported, plainly and
  once.
- Headings are in title case (user, 2026-12-19).
- Documents are written in formal language: complete sentences, no promotional phrases such as "the results are
  in". The README states the conjectures, the results and the exploration directions under those headings, and its
  example section is headed "Example" (user, 2026-12-19).
- Plain, educated explanations. Assume graduate-level mathematical physics; do not assume
  specialist jargon without a one-line definition.
- Explain with a worked case that can be checked by hand, not by pointing to papers.
- Offer new ideas and disagree when warranted; nothing here is dogma.
- Plan systematically when a task has many variables: list them, show how they depend on
  each other, then narrow.
- Report only measured numbers as results. Label estimates as estimates.

## The Chain for One System

```
(G, d) ─► metric ─► geometric algebra, I ─► D ─► D² ─┬─► D⁻¹ ─► constant
                                                     └─► characters ─► Frobenius ─► L-function ─► constant
```

The goal of the work on a system, in the user's words (2026-12-24): "I want them working from group theory reasoning - forget meshes, lattices, standard methods. The goal is to port standard results into the group/number
theory language."

Every system is taken through this chain. [docs/CHAIN.md](docs/CHAIN.md) states it, with a case by hand, the way a standard formulation is translated into it, the rules with their
evidence, and what is recorded. An agent reads it before it starts.
The worked case of the rotations in three dimensions and the spherical harmonics is the model for every system: one heading for each step, and each step derived from the one before (user, 2026-12-24). The README carries the short form.

- The only inputs are the symmetry group G, given by its generators (translations as well as turns) and their commutators, and the number d of directions it acts on. The commutators fix the metric.
- A direction is a label for a neighbour among the group elements. Directions are not assumed to be at 90 degrees; the symmetry fixes the angle, and the metric records it (user, 2026-12-25).
- The metric gives the group geometric algebra: one letter eᵢ for each direction, and the pseudoscalar I. I² is computed from the metric and is not set to −1 (user, 2026-12-25).
- The group geometric derivative acts on sums of group elements: D f = Σ eᵢ ∧ (xᵢ − 1)f + eᵢ · (1 − xᵢ⁻¹)f, with one letter eᵢ for each translation xᵢ. The condition that G leaves D² unchanged fixes the products eᵢeⱼ + eⱼeᵢ. There are no reciprocal letters (user, 2026-12-25). Movements are differences of group elements, and not partial derivatives on a space.
- The Cauchy formula is D⁻¹ = D/D². The name W is kept for the group of words in the letters of G, as on the cards of the README. Text of 24 December 2026 and earlier also uses W for the Cauchy formula.
- The chain has two branches after D² (user, 2026-12-25). D⁻¹ gives constants, and it needs neither characters nor Frobenius. The other branch goes through the characters of G to the L-function.
- A character of G replaces its elements by numbers, with c(gh) = c(g)c(h), and D² then takes a value. Matrices take the place of the numbers where the elements do not commute. The equation D² = v selects characters, Frobenius at p permutes them by x → xᵖ, and the L-function records the permutations over all the primes. The sign χ(p) in an L-function describes the permutation at p and is not a character of G.
- Boundary and coboundary are one thing, joined by the geometric product of Hestenes. The field is not split into dA + A∧A.
- A standard result is what the chain has to reproduce. It is used to find G and d and to check D². Its method and its vocabulary are not carried along the chain: no meshes, no lattices, no
  perturbation theory, no diagonalisation of a Hamiltonian as a step.

## The Route Code

The code in `route/` was written for an earlier form of the chain, on plane nets, and it still builds the knowledge base. It is a record and not a method for new work. An agent uses only its counting and
identifying modules, `count.py`, `frobenius.py` and `identify.py`.

| Stage | What happens |
|---|---|
| 1. Cells | The system's lattice is taken as vertices, edges, faces and volumes, from a dataset where one exists. |
| 2. Equation | The field and the operator are placed on the cells. Step factors turn this into one whole-number equation, with the energy or temperature as a parameter. |
| 3. Family | The equation is studied along the parameter, and the values where it degenerates are found. |
| 4. Frobenius | Solutions are counted modulo p. Each prime gives a characteristic equation, and the spread over primes gives the group. |
| 5. Identify | The numbers are looked up in the LMFDB. An unknown L-function is recorded as new. |
| 6. Read | Values at each s are compared with direct sums on the mesh: phases, free energies, exact solutions. |

## Working Rules

Roles. Geometric algebra gives the metric, the letters, I and D from the group. The Langlands tools work on D²: Galois groups, Frobenius, characteristic equations. Materials datasets supply the
standard results to reproduce.

Themes to name when proposing or reporting a step: GA, GC, primal/dual, Langlands, Fourier, Galois.

Time is not special: it is one of the d directions, and the metric carries its sign.

Before counting, state how D² follows from the group, and check its sign and one simple limit against the standard result. Before building
in a new direction, check the literature and report one-line verdicts.

## Where things are

| Path | Contents |
|---|---|
| [route](route/) | the shared code, one module per stage: `nets` (1), `equation` (2), `family` (3), `frobenius` (4), `identify` (5), `read` (6); `systems` lists the systems by area, `kb` writes the entries, `report` writes the index pages |
| [kb/COUNTING.md](kb/COUNTING.md), [route/count.py](route/count.py) | the counting techniques (ways to count modulo primes without plain enumeration) and the code for them; agents read the first before they count |
| [mining](mining/) | one folder per agent and model: findings, the row of the table, scripts; `mining/README.md` holds the layout and the rules |
| [mining/CARDS.md](mining/CARDS.md), `mining/cards.py` | the cards: every piece of an L-function found so far, one row each, written by the script |
| [kb](kb/) | the knowledge base: `INDEX.md` by physics area, `LFUNCTIONS.md` by L-function, one JSON entry per system and per family; `README.md` describes an entry |
| [experiments/mesh_lfunction](experiments/mesh_lfunction/) | earlier scripts (`INDEX.md`), measured results (`NOTES.md`), what was tried and failed (`TRIED.md`) |
| [docs/CHAIN.md](docs/CHAIN.md) | the chain that every system is taken through, and the translation of a standard formulation into it; agents read it first |
| [docs/SEARCH.md](docs/SEARCH.md), [docs/RESULTS.md](docs/RESULTS.md) | the plan of the search (the axes of the table, the cards, the directions, the mass gap) and the detailed tables of results; the README holds the short version of both |
| [docs/lfunction](docs/lfunction/) | the article and working notes; its own `CLAUDE.md` holds the article's rules |
| [docs/intelligence_net](docs/intelligence_net/) | a note apart from the search (user, 2026-12-22): a model written into matter as a code with costs, the language of node, wire and rewrite, the matched-medium conjecture, and `cost_code.py` |
| [archive](archive/) | earlier hardware, rotor and chip work, with its own `CLAUDE.md` |

Systems are classified by physics area (user, 2026-12-18): QED, electroweak, strong, nuclear, Ising models,
semiconductor, plasmas. QED, electroweak and strong are taken in d = 4 with the signs of
spacetime, with no lower-dimensional or scalar stand-ins (restated without the mesh on 2026-12-24). Made-up theories in d = 5, the conformal algebra, are also in scope, and so is gravity.
For the knowledge base, a plane system is added in `route/systems.py` and the knowledge base is rebuilt. Entries are never edited by hand.
There are no unit tests. `python3 -m route check` recomputes every entry and reports what changed.

## Commands

```sh
pip install -r requirements.txt       # numpy, scipy, mpmath, sympy, cypari, psycopg2-binary, numba, ase
python3 -m route fetch                # download the RCSR files into data/rcsr (not kept in git)
python3 -m route build                # run every system through the six stages and rewrite kb/ (about 3 minutes)
python3 -m route build --no-rcsr      # the built-in nets only (about 1 minute)
python3 -m route check                # rebuild in a scratch folder and report every entry that differs
make -C docs/lfunction                # build the article (needs lualatex)
```

## Datasets

| Dataset | Use |
|---|---|
| LMFDB | identifying L-functions and curves by label, through its public read-only database copy (`route/identify.py`); its web interface refuses automated requests; answers are cached in `kb/cache` |
| RCSR (`rcsr.net`) | crystal nets with their tilings: all four kinds of cell |
| JARVIS-WTB | hopping models of real materials |
| Materials Project, AFLOW and others (OPTIMADE) | structures, bands, densities of states |

## Git

The user pushes straight to `main`. Commit and push only when asked.
