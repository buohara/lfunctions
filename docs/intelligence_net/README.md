# The Intelligence Net: A Note for Chip Algebra

A model that writes and trains itself into matter is described here in one language, with no division into
hardware and software. The model is a universal predictive compressor: it makes its own tokens for any stream,
predicts, and rewrites itself by the cost that comes back. The note records a conversation of 22 December 2026,
the literature that was checked, a conjecture, and a first numerical check. The script is
[cost_code.py](cost_code.py).

## The Idea

The idea is the user's, in five statements of 22 December 2026.

- "With models getting better and updating themselves, I think they'll be able to write and train themselves
  directly into circuitry. They'll probably be able to write their own information process crystals. In some
  sense, I think this is sampling into unknown distributions, and writing an optimal kind of probability code into
  circuitry."
- "I keep thinking there must be a direct language for this. Stop thinking HW vs SW. Just, intelligence net
  language."
- "I might even question the bit as information unit premise. I think there's the physical representation of
  information and its communication."
- "I've been thinking about models as predictive compressors. I think any data stream can be tokenized, so I feel
  like there must be a universal language for predictive compression, and it has something to do with entropy,
  probability, and attention as a feedback mechanism for figuring out what is useful for predictions."
- "Can a dictionary be self learned, or could we just have a model label data and make the dictionary?"

## The Net in One Loop

| Step | What Happens | Section |
|---|---|---|
| 1 | A stream comes in, of any kind. | |
| 2 | The net makes its own tokens for it. | The Dictionary |
| 3 | It predicts, and each outcome costs −log of the probability it was given. | A Trained Model Is a Code |
| 4 | The cost comes back and rewrites the wires, the tables and the dictionary. | Attention; The Language |
| 5 | The parts that stop changing are fixed in matter, and the cost is counted in the medium. | The Bit Is a Special Case; The Conjecture |

Nothing in the loop depends on the kind of stream, and what comes out is a language that the net wrote for it.

## A Trained Model Is a Code

A model that assigns the probability q to an outcome is a code that spends −log₂ q bits on it, and training
minimises that length. A model written into circuitry is a codebook fixed in matter.

A source emits A, B, C with probabilities ½, ¼, ¼.

| | A | B | C | Mean Bits |
|---|---|---|---|---|
| the optimal code | 0 | 10 | 11 | 1.5, the entropy |
| the same circuit after the source drifts to ¼, ¼, ½ | 0 | 10 | 11 | 1.75, against 1.5 possible |

The circuit is two switches in a row. The 0.25 bit lost after the drift is the divergence between the two
distributions, and it is the price of a fixed crystal. A fixed circuit is the optimal code for a known
distribution. An unknown distribution needs a part that can still be rewritten, so the question of design is
which part to fix.

## The Escape Word

A surprise comes in two kinds.

| Case | What Happens | Remedy |
|---|---|---|
| rare, and in the vocabulary | it costs many bits | the probabilities shift |
| outside the vocabulary | it has probability 0, and no codeword exists | a new variable is added |

A system that stays open keeps an escape word.

| | A | B | C | Escape | Mean Bits |
|---|---|---|---|---|---|
| closed code | 0 | 10 | 11 | none | 1.5 |
| open code | 0 | 10 | 110 | 111, then a raw description | 1.75 |

The 0.25 bit is a tax on the known, paid for the ability to say anything about the unknown. A new thing that
keeps recurring earns a short word of its own, and that is a rewiring. The fixed part of a system holds the short
words, and the general path is its escape word.

## Background, Foreground and Noise

Background is what the model predicts, and it costs almost nothing. A frame has 100 pixels, 95 unchanged and
predicted at 0.99 each, and 5 changed.

| Pixels | Bits Each | Total |
|---|---|---|
| 95 unchanged | 0.0145 | 1.4 |
| 5 changed | 6.64 | 33.2 |

The changed pixels, 5 percent of the frame, take 96 percent of the bits, and the map of the bits is a map of what
matters. Probability alone does not separate foreground from noise, since both are surprising. The surprise of a
real object falls once it has a variable of its own, and the surprise of noise never falls. There are three
classes: the predicted, the learnable, and the noise that is given a wide distribution and ignored.

## The Language: Node, Wire, Rewrite

| Statement | Meaning |
|---|---|
| node | a variable with a table of costs, given its inputs |
| wire | the value of one node is an input of another |
| rewrite | a node whose value is a change to the net itself: a new node, a new wire, a new table |

Every statement has a cost, and the one judgment of the language is the total: the cost of the net plus the cost
of what it has seen, described by that net. Learning is any rewrite that lowers the total. The net as written is
the thing that runs, whether a node is a line of text or a small element with a table.

The net sees ABABABAB, with costs in bits.

| Net | Cost of the Net | Cost of the Data | Total |
|---|---|---|---|
| one node, A or B evenly | 0 | 8 | 8 |
| one wire from the last symbol, with the table "A then B, B then A" | 2 | 1, the first symbol | 3 |

After AB alone the totals are 2 and 3, and the wire does not pay. It pays once more than three symbols have been
seen.

## The Bit Is a Special Case

The bit counts choices among alternatives that sender and receiver already share, and it takes every symbol to
cost the same. In matter a state costs energy to hold apart from its neighbours, and a signal costs time and
energy to tell apart at a receiver. A medium is a list of statements with costs c₁, c₂, …, and its
characteristic equation is

    x^(−c₁) + x^(−c₂) + ⋯ = 1

The number of messages of total cost n grows as x₀ⁿ, with x₀ the largest root, and the best use of the medium
takes statement i with probability x₀^(−cᵢ) (Shannon, 1948). The cost comes first and the probability follows,
in the form of Boltzmann's law.

| Medium | Equation | x₀ |
|---|---|---|
| two statements of cost 1: the bit | 2/x = 1 | 2 |
| dot of cost 1 and dash of cost 2 | 1/x + 1/x² = 1 | 1.618, the golden ratio |
| costs 1, 1, 2 | 2/x + 1/x² = 1 | 2.414 = 1 + √2 |
| costs 1, 2, 2: the code 0, 10, 11 | 1/x + 2/x² = 1 | 2 |

By hand for dot and dash: the best probabilities are 0.618 and 0.382, which add to 1. The mean information is
0.959 bits per symbol, the mean time is 0.618 + 2 × 0.382 = 1.382, and the rate is 0.959/1.382 = 0.694 bits per
unit of time, which is log₂ 1.618. Equal use gives 1/1.5 = 0.667. The messages of total time 0, 1, 2, … number
1, 1, 2, 3, 5, 8, 13: the sequences dot, dot dot, dash, and so on.

The counts have the series 1/(1 − z − z²), with poles at z = 0.618 and z = −1.618. The first pole is the unit of
the medium. The count divided by 1.618ⁿ is 1, 0.618, 0.764, 0.708, 0.729, 0.721, …, settling to 0.7236 with an
error that falls by the factor 0.382 at each step, the ratio of the two poles.

## Attention

Attention is a wire that is itself a variable. A fixed wire says which node feeds which; attention draws the
wire again at every statement, by content, and erases it when the context ends. It is the rewrite with the
lowest price.

| Layer | What Is Rewritten | Price of a Rewrite | It Lasts |
|---|---|---|---|
| attention | which earlier statements feed this one | near zero | one context |
| weights | the tables of the nodes | a step of training | until the next training |
| the crystal | the nodes and the fixed wires | a new mask | the life of the device |

The sequence is K₁ V₁ K₂ V₂ K₁ ?, and the answer V₁ lies wherever K₁ last stood. A fixed wire "from four places
back" fails when the gap changes, and a wire drawn by content does not. A pointer to one of 8 places costs
3 bits when it is blind. With the weight 0.9 on one place and 0.1 spread over the other seven it costs
0.75 bit. A matching key makes the pointer cheap.

The weights of attention have the form of the best probabilities of a medium: a place with score s takes the
weight x^s divided by the sum, which is x^(−c) with the cost c = −s. For the scores −1 and −2 the base 2 gives ½
and ¼, which are divided by their sum to give ⅔ and ⅓; the base 1.618 gives 0.618 and 0.382, which already add
to 1. Dividing by the sum and choosing the unit of the medium are the same act.

Two things carry the name. Attention in a transformer selects the context that lowers the surprise of the next
statement. Attention in the sense of effort goes to the foreground, where the surprise is, and that is Part 4 of
the conjecture below. By Part 3, attention is the layer limited by evidence and not by its medium: its price is
near zero, so the risk is a wire drawn on a chance match.

## Predictive Compression

The fourth statement of the idea names entropy, probability and attention as feedback. Each has a place.

| Term of the Statement | Place in This Note |
|---|---|
| probability | the code: an outcome of probability q costs −log q |
| entropy | the least mean cost, and the quantity that training lowers |
| attention | the wires, chosen by content |
| feedback | the cost saved by a wire; a wire is kept in proportion to what it saves |
| what is useful for prediction | the part of the past that lowers the cost of the future |

A stream of fair coin flips is given, and a second symbol at each step that copies the flip of three steps
before.

| Wire Into the Second Symbol | Cost per Symbol Before | After | Saved |
|---|---|---|---|
| from one step back | 1 bit | 1 bit | 0 |
| from three steps back | 1 bit | 0 | 1 bit |

The saving is the measure of use, and it is the signal that training sends back to attention, since the loss of
a model is its cost per symbol.

Three prices come with a universal language. The total includes the cost of the net itself, so "universal" holds
up to the cost of the dictionary. The tokens are part of the dictionary and are learned with it. Noise cannot be
compressed, so the aim is the predictable part of a stream and not the whole of it. From memory, not searched:
the shortest program that reproduces a stream is the universal predictor in theory, and a language model with an
arithmetic coder has been measured as a general compressor of text, images and sound.

## The Dictionary

A dictionary is learned from the stream itself, by the rule that holds for a wire: an entry is added when it
lowers the total. The stream is ABABABAB at 1 bit per symbol.

| Dictionary | Cost of the Entry | Cost of the Stream | Total |
|---|---|---|---|
| A, B | 0 | 8 | 8 |
| A, B, and X = AB | 2, to spell it | 2, to say "X four times" | 4 |

The entry pays from its second use. No labels are needed: the most frequent pair becomes a token, and the same
step on the new tokens builds the dictionary upward. An entry and a wire are two rewrites for the same
regularity; the wire of the earlier table gives the total 3.

A model that labels the data is a stronger dictionary, since a label is a token that a model writes. The loop is
to label the stream, train to predict the labels, and label again with the better model. From memory, not
searched: speech models that learn without transcripts work in this way.

The danger is collapse. A model that labels everything X has labels that cost nothing and say nothing. A label
is therefore paid in one currency: how far it lowers the cost of the original stream, or of its future.

| Way to Make the Dictionary | What Writes the Token | What Keeps It Honest |
|---|---|---|
| merging frequent pairs | a count | the total must fall |
| labelling by a model | the model | the label must lower the cost of the stream |

An open question, the writer's and not confirmed by the user: whether good compressors of one stream arrive at
the same tokens, so that the language is a fact about the stream and not about the model.

## What Is Known

One search was made for each line on 22 December 2026, except where the line says otherwise.

| Topic | Verdict |
|---|---|
| symbols of unequal cost | Known. Shannon (1948) gives the characteristic equation and the capacity log x₀; the search confirmed the equation and not the form x₀^(−c) of the best probabilities, which is checked below. |
| writing with no coding step | Known for a source sent over a noisy channel: it is optimal exactly when the source, its measure of error, the channel and its cost function match (Gastpar, Rimoldi and Vetterli, 2003; read from the abstract). |
| a model fixed in a chip | Done. The Taalas HC1 holds one model of 8 billion weights in its metal layers; the maker states that a new model changes two layers and takes about two months. |
| the energy of learning | Lower bounds from Landauer's principle exist for training (papers of 2024 and 2025). |
| nets of logic gates trained directly, and circuits of probabilities | From memory, not confirmed by a search. |
| the rule for an expense of unknown duration | From memory: paying the running price until it equals the fixed price, then paying the fixed price, costs at most twice the best in hindsight. |

The search found no language with the three statements above in which a rewrite is a statement with a price in
the medium.

## The Conjecture: The Matched Medium

**Part 1, the unit (known).** The unit of information of a medium is its root x₀. The bit is the medium with two
statements of cost 1.

**Part 2, direct writing (an identity).** A source with probabilities pᵢ, written statement for statement in a
medium with costs cᵢ, pays per statement an excess of D(p ‖ q)/log x₀ over the least possible, where
qᵢ = x₀^(−cᵢ) and D is the divergence. The excess is zero exactly when cᵢ = −log pᵢ / log x₀. For every source
there is therefore a medium in which the source's own statements are the optimal code and no translation is
needed. This is the direct language: the costs of the medium equal the surprises of the source. The identity
holds in 200 of 200 random cases, and by hand it is the first table of this note: the costs 1, 2, 2 against the
source ¼, ¼, ½ give 1.75 − 1.5 = 0.25.

**Part 3, learning as matching (conjecture).** An intelligence net is a medium that changes its own costs toward
the match, in layers ordered by the price R of a rewrite. A layer follows a change of its source after the time
(R + S)/D and pays 2R + S for the change, where S is the surprise of the change and D is the excess per
statement. The fixed crystal is the layer whose time exceeds the life of the device. The layer where S exceeds R
is limited by evidence and not by its medium. These two ends of one scale are what the words hardware and
software name, and the language needs neither word.

**Part 4, cost as surprise (conjecture).** The crystal that is optimal in matter spends energy and time on a
statement in proportion to its surprise, so that the predicted costs almost nothing.

## A First Check of Part 3

A source of three symbols moves between ½, ¼, ¼ and ¼, ¼, ½, changing with probability 1/L at each symbol, so
D = 0.25 bit and the surprise of a change is S = log₂ L. The net holds one of the two codes and pays R for a
rewrite. It rewrites when the excess it has paid over the other code, counted from its lowest point, reaches a
threshold. Each run has 1,000,000 symbols, and the excess is measured over a net that always holds the right code
at no price.

| L | R | Threshold R: Rewrites per Change | Excess Over the Best in Hindsight | Threshold R + S: Rewrites per Change | Excess Over the Best in Hindsight |
|---|---|---|---|---|---|
| 100 | 8 | 7334 / 9996 | 2.68 | 4598 / 9996 | 2.75 |
| 100 | 32 | 2173 / 10035 | 1.97 | 1719 / 10035 | 1.86 |
| 100 | 128 | 278 / 9874 | 1.40 | 260 / 9874 | 1.38 |
| 1000 | 8 | 1961 / 1011 | 4.23 | 889 / 1011 | 3.67 |
| 1000 | 32 | 829 / 1051 | 2.14 | 761 / 1051 | 2.32 |
| 1000 | 128 | 461 / 1020 | 2.02 | 447 / 1020 | 2.05 |
| 10000 | 8 | 1137 / 115 | 18.3 | 113 / 115 | 4.37 |
| 10000 | 32 | 98 / 98 | 2.07 | 98 / 98 | 2.53 |
| 10000 | 128 | 92 / 100 | 2.04 | 92 / 100 | 2.15 |

The plain threshold stays within 2.14 times the best in hindsight where the price is 32 or 128 (6 of 6) and
fails where it is 8 (0 of 3): a cheap rewrite is set off by chance runs of symbols, 1137 times for 115 changes.
With the surprise of a change in the threshold the net rewrites 113 times for 115 changes. Its cost for one change, where the
changes are far apart (L = 10000), is 28.5, 76.4 and 249.7 for R = 8, 32 and 128, against 2R + S = 29.3, 77.3
and 269.3 (3 of 3 within 8 percent). The factor of 2 over hindsight is therefore the case R ≫ S, and a medium
with a cheap rewrite pays for evidence, as Part 3 states. The check has two candidate codes that the net knows in
advance; a source that moves to a distribution the net has not seen is the next case.

## Next Targets

| Target | Content | Test |
|---|---|---|
| an unknown distribution | the source moves to a distribution outside the net's codes, and the net uses the escape word until a rewrite pays | the cost per change against 2R + S with the cost of the escape added |
| a medium with noise | holding a state apart costs energy, and telling a signal apart costs time; the two costs enter the characteristic equation separately | the bit and the dot and dash as limits |
| a net with wires in a medium with costs | the case ABAB with a price for a wire | the moment the wire pays, by hand |
| a dictionary that the net learns | a stream with a repeated phrase; the net merges pairs when the total falls, and then labels with its own tokens | the moment an entry pays, by hand; a collapsed labelling is rejected by the total |
| wanting | a preferred outcome written as a cost, so that what the net wants is counted in the unit of its medium | a net of two nodes that acts |
| a net compiled to gates | a small predicting net written as gates, with its excess cost against its number of gates | a curve of rate against area |

The learning cell of the archive ([archive/docs/DROID.md](../../archive/docs/DROID.md)), with learning by local
rules, growth and renewal, is a medium with a cheap rewrite and a candidate for the last target.

## Files

| File | Contents |
|---|---|
| [cost_code.py](cost_code.py) | the roots of the media, the counts for dot and dash, the identity of Part 2, the case ABAB, and the check of Part 3 |
| [cost_code.json](cost_code.json) | its numbers |
