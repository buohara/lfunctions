"""From the commutators of a group G and the number d to the letters, I, D, D² and D⁻¹, with the derivation written out.

    python3 derive.py                          every group in groups.txt
    python3 derive.py graphene rotations       the groups whose title contains one of the words
    python3 derive.py -f FILE [words]          the groups of another file; "-f -" reads the terminal
    python3 derive.py --write DOC              each derivation is put into DOC, between "<!-- derive: title -->" and "<!-- end -->"

A group is a title, d, and equations between words:

    [Square Crystal in Half a Unit of Field]
    d = 2
    xy + yx = 0
    rx - yr = 0
    ry - x^-1 r = 0

  small letters x, y, u1    elements of the group
  capital letters X, Y, T1  small motions
  r, s, t                   turns: each equation says what the turn makes of one generator
  letters: h, uh, vh        optional: the elements that carry a letter, when there are more of them than d
  places: s1 s2 s3          optional: numbers of place, with X_i s_j - s_j X_i = 1 for i = j and 0 otherwise
  generators: X             optional: names that stand in no equation

What is derived, in fractions and with no other input:
  letters   the products e_i e_j + e_j e_i for which the turns (or the motions themselves) keep the number part of D²
  D         sum of e_i^(x_i - 1) + e_i.(1 - x_i^-1) for elements, and sum of e_i X_i for small motions
  D²        the number part, and one line for each commutator
  D⁻¹       from an equation for D² or D whose coefficients commute with G
Every line that is printed as an equation for D² or D⁻¹ is multiplied out and compared first. The program says so when it finds none."""
import itertools, os, re, sys
from fractions import Fraction as F

SUB = str.maketrans('0123456789', '₀₁₂₃₄₅₆₇₈₉')
SUP = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')
sub = lambda n: str(n).translate(SUB)
sup = lambda n: '' if n == 1 else str(n).translate(SUP)
e = lambda i: 'e' + sub(i + 1)


class Stop(Exception):
    """The derivation cannot go on, for the reason in the text."""


# ------------------------------------------------------------------ reading
NAME = r'([A-Za-z]\d*)(?:\^(-?\d+))?'
is_turn = lambda name: name[0] in 'rst'


def words(side):
    """'2xy^-1 - yr' becomes [(2, [('x', 1), ('y', -1)]), (-1, [('y', 1), ('r', 1)])]"""
    out = []
    for sign, body in re.findall(r'([+-]?)((?:\^-?\d+|[^+\-^])+)', side.replace(' ', '')):
        number, rest = re.match(r'(\d+(?:/\d+)?)?(.*)$', body).groups()
        if re.sub(NAME, '', rest): raise Stop(f'"{body}" cannot be read')
        c = F(number or 1) * (-1 if sign == '-' else 1)
        if c: out.append((c, [(a, int(k or 1)) for a, k in re.findall(NAME, rest)]))
    return out


def read(text):
    groups = []
    for line in (l.split('#')[0].strip() for l in text.split('\n')):
        if not line: continue
        if line[0] == '[':
            groups.append(dict(title=line.strip('[]'), d=None, equations=[], letters=None, places=None, generators=[]))
            continue
        g = groups[-1]
        if re.match(r'd\s*=\s*\d+$', line): g['d'] = int(line.split('=')[1])
        elif ':' in line:
            key, value = line.split(':')
            g[key.strip()] = [v for v in re.split(r'[,\s]+', value) if v]
        else:
            left, right = line.split('=')
            g['equations'].append((line, words(left) + [(-c, w) for c, w in words(right)]))
    return groups


# ------------------------------------------------------------------ words of the group, and words of the letters
class Elements:
    """Words x_i^(+-1), written with +-i. The relations are completed until the order in which they are used does not matter."""
    small = False

    def __init__(s, names, relations):
        s.names, s.rules, s.memo = names, {}, {}
        n = range(1, len(names) + 1)
        todo = [((k, -k), 1, ()) for k in n] + [((-k, k), 1, ()) for k in n] + relations
        size = lambda w: (len(w), [2 * abs(a) + (a < 0) for a in w])
        while todo:
            a, c, b = todo.pop(0)
            (ca, a), (cb, b) = s.reduce(a), s.reduce(b)
            c = ca * c * cb
            if a == b:
                if c != 1: raise Stop('the relations give 1 = −1')
                continue
            if size(a) < size(b): a, b = b, a
            for l in [l for l in s.rules if any(l[i:i + len(a)] == a for i in range(len(l)))]:
                todo.append((l, *s.rules.pop(l)))
            s.rules[a] = (c, b)
            s.memo = {}
            if len(s.rules) > 60 or len(a) > 12:
                raise Stop('the relations do not close on finitely many rules with these generators; translations with one turn or half turn do')
            for l, (cl, r) in list(s.rules.items()):
                for p, cp, rp, q, cq, rq in ((a, c, b, l, cl, r), (l, cl, r, a, c, b)):
                    todo += [(rp + q[k:], cp * cq, p[:-k] + rq) for k in range(1, min(len(p), len(q)) + 1) if p[-k:] == q[:k]]
            todo.sort(key=lambda t: len(t[0]) + len(t[2]))

    def reduce(s, w):
        if w not in s.memo:
            c, u, i = 1, w, 0
            while i < len(u):
                for l, (cl, r) in s.rules.items():
                    if u[i:i + len(l)] == l:
                        u, c, i = u[:i] + r + u[i + len(l):], c * cl, -1
                        break
                i += 1
            s.memo[w] = c, u
        return s.memo[w]

    def mul(s, a, b):
        c, w = s.reduce(a + b)
        return {w: c}

    def inverse(s, w): return s.reduce(tuple(-k for k in reversed(w)))


class Motions:
    """Words of small motions, written with i. X_b X_a is replaced by X_a X_b - (X_a X_b - X_b X_a) until the names are in order."""
    small = True

    def __init__(s, names, commutator): s.names, s.commutator, s.memo = names, commutator, {}

    def mul(s, a, b): return s.order(a + b)

    def order(s, w):
        if w in s.memo: return s.memo[w]
        out = {w: F(1)}
        for i, (a, b) in enumerate(zip(w, w[1:])):
            if a > b:
                out = {}
                for u, z in [((b, a), F(1))] + [(k, -z) for k, z in s.commutator[b, a].items()]:
                    for k, y in s.order(w[:i] + u + w[i + 2:]).items(): out[k] = out.get(k, 0) + z * y
                break
        s.memo[w] = out
        return out


class Letters:
    """Words of letters with e_i e_j + e_j e_i = 2 g_ij. For elements a letter has two halves, e∧ (written i) and e· (written -i):
    e_i∧ e_j∧ = -e_j∧ e_i∧,  e_i· e_j· = -e_j· e_i·,  e_i· e_j∧ + e_j∧ e_i· = g_ij."""

    def __init__(s, g, halves): s.g, s.halves, s.memo = g, halves, {}

    def mul(s, a, b): return s.order(a + b)

    def order(s, w):
        if w in s.memo: return s.memo[w]
        out = {w: F(1)}
        for i, (a, b) in enumerate(zip(w, w[1:])):
            rest = w[:i] + w[i + 2:]
            g = s.g[abs(a) - 1][abs(b) - 1]
            if a == b: out = {} if s.halves else {k: z * g for k, z in s.order(rest).items()}
            elif (a < 0, abs(a)) > (b < 0, abs(b)):
                out = {k: -z for k, z in s.order(w[:i] + (b, a) + w[i + 2:]).items()}
                add = 2 * g if not s.halves else g if a < 0 < b else 0
                for k, z in s.order(rest).items(): out[k] = out.get(k, 0) + add * z
            else: continue
            break
        s.memo[w] = out = {k: z for k, z in out.items() if z}
        return out


class Sum:
    """A sum of number × (word of letters) × (word of the group)."""

    def __init__(s, algebra, terms): s.algebra, s.terms = algebra, {k: z for k, z in terms.items() if z}

    def lift(s, o): return o if isinstance(o, Sum) else Sum(s.algebra, {((), ()): F(o)})

    def __add__(s, o):
        t = dict(s.terms)
        for k, z in s.lift(o).terms.items(): t[k] = t.get(k, 0) + z
        return Sum(s.algebra, t)

    def __mul__(s, o):
        if not isinstance(o, Sum): return Sum(s.algebra, {k: z * o for k, z in s.terms.items()})
        (L, G), t = s.algebra, {}
        for (l, w), y in s.terms.items():
            for (m, x), z in o.terms.items():
                for a, p in L.mul(l, m).items():
                    for b, q in G.mul(w, x).items(): t[a, b] = t.get((a, b), 0) + y * z * p * q
        return Sum(s.algebra, t)

    __radd__ = __add__
    __rmul__ = lambda s, o: s * o
    __neg__ = lambda s: s * -1
    __sub__ = lambda s, o: s + s.lift(o) * -1
    __rsub__ = lambda s, o: s.lift(o) - s
    __eq__ = lambda s, o: not (s - o).terms
    __bool__ = lambda s: bool(s.terms)
    no_letters = lambda s: all(not l for l, _ in s.terms)
    group_words = lambda s: sorted({w for _, w in s.terms}, key=lambda w: (len(w), w))
    word = lambda s: next(iter(s.terms))[1]


commutator = lambda a, b: a * b - b * a


# ------------------------------------------------------------------ writing
def number(z): return str(z).replace('-', '−')


def word(G, w):
    out = []
    for k in w:
        n = k + 1 if G.small else k
        if out and out[-1][0] == abs(n): out[-1][1] += 1 if n > 0 else -1
        else: out.append([abs(n), 1 if n > 0 else -1])
    return ''.join(G.names[a - 1][0] + G.names[a - 1][1:].translate(SUB) + sup(k) for a, k in out)


def join(parts):
    """[(2, 'x'), (-1, 'y'), (3, '')] becomes '2x − y + 3'"""
    s = ''
    for z, t in parts:
        a = abs(z)
        body = number(a) if not t else t if a == 1 else f'{a}{t}' if a.denominator == 1 else f'({a}){t}'
        s += ((' − ' if z < 0 else ' + ') if s else '−' if z < 0 else '') + body
    return s or '0'


def show(x):
    """The terms are collected by their letters, and a factor common to a bracket is written in front."""
    (L, G), by = x.algebra, {}
    for (l, w), z in x.terms.items(): by.setdefault(l, []).append((w, z))
    parts = []
    for l in sorted(by, key=lambda l: (len(l), [(k < 0, abs(k)) for k in l])):
        terms = sorted(by[l], key=lambda t: (not t[0], len(t[0]), [(abs(k), k < 0) for k in t[0]]))
        common = {abs(z) for _, z in terms} if l or len(terms) > 3 else set()
        f = common.pop() * (1 if terms[0][1] > 0 else -1) if len(common) == 1 else F(1)
        inner = [(z / f, word(G, w)) for w, z in terms]
        if not l and f in (1, -1) or not l and len(terms) == 1:
            parts += [(z, word(G, w)) for w, z in terms]
            continue
        name = ''.join(e(abs(k) - 1) + (('∧' if k > 0 else '·') if L.halves else '') for k in l)
        bracket = join(inner) if len(inner) == 1 else f'({join(inner)})'
        parts.append((f, name if bracket == '1' else name + ' ' * bool(name) + bracket))
    return join(parts)


def folded(text, indent, width=112):
    """A long sum is broken before a sign."""
    lines, line, depth = [], '', 0
    for piece in re.split(r'( [+−] )', text):
        if len(line) + len(piece) > width - indent and re.fullmatch(r' [+−] ', piece):
            lines.append(line)
            line = piece.strip() + ' '
        else: line += piece
    return ('\n' + ' ' * indent).join(lines + [line])


# ------------------------------------------------------------------ equations in fractions
def solve(equations, n):
    """Rows ({column: number}, right side). Free columns are set to 0. Returns the solution, or None, and the number of free columns."""
    pivots = {}
    for row, b in equations:
        row = dict(row)
        for k, (r, c) in pivots.items():
            f = row.get(k, 0)
            if f:
                for j, z in r.items(): row[j] = row.get(j, 0) - f * z
                b -= f * c
        row = {k: z for k, z in row.items() if z}
        if not row:
            if b: return None, 0
            continue
        k = min(row)
        f = row[k]
        row, b = {j: z / f for j, z in row.items()}, b / f
        for j, (r, c) in pivots.items():
            h = r.get(k, 0)
            if h: pivots[j] = {m: r.get(m, 0) - h * row.get(m, 0) for m in {**r, **row}}, c - h * b
        pivots[k] = row, b
    return {k: pivots[k][1] if k in pivots else F(0) for k in range(n)}, n - len(pivots)


def volume(g):
    """The number whose sign and size give I²: g_11 for one letter, g_11 g_22 − g_12² for two, and so on."""
    if not g: return F(1)
    return sum((-1) ** j * g[0][j] * volume([r[:j] + r[j + 1:] for r in g[1:]]) for j in range(len(g)) if g[0][j])


def dual(g):
    n = range(len(g))
    columns = [solve([({j: g[i][j] for j in n}, F(i == k)) for i in n], len(g))[0] for k in n]
    return [[columns[j][i] for j in n] for i in n]


# ------------------------------------------------------------------ the derivation
class Derivation:
    def __init__(s, group):
        s.d, s.input, s.lines = group['d'], group, []
        if s.d is None: raise Stop('d is not given')
        s.read_group()
        s.say(f'd = {s.d}')
        s.commutators()
        s.letters_of_motions() if s.small else s.letters_of_elements()
        s.build()
        s.square()
        s.invert()

    def say(s, text=''): s.lines.append(text)

    def head(s, text): s.lines += ['', text]

    # ---------------- the group
    def read_group(s):
        equations, names = s.input['equations'], list(s.input['generators'])
        for _, terms in equations:
            for _, w in terms: names += [n for n, _ in w if not is_turn(n) and n not in names]
        s.names, s.small = names, names[0][0].isupper()
        s.turns, relations, table = {}, [], {}
        for line, terms in equations:
            turn = {n for _, w in terms for n, _ in w if is_turn(n)}
            if turn: s.read_turn(line, terms, *turn)
            elif s.small: s.read_commutator(line, terms, table)
            else:
                if len(terms) != 2 or abs(terms[0][0]) != abs(terms[1][0]): raise Stop(f'"{line}" has to relate two words')
                relations.append((s.flat(terms[0][1]), int(-terms[1][0] / terms[0][0]), s.flat(terms[1][1])))
        for a, b in itertools.combinations(range(len(names)), 2):
            if s.small and (a, b) not in table: raise Stop(f'{names[a]}{names[b]} − {names[b]}{names[a]} is not given')
        s.G = Motions(names, table) if s.small else Elements(names, relations)
        s.no_letter = Letters([], False)
        if s.small:
            X = [s.element((i,)) for i in range(len(names))]
            for a, b, c in itertools.combinations(range(len(names)), 3):
                if sum(commutator(commutator(X[i], X[j]), X[k]) for i, j, k in ((a, b, c), (b, c, a), (c, a, b))):
                    raise Stop(f'the commutators of {names[a]}, {names[b]}, {names[c]} contradict each other: [[a, b], c] + [[b, c], a] + [[c, a], b] is not 0')
        for r, made in s.turns.items():
            missing = [n for i, n in enumerate(names) if i not in made]
            if missing: raise Stop(f'what {r} makes of {", ".join(missing)} is not given')
            for line, terms in equations:
                if not any(is_turn(n) for _, w in terms for n, _ in w):
                    if sum(s.turned_word(r, s.flat(w)) * c for c, w in terms): raise Stop(f'{r} does not keep "{line}"')

    def flat(s, w):
        if s.small: return tuple(s.names.index(n) for n, k in w for _ in range(k))
        return tuple((1 if k > 0 else -1) * (s.names.index(n) + 1) for n, k in w for _ in range(abs(k)))

    def read_turn(s, line, terms, r, *more):
        first = [(c, w) for c, w in terms if w[0][0] == r]
        last = [(c, w) for c, w in terms if w[-1][0] == r and w[0][0] != r]
        if more or len(first) != 1 or len(first[0][1]) != 2 or len(last) + 1 != len(terms):
            raise Stop(f'"{line}" is not of the form {r}x − (…){r} = 0')
        c0, (_, (name, _)) = first[0]
        s.turns.setdefault(r, {})[s.names.index(name)] = [(-c / c0, s.flat(w[:-1])) for c, w in last]

    def read_commutator(s, line, terms, table):
        t = {}
        for c, w in terms: t[s.flat(w)] = t.get(s.flat(w), 0) + c
        pair = next((w for w in t if len(w) == 2 and w[0] < w[1] and t.get(w[::-1]) == -t[w]), None)
        if pair is None: raise Stop(f'"{line}" is not a commutator')
        table[pair] = {w: -c / t[pair] for w, c in t.items() if w not in (pair, pair[::-1])}

    def element(s, w):
        return Sum((s.no_letter, s.G), {((), k): F(z) for k, z in s.G.mul(w, ()).items()})

    def inverse(s, w):
        c, u = s.G.inverse(w)
        return s.element(u) * c

    def turned_word(s, r, w):
        """r w r⁻¹, one generator after the other and before any relation is used on w"""
        product = s.element(())
        for k in w:
            i = k if s.small else abs(k) - 1
            y = sum(s.element(u) * c for c, u in s.turns[r][i])
            if not s.small and k < 0: y = s.inverse(y.word()) * (1 / y.terms[(), y.word()])
            product = product * y
        return product

    def turned(s, r, x): return sum((s.turned_word(r, w) * z for (_, w), z in x.terms.items()), s.element(()) * 0)

    def commutators(s):
        s.head('Commutators')
        for line, _ in s.input['equations']:
            line = re.sub(r'\^(-?\d+)', lambda m: m[1].translate(SUP), line)
            s.say('  ' + re.sub(r'([A-Za-z])(\d+)', lambda m: m[1] + m[2].translate(SUB), line).replace('-', '−'))
        if not s.input['equations']: s.say('  ' + ', '.join(s.names) + ' alone')
        if s.input['places']: s.say('  Xᵢsⱼ − sⱼXᵢ = 1 for i = j, and 0 otherwise')

    # ---------------- the letters
    def write_letters(s):
        n, squares, pairs = len(s.g), {}, {}
        for i in range(n): squares.setdefault(s.g[i][i], []).append(e(i) + '²')
        for i, j in itertools.combinations(range(n), 2): pairs.setdefault(2 * s.g[i][j], []).append(f'{e(i)}{e(j)} + {e(j)}{e(i)}')
        s.say('  ' + ',   '.join(' = '.join(v) + f' = {number(k)}' for k, v in squares.items()))
        for k, v in sorted(pairs.items(), key=lambda p: p[0] == 0):
            if len(v) > 3: s.say(f'  every {"other " if len(pairs) > 1 else ""}eᵢeⱼ + eⱼeᵢ = {number(k)}')
            else: s.say('  ' + ' = '.join(v) + f' = {number(k)}')

    def letters_of_motions(s):
        """The sums of c_ij (X_i X_j + X_j X_i)/2 that the turns keep. Without turns, the ones that commute with every motion."""
        d, X = s.d, [s.element((i,)) for i in range(len(s.names))]
        pairs = [(i, j) for i in range(d) for j in range(i, d)]
        forms = [(X[i] * X[j] + X[j] * X[i]) * F(1, 2 if i == j else 1) for i, j in pairs]
        changes = [lambda x, r=r: s.turned(r, x) - x for r in s.turns] or [lambda x, y=y: commutator(y, x) for y in X]
        rows = {}
        for m, change in enumerate(changes):
            for c, form in enumerate(forms):
                for k, z in change(form).terms.items(): rows.setdefault((m, k), {})[c] = z
        equations = [(r, F(0)) for r in rows.values()]
        _, free = solve(equations, len(pairs))
        if free == 0: raise Stop('G keeps no sum of products of two motions')
        if free > 1: raise Stop(f'G keeps {free} sums of products of two motions, so it does not fix the letters; another turn is needed')
        c = next(solution for k in range(len(pairs)) if (solution := solve(equations + [({k: F(1)}, F(1))], len(pairs))[0]))
        s.g = [[c[pairs.index((min(i, j), max(i, j)))] for j in range(d)] for i in range(d)]
        s.at = [(i,) for i in range(d)]
        s.head('Letters')
        s.say('  ' + ',   '.join(f'{e(i)} on {word(s.G, u)}' for i, u in enumerate(s.at)))
        s.say(f'  {"The turns keep" if s.turns else "Every motion commutes with"} one sum of products of two motions, up to scale. It is the number part of D²:')
        s.say('  ' + folded(show(sum(forms[k] * c[k] for k in range(len(pairs)))), 2))
        s.write_letters()

    def plain(s, w):
        """w or its inverse, whichever is written with fewer inverses"""
        v = s.inverse(w).word()
        return min(w, v, key=lambda u: sum(k < 0 for k in u) / max(1, len(u)))

    def letters_of_elements(s):
        if s.input['letters']: return s.equal_letters()
        orbit = [(1,)]
        for u in orbit:
            for r in s.turns:
                v = s.plain(s.turned(r, s.element(u)).word())
                if v not in orbit and s.inverse(v).word() not in orbit: orbit.append(v)
                if len(orbit) > 60: raise Stop(f'the turns carry {word(s.G, orbit[0])} to more than 60 elements')
        s.neighbours = orbit
        s.head('Neighbours of 1')
        s.say('  ' + ', '.join(word(s.G, u) for u in orbit) + (', and their inverses. The turns carry them into each other.' if s.turns else ' and its inverse'))
        names = range(1, len(s.names) + 1)
        ball = []
        for n in range(1, s.d + 1):
            for t in itertools.product(names, repeat=n):
                u = s.G.reduce(t)[1]
                if len(u) == n and u not in ball: ball.append(u)
        found = next((f for at in itertools.combinations(ball, s.d) if (f := s.products(at))), None)
        if not found: raise Stop('no d elements can carry the letters')
        s.at, s.g, weight, coefficients = found
        s.head('Letters')
        s.say('  ' + ',   '.join(f'{e(i)} on {word(s.G, u)}' for i, u in enumerate(s.at)))
        if s.d > 1:
            s.say('  Coefficients in the number part of D². The neighbours have one and the same, and every other element has 0:')
            wide = max(len(word(s.G, u)) for u in coefficients)
            for u, (sign, pairs) in coefficients.items():
                text = join([(sign, f'{e(i)}·{e(j)}' if i != j else f'{e(i)}²') for i, j in pairs])
                s.say(f'    {word(s.G, u):<{wide}}   {text} = {number(weight) if u in orbit else 0}')
        s.write_letters()

    def products(s, at):
        """The products e_i·e_j for letters on the elements at. The number part of D² is −Σ (e_i·e_j)(1 − x_j⁻¹)(1 − x_i)."""
        pairs = list(itertools.combinations(range(s.d), 2))
        coefficients = {}

        def put(x, sign, i, j):
            u = x.word()
            if x.terms[(), u] < 0: sign = -sign
            v = s.inverse(u).word()
            key = u if u in s.neighbours else v if v in s.neighbours or v in coefficients else s.plain(u)
            old = coefficients.setdefault(key, (sign, []))
            old[1].append((min(i, j), max(i, j)))
            return old[0] == sign

        ok = all([put(s.element(at[i]), 1, i, j) for i in range(s.d) for j in range(s.d)])
        for i, j in pairs:
            x = s.inverse(at[j]) * s.element(at[i])
            if x.word() == (): return None
            ok = put(x, -1, i, j) and ok
        if not ok or not set(s.neighbours) <= set(coefficients): return None
        equations, weight = [], len(pairs)
        for u, (sign, used) in coefficients.items():
            row, b = {weight: F(-1)} if u in s.neighbours else {}, F(0)
            for i, j in used:
                if i == j: b -= sign
                else: row[pairs.index((i, j))] = row.get(pairs.index((i, j)), 0) + F(sign)
            equations.append((row, b))
        c, free = solve(equations, len(pairs) + 1)
        if c is None or free or c[weight] <= 0: return None
        g = [[F(1) if i == j else c[pairs.index((min(i, j), max(i, j)))] for j in range(s.d)] for i in range(s.d)]
        return (at, g, c[weight], coefficients) if volume(g) > 0 else None

    def equal_letters(s):
        """More letters than d, carried into each other by the turns: their sum is kept by the turns, so it is 0."""
        at = [s.G.reduce(s.flat(words(w)[0][1]))[1] for w in s.input['letters']]
        n = len(at)
        moves = []
        for r in s.turns:
            to = [s.turned(r, s.element(u)).word() for u in at]
            if sorted(to) != sorted(at): raise Stop(f'{r} does not carry the elements with letters into each other')
            moves.append([at.index(u) for u in to])
        reached = {(0, 1)}
        while more := {tuple(sorted((m[i], m[j]))) for i, j in reached for m in moves} - reached: reached |= more
        if len(reached) < n * (n - 1) // 2: raise Stop('the turns do not carry every pair of letters into every other')
        if n != s.d + 1: raise Stop(f'{n} equal letters whose sum is 0 fill {n - 1} directions and not {s.d}')
        s.at, s.g = at, [[F(1) if i == j else F(-1, n - 1) for j in range(n)] for i in range(n)]
        s.head('Neighbours of 1')
        s.say('  ' + ', '.join(word(s.G, u) for u in at) + '. The turns carry them into each other.')
        s.head('Letters')
        s.say('  ' + ',   '.join(f'{e(i)} on {word(s.G, u)}' for i, u in enumerate(at)))
        s.say(f'  The turns carry the {n} letters into each other and keep no direction, so ' + ' + '.join(e(i) for i in range(n)) + ' = 0.')
        s.say(f'  The product with {e(0)} gives 1 + {n - 1} {e(0)}·{e(1)} = 0.')
        s.write_letters()

    # ---------------- I, D and D²
    def build(s):
        d, n = s.d, len(s.g)
        base = [r[:d] for r in s.g[:d]]
        s.dual = dual(base)
        s.algebra = Letters(base, not s.small), s.G
        parts = [[sum(s.g[k][j] * s.dual[j][i] for j in range(d)) for i in range(d)] for k in range(n)]
        half = lambda k, sign: Sum(s.algebra, {((sign * (i + 1),), ()): z for i, z in enumerate(parts[k])})
        up = lambda x: Sum(s.algebra, x.terms)
        s.outer, s.one = [half(k, 1) for k in range(n)], Sum(s.algebra, {((), ()): F(1)})
        s.x = [up(s.element(u)) for u in s.at]
        s.generators = [up(s.element((i if s.small else i + 1,))) for i in range(len(s.names))]
        plain = all(base[i][j] == 0 for i in range(d) for j in range(i))
        s.head('I')
        s.say(f'  I = {("" if plain else "∧").join(e(i) for i in range(d))},   I² = {number((-1) ** (d * (d - 1) // 2) * volume(base))}')
        s.head('D')
        if s.small:
            s.D = sum(a * x for a, x in zip(s.outer, s.x))
            s.say('  D = ' + ' + '.join(f'{e(i)}{show(x)}' for i, x in enumerate(s.x)))
        else:
            s.inner, s.back = [half(k, -1) for k in range(n)], [up(s.inverse(u)) for u in s.at]
            s.D = sum(a * (x - 1) + b * (1 - y) for a, b, x, y in zip(s.outer, s.inner, s.x, s.back))
            for i in range(n): s.say(f'  {"  +" if i else "D ="} {e(i)}∧({show(s.x[i])} − 1) + {e(i)}·(1 − {show(s.back[i])})')
        s.D2 = s.D * s.D

    def square(s):
        n, X = range(len(s.g)), s.x
        s.head('D²')
        name = lambda x: show(x)
        rows = []
        if s.small:
            if len(n) > 1: s.say('  D² = Σ (eᵢ·eⱼ) XᵢXⱼ + Σ eᵢ∧eⱼ (XᵢXⱼ − XⱼXᵢ), the second sum over i < j')
            s.number_part = sum(X[i] * X[j] * s.g[i][j] for i in n for j in n)
            for i, j in itertools.combinations(n, 2):
                mark = '∧' if s.g[i][j] else ''
                rows.append((s.outer[i] * s.outer[j] - s.g[i][j], 1, f'{e(i)}{mark}{e(j)}', X[i], X[j]))
        else:
            if len(n) == 1: s.say('  D² = −e₁²(1 − x⁻¹)(1 − x)')
            else:
                s.say('  D² = −Σ (eᵢ·eⱼ)(1 − xⱼ⁻¹)(1 − xᵢ) + Σ [ eᵢ∧eⱼ∧(xᵢxⱼ − xⱼxᵢ) + eᵢ·eⱼ·(xᵢ⁻¹xⱼ⁻¹ − xⱼ⁻¹xᵢ⁻¹) ]')
                s.say('       − Σ eᵢ∧eⱼ·(xᵢxⱼ⁻¹ − xⱼ⁻¹xᵢ), the second sum over i < j and the third over i ≠ j')
            Y = s.back
            s.number_part = sum((1 - Y[j]) * (1 - X[i]) * -s.g[i][j] for i in n for j in n)
            for i, j in itertools.combinations(n, 2):
                rows.append((s.outer[i] * s.outer[j], 1, f'{e(i)}∧{e(j)}∧', X[i], X[j]))
                rows.append((s.inner[i] * s.inner[j], 1, f'{e(i)}·{e(j)}·', Y[i], Y[j]))
                rows.append((s.outer[i] * s.inner[j], -1, f'{e(i)}∧{e(j)}·', X[i], Y[j]))
                rows.append((s.outer[j] * s.inner[i], -1, f'{e(j)}∧{e(i)}·', X[j], Y[i]))
        s.say('  number part')
        s.say('    ' + folded(show(s.number_part), 4))
        total, lines = s.number_part, []
        for letters, sign, text, a, b in rows:
            c = commutator(a, b)
            if not c: continue
            total = total + letters * c * sign
            v, minus = show(c), '−' if sign < 0 else ''
            left = f'{minus}{text} ({name(a)}{name(b)} − {name(b)}{name(a)})'
            if ' ' in v: v = f'({v})'
            elif v[0] == '−': v, minus = v[1:], '' if minus else '−'
            lines.append((left, f'{minus}{text} {v}'))
        if lines:
            s.say('  commutators')
            wide = max(len(a) for a, _ in lines)
            for a, b in lines: s.say(f'    {a:<{wide}} = {b}')
        elif len(n) > 1: s.say('  commutators\n    every one is 0')
        if not total == s.D2: raise Stop('the sum of these lines is not D times D')

    # ---------------- the inverse
    def commutes(s, x): return all(not commutator(x, g) for g in s.generators)

    def check(s, left, right):
        if not left == right: raise Stop('a line for D⁻¹ failed when it was multiplied out')

    def invert(s):
        s.head('D⁻¹')
        if s.D2.no_letters() and s.commutes(s.D2):
            s.say('  ' + ('Every commutator is 0, so ' if len(s.g) > 1 else '') + 'D² holds no letter and commutes with G:')
            s.say(f'  D⁻¹ = D/D²,   D² = {folded(show(s.D2), 9)}')
            if s.input['places']: s.places()
            if not s.small and s.d == 1: s.ring()
            return
        if any(way() for way in (s.by_I, s.by_powers)): return
        s.say('  D commutes with D², so D⁻¹ = D/D² wherever D² is not 0.')
        if not s.by_turning_letters() and not s.by_ladder(): s.say('  No equation for D² with coefficients that commute with G was found.')

    def relation(s, left, factor, words_a, words_b):
        """Sums a and b of words of G that commute with G and give left + factor a + b = 0."""
        columns = [(factor, Sum(s.algebra, {((), w): F(1)})) for w in words_a] + [(s.one, Sum(s.algebra, {((), w): F(1)})) for w in words_b]
        rows = {}
        for c, (f, x) in enumerate(columns):
            which = c < len(words_a)
            for k, z in (f * x).terms.items(): rows.setdefault(k, {})[c] = z
            for m, y in enumerate(s.generators):
                for k, z in commutator(x, y).terms.items(): rows.setdefault((which, m, k), {})[c] = z
        if any(k not in rows for k in left.terms): return None
        solution, _ = solve([(r, -left.terms.get(k, F(0))) for k, r in rows.items()], len(columns))
        if solution is None: return None
        a, b = (sum((columns[c][1] * z for c, z in solution.items() if (c < len(words_a)) == first), s.one * 0) for first in (True, False))
        return (a, b) if left + factor * a + b == 0 else None

    def by_I(s):
        if not s.small or s.d % 2 == 0: return False
        I = s.one
        for a in s.outer: I = I * a
        if commutator(I, s.D): return False
        found = s.relation(s.D2, I * s.D, [()], s.D2.group_words())
        if not found: return False
        a, C = found
        c = -a.terms.get(((), ()), F(0))
        s.check((I * c - s.D) * s.D, C)
        s.check(s.D * (I * c - s.D), C)
        m = join([(c, 'I')])
        s.say(f'  I commutes with every letter, and the commutators add up to {join([(c, "ID")])}.')
        s.say(f'  C = {show(C)} commutes with G.')
        s.say(f'  D² = {join([(c, "ID")])} − C')
        s.say(f'  D({m} − D) = C')
        s.say(f'  D⁻¹ = ({m} − D)/C')
        return True

    def by_powers(s):
        Q = s.D2
        if s.d > 4 or len(Q.group_words()) > 60: return False
        found = s.relation(Q * Q, Q, Q.group_words(), (Q * Q).group_words())
        if not found: return False
        a, b = found
        s.check(s.D * -(s.D * (Q + a)), b)
        s.check(-(s.D * (Q + a)) * s.D, b)
        s.say('  D² times D² holds nothing but D² and sums a, b that commute with G:')
        s.say('  D⁴ + aD² + b = 0')
        s.say(f'  a = {folded(show(a), 6)}')
        s.say(f'  b = {folded(show(b), 6)}')
        s.say('  D · D(D² + a) = −b')
        s.say('  D⁻¹ = −D(D² + a)/b')
        return True

    def by_ladder(s):
        """[D², [D², X]] = k Z² X with Z commuting with G"""
        if not s.small: return False
        X, move = s.x[0], lambda y: commutator(s.D2, y)
        for z in s.generators[s.d:]:
            twice, Y = move(move(X)), X * z * z
            k = twice.terms.get(((), Y.word()), F(0))
            if s.commutes(z) and k and twice == Y * k:
                x, n = show(X), show(z)
                s.say(f'  With [a, b] = ab − ba:')
                s.say(f'  [D², {x}] = {show(move(X))}')
                s.say(f'  [D², [D², {x}]] = {join([(k, n + "²" + x)])}')
                s.say(f'  So {x} changes the value of D² by a root of λ² = {join([(k, n + "²")])}, and the values of D² lie at equal distances.')
                return True
        return False

    def by_turning_letters(s):
        """S_k turns the letters as X_k turns the motions. The commutators of D² are −2 (S, X), and S + X completes the square."""
        d = s.d
        if not s.small or d != len(s.names) or s.turns: return False
        table = [[{w[0]: z for (_, w), z in commutator(s.x[k], s.x[i]).terms.items()} for i in range(d)] for k in range(d)]
        upper = [Sum(s.algebra, {((m + 1,), ()): z for m, z in enumerate(s.dual[j])}) for j in range(d)]
        zero = s.one * 0
        S = [sum((s.outer[i] * upper[j] * (-z / 4) for i in range(d) for j, z in table[k][i].items()), zero) for k in range(d)]
        product = lambda A, B: sum((A[i] * B[j] * s.g[i][j] for i in range(d) for j in range(d) if s.g[i][j]), zero)
        SS = product(S, S)
        s.check(s.D2, s.number_part - product(S, s.x) * 2)
        if SS.group_words() != [()] or not SS.no_letters(): return False
        for a, b in itertools.combinations(range(d), 2): s.check(commutator(S[a], S[b]), sum((S[c] * z for c, z in table[a][b].items()), zero))
        value = -SS.terms[(), ()]
        c, plus = number(value), ('+ ' if value > 0 else '− ') + number(abs(value))
        s.say('  Let S_k be the sum of products of two letters whose commutators turn the letters as X_k turns the motions.')
        s.say('  Write (A, B) = Σ gᵢⱼAᵢBⱼ with gᵢⱼ = eᵢ·eⱼ, and C = −(X, X), which commutes with G.')
        s.say('  D² = −C − 2(S, X)')
        s.say(f'  −(S, S) = {c}')
        s.say(f'  S + X has the commutators of X. C′ = −(S + X, S + X) = C − 2(S, X) {plus}')
        s.say(f'  −D² = C + 2(S, X) = 2C {plus} − C′')
        s.say(f'  D⁻¹ = −D/(2C {plus} − C′)')
        return True

    def ring(s):
        """x to the N-th power commutes with everything and holds no x: 1 + x + … + x^(N−1) gives the inverse of x − 1."""
        x, powers = s.x[0], [s.one]
        while len(powers) < 60:
            powers.append(powers[-1] * x)
            if all(abs(k) != 1 for k in powers[-1].word()): break
        else: return
        N, c = len(powers) - 1, powers[-1]
        P = sum(powers[:N])
        s.say(f'  In closed form:')
        s.say(f'  (x − 1)(1 + x + … + x{sup(N - 1)}) = x{sup(N)} − 1 = {show(c - 1)}')
        s.check((x - 1) * P, c - 1)
        inverse = lambda K: s.inner[0] * K + s.outer[0] * x * K
        if c - 1:
            s.check(s.D * inverse(P), c - 1)
            s.say(f'  K = (1 + x + … + x{sup(N - 1)})/({show(c - 1)}),   (x − 1)K = 1')
            s.say('  D⁻¹ = e₁·K + e₁∧xK,   D D⁻¹ = 1')
        else:
            K, P = sum(powers[k] * F(2 * k - N + 1, 2 * N) for k in range(N)), P * F(1, N)
            s.check((x - 1) * K, 1 - P)
            s.check(s.D * inverse(K), 1 - P)
            s.say(f'  P = (1 + x + … + x{sup(N - 1)})/{N} has (x − 1)P = 0 and DP = 0. It is the residue.')
            s.say(f'  K = Σ (n/{N} − {F(N - 1, 2 * N)}) xⁿ over n = 0, …, {N - 1},   (x − 1)K = 1 − P')
            s.say('  D⁻¹ = e₁·K + e₁∧xK,   D D⁻¹ = 1 − P')

    def places(s):
        """v = Σ s_i e^i with e^i·e_j = 1 or 0. Then D v = d and D |v|² = 2v."""
        d, name = s.d, lambda i: 's' + sub(i + 1)
        upper = [Sum(s.algebra, {((m + 1,), ()): z for m, z in enumerate(s.dual[j])}) for j in range(d)]
        s.check(sum(s.outer[i] * upper[i] for i in range(d)), d)
        for j in range(d): s.check(sum(s.outer[i] * s.dual[i][j] for i in range(d)), upper[j])
        length = [(s.dual[i][i], name(i) + '²') for i in range(d)] + [(2 * s.dual[i][j], name(i) + name(j)) for i, j in itertools.combinations(range(d), 2) if s.dual[i][j]]
        s.say('  On functions of the places, let v = Σ sᵢeⁱ with eⁱ·eⱼ = 1 for i = j and 0 otherwise:')
        s.say(f'  |v|² = vv = {join(length)}')
        s.say(f'  Dv = {d},   D|v|² = 2v')
        s.say(f'  D(v/|v|{sup(d)}) = {d}/|v|{sup(d)} − {d}vv/|v|{sup(d + 2)} = 0 away from v = 0')
        s.say(f'  D⁻¹ = v/|v|{sup(d)}, up to the number that sets the size of one source')


def derive(group):
    try: return '\n'.join(Derivation(group).lines)
    except Stop as reason: return f"d = {group['d']}\n\nNo derivation: {reason}."


def main(args):
    source, target = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'groups.txt'), None
    if '-f' in args: source = args.pop(args.index('-f') + 1); args.remove('-f')
    if '--write' in args: target = args.pop(args.index('--write') + 1); args.remove('--write')
    try: groups = read(sys.stdin.read() if source == '-' else open(source).read())
    except Stop as reason: sys.exit(f'{reason}.')
    groups = [g for g in groups if not args or any(a.lower() in g['title'].lower() for a in args)]
    if not target:
        for g in groups: print(f"== {g['title']} ==\n{derive(g)}\n")
        return
    text = open(target).read()
    for g in groups:
        mark = f"<!-- derive: {g['title']} -->"
        if mark not in text:
            print('no mark in the document for', g['title'])
            continue
        start = text.index(mark) + len(mark)
        text = text[:start] + '\n```\n' + derive(g) + '\n```\n' + text[text.index('<!-- end -->', start):]
    open(target, 'w').write(text)


if __name__ == '__main__': main(sys.argv[1:])
