#!/usr/bin/env python3
"""Checks the statements of the paper "Intervals in the poset of graphs" on small graphs.

Python 3.8 or later, no other packages. The last line is CONFIRMED, or the program stops with an error.

Everything is computed from the definitions:
- A graph is a sorted list of connected components. Each component is stored in a standard form that is found by
  trying the orders of its vertices, so two graphs are isomorphic exactly if they are stored in the same way.
- The induced subgraphs of a graph are found by deleting one vertex after the other.
- mu(A,A) = 1, and mu(A,B) = -(sum of mu(A,C) over all C with A <= C < B).
For every graph G the program keeps the list mu(0 K_1, G), mu(1 K_1, G), mu(2 K_1, G), ... These numbers are the
coefficients of the polynomial f(G) of the paper. "+" is the disjoint union, and n K_1 is the graph of n vertices
without edges.
"""
import sys
import time
from itertools import combinations, permutations, product
from math import comb

START = time.time()


def require(condition, message):
    if not condition:
        sys.exit("ERROR: " + message)


# ------------------------------------------------------------------------------------------------------------ graphs
def standard_form(k, edges):
    """edges of a connected graph with the vertices 0, ..., k-1 in a standard order, and the new number of each vertex"""
    near = [[] for _ in range(k)]
    for a, b in edges:
        near[a].append(b)
        near[b].append(a)
    # vertices of different kind cannot be exchanged by an isomorphism, so only orders sorted by kind are tried
    kind = [(len(near[v]), tuple(sorted(len(near[u]) for u in near[v]))) for v in range(k)]
    classes = [[v for v in range(k) if kind[v] == q] for q in sorted(set(kind))]
    best = None
    for choice in product(*(permutations(c) for c in classes)):
        place = {v: i for i, v in enumerate(v for part in choice for v in part)}
        code = tuple(sorted((min(place[a], place[b]), max(place[a], place[b])) for a, b in edges))
        if best is None or code < best[0]:
            best = (code, place)
    return best


def placed(vertices, edges):
    """the graph with these vertices, and with those of the edges that have both ends among them; and the number that
    each vertex gets if the components are numbered one after the other"""
    left = set(vertices)
    parts = []
    while left:
        part = [left.pop()]
        for v in part:                                  # the list grows during this loop
            for a, b in edges:
                w = b if a == v else a if b == v else None
                if w in left:
                    left.remove(w)
                    part.append(w)
        name = {v: i for i, v in enumerate(part)}
        code, place = standard_form(len(part), [(name[a], name[b]) for a, b in edges if a in name and b in name])
        parts.append(((len(part), code), [(v, place[name[v]]) for v in part]))
    parts.sort(key=lambda p: p[0])
    number, shift = {}, 0
    for (k, _), spots in parts:
        for v, i in spots:
            number[v] = shift + i
        shift += k
    return tuple(component for component, _ in parts), number


def graph(vertices, edges):
    return placed(vertices, edges)[0]


def edges_of(g):
    """the edges of g if its components are numbered one after the other"""
    out, shift = [], 0
    for k, part in g:
        out += [(a + shift, b + shift) for a, b in part]
        shift += k
    return out


def union(*graphs):
    return tuple(sorted(part for g in graphs for part in g))


def times(m, g):
    return tuple(sorted(g * m))


def order(g):
    return sum(k for k, _ in g)


DELETED = {}


def smaller(g):
    """all graphs that arise from g by deleting one vertex"""
    out = set()
    for i, part in enumerate(g):
        if i and g[i - 1] == part:
            continue
        if part not in DELETED:
            k, edges = part
            DELETED[part] = {graph([u for u in range(k) if u != v], edges) for v in range(k)}
        for h in DELETED[part]:
            out.add(union(g[:i], g[i + 1:], h))
    return out


# ---------------------------------------------------------------------------------------------- the Moebius function
NUMBER = {}         # graph -> its number
BELOW = []          # BELOW[i] is the set of the numbers of all graphs <= graph number i, as a bit mask
VALUES = []         # VALUES[i][n] is mu(n K_1, graph number i), zeros at the end are left out
NOT_ZERO = 0        # the set of all i with VALUES[i] not empty, as a bit mask


def f(g):
    """the list of the numbers mu(n K_1, g) for n = 0, 1, 2, ..."""
    global NOT_ZERO
    todo = [g]
    while todo:
        h = todo[-1]
        if h in NUMBER:
            todo.pop()
            continue
        kids = smaller(h)
        new = [k for k in kids if k not in NUMBER]
        if new:
            todo.extend(new)
            continue
        below = 0
        for k in kids:
            below |= BELOW[NUMBER[k]]
        total = [0] * (order(h) + 1)
        rest = below & NOT_ZERO
        while rest:
            low = rest & -rest
            for n, value in enumerate(VALUES[low.bit_length() - 1]):
                total[n] += value
            rest ^= low
        values = [-s for s in total]
        if all(k == 1 for k, _ in h):                   # h = n K_1, and mu(n K_1, n K_1) = 1
            values[len(h)] = 1
        while values and values[-1] == 0:
            values.pop()
        NUMBER[h] = len(BELOW)
        BELOW.append(below | 1 << NUMBER[h])
        VALUES.append(values)
        if values:
            NOT_ZERO |= 1 << NUMBER[h]
    return VALUES[NUMBER[g]]


def mu(n, g):
    values = f(g)
    return values[n] if n < len(values) else 0


def contains(g, h):
    f(g)
    f(h)
    return BELOW[NUMBER[g]] >> NUMBER[h] & 1 == 1


def all_below(g):
    f(g)
    mask = BELOW[NUMBER[g]]
    return [h for h, i in NUMBER.items() if mask >> i & 1]


# ------------------------------------------------------------------------------------------------- the graphs by name
def path(k):
    return graph(range(k), [(i, i + 1) for i in range(k - 1)])


K1, K2, P3, P4, P5 = (path(k) for k in range(1, 6))
K3 = graph(range(3), [(0, 1), (1, 2), (0, 2)])
CLAW = graph(range(4), [(0, 1), (0, 2), (0, 3)])
PAW = graph(range(4), [(0, 1), (1, 2), (0, 2), (2, 3)])                             # W in the paper
C4 = graph(range(4), [(0, 1), (1, 2), (2, 3), (3, 0)])
DIAMOND = graph(range(4), [(0, 1), (1, 2), (0, 2), (1, 3), (2, 3)])                 # K_4 without an edge
K4 = graph(range(4), list(combinations(range(4), 2)))
NAMES = {                                                                           # Figure 2 of the paper
    "path P5": P5,
    "fork": graph(range(5), [(0, 1), (0, 2), (0, 3), (3, 4)]),
    "banner": graph(range(5), [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4)]),
    "dart": graph(range(5), [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (0, 4)]),
    "house": graph(range(5), [(0, 1), (0, 2), (1, 2), (1, 3), (2, 4), (3, 4)]),
    "gem": graph(range(5), [(0, 1), (1, 2), (2, 3), (4, 0), (4, 1), (4, 2), (4, 3)]),
    "kite": graph(range(5), [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4)]),
    "tadpole": graph(range(5), [(0, 1), (1, 2), (0, 2), (2, 3), (3, 4)]),
    "bull": graph(range(5), [(0, 1), (1, 2), (0, 2), (0, 3), (1, 4)]),
}
HOUSE = NAMES["house"]
# Figure 3: Q has the vertices a_1, ..., a_4 = 0, ..., 3 and b_1, ..., b_4 = 4, ..., 7
Q_EDGES = list(combinations(range(4), 2)) + list(combinations(range(4, 8), 2)) + [(0, 4), (1, 5)]
Q = graph(range(8), Q_EDGES)
Q_COMPLEMENT = graph(range(8), [e for e in combinations(range(8), 2) if e not in Q_EDGES])
Q_MINUS = graph(range(7), Q_EDGES)                                                  # without the vertex b_4
R = graph(range(7), [(i, (i + 1) % 6) for i in range(6)] + [(0, 6), (2, 6), (4, 6)])


def connected_graphs(k):
    """all connected graphs with k vertices up to isomorphism; each has a connected subgraph with one vertex less"""
    if k == 1:
        return [K1]
    out = set()
    for ((_, edges),) in connected_graphs(k - 1):
        for r in range(1, k):
            for ends in combinations(range(k - 1), r):
                out.add(graph(range(k), list(edges) + [(v, k - 1) for v in ends]))
    return sorted(out)


def catalan(n):
    return comb(2 * n, n) // (n + 1)


def T(n, k):
    """the triangle A088617"""
    return comb(n + k, n) * comb(n, k) // (k + 1) if 0 <= k <= n else 0


# ----------------------------------------------------------------------------------------- Conjecture 2 and Corollary 4
def check_conjecture_2():
    count = 0
    for n in range(1, 6):
        for x in range(n + 1):
            for top in (P5, HOUSE):
                value = mu(n, union(times(x, top), times(n - x, P4)))
                require(value == (-1) ** (n - x) * T(n, x), "Schroeder numbers, n = %d, x = %d" % (n, x))
                count += 1
        for top in (P5, HOUSE):
            require(mu(n, times(n, top)) == catalan(n), "Catalan numbers, n = %d" % n)
            for r in range(5 * n + 1):
                require(mu(r, times(n, top)) == (-1) ** (r - n) * T(n, 2 * n - r), "all values below n copies")
                count += 1
    print("Conjecture 2 and Corollary 4 for at most 5 components: %d values, all as stated" % count)
    print("  mu(4 K_1, x P_5 + (4-x) P_4) for x = 0, ..., 4:", [mu(4, union(times(x, P5), times(4 - x, P4))) for x in range(5)])


# ------------------------------------------------------- Theorem 3: series with coefficients that are polynomials in t
def plus(p, q, factor=1):
    r = [0] * max(len(p), len(q))
    for i, c in enumerate(p):
        r[i] += c
    for i, c in enumerate(q):
        r[i] += factor * c
    while r and r[-1] == 0:
        r.pop()
    return r


def mal(p, q):
    r = [0] * (len(p) + len(q) - 1) if p and q else []
    for i, c in enumerate(p):
        for j, d in enumerate(q):
            r[i + j] += c * d
    return r


def add(A, B, factor=1):
    """sum of two series; a series is a dictionary: exponents of the variables -> polynomial in t"""
    C = dict(A)
    for e, q in B.items():
        C[e] = plus(C.get(e, []), q, factor)
    return {e: p for e, p in C.items() if p}


def mul(A, B, cap):
    """product of two series, without the terms whose exponents are larger than cap"""
    C = {}
    for e, p in A.items():
        for g, q in B.items():
            s = tuple(i + j for i, j in zip(e, g))
            if all(i <= c for i, c in zip(s, cap)):
                C[s] = plus(C.get(s, []), mal(p, q))
    return {e: p for e, p in C.items() if p}


def solve(a, b, cap):
    """the series Y with constant term 1 and (Y-t)(1-txY)^(a+b-1) = (1-t)(1-td_1Y)...(1-td_aY), equation (1) of the
    paper; the variables are d_1, ..., d_a, x"""
    zero = (0,) * (a + 1)
    unit = lambda i: tuple(int(i == j) for j in range(a + 1))
    one, t = {zero: [1]}, {zero: [0, 1]}
    Y = one
    for _ in range(sum(cap) + 1):                       # each round makes the terms of one more degree right
        right = {zero: [1, -1]}
        for i in range(a):
            right = mul(right, add(one, mul({unit(i): [0, 1]}, Y, cap), -1), cap)
        power = one
        for _ in range(a + b - 1):
            power = mul(power, add(one, mul({unit(a): [0, 1]}, Y, cap), -1), cap)
        Y = add(add(t, right), mul(add(Y, t, -1), add(one, power, -1), cap))
    return Y


def predicted(powers, i, j, k, exponents):
    """the coefficient of u^i v^j c^k d_1^... x^m in the series F of Theorem 3, as a polynomial in t"""
    if j > 1:
        return []
    first = [1] if i == 0 else [0] * (i - 1) + [-1, 1]
    second = [1] if j == 0 else [0, -1]
    third = mal([0] * k + [1], powers[k + 1].get(exponents, []))
    if k:
        third = plus(third, mal([0] * (k + 1) + [1], powers[k].get(exponents, [])), -1)
    return mal(mal(first, second), third)


def check_theorem_3(five):
    graphs = values = nonzero = 0
    seen = []
    for X in five:
        D = [d for d in (P4, PAW) if contains(X, d)]
        b = int(contains(X, union(P3, K1)))
        if contains(X, CLAW) or not D:
            continue
        a = len(D)
        seen.append((a, b))
        tops = [times(3, X), union(X, X, *D), union(X, P3, P3, *D), union(X, P3, K2, K1), union(X, D[0], D[0], D[-1])]
        below = {h for top in tops for h in all_below(top)}
        count = {h: [h.count(g[0]) for g in [K1, K2, P3] + D + [X]] for h in below}
        cap = tuple(max(c[i] for c in count.values()) for i in range(3, a + 4))
        Y = solve(a, b, cap)
        powers = [{(0,) * (a + 1): [1]}]
        for _ in range(max(c[2] for c in count.values()) + 1):
            powers.append(mul(powers[-1], Y, cap))
        for h in below:
            want = []
            if sum(count[h]) == len(h):                 # otherwise h has a component K_3, K_4, C_4 or K_4 without an edge
                want = predicted(powers, count[h][0], count[h][1], count[h][2], tuple(count[h][3:]))
            have = f(h)
            require(plus(have, want, -1) == [], "Theorem 3 for %r" % (h,))
            graphs += 1
            values += order(h) + 1
            nonzero += sum(v != 0 for v in have)
    require(sorted(seen) == [(1, 0)] * 5 + [(1, 1)] + [(2, 0)] * 4 + [(2, 1)], "the graphs X of Theorem 3")
    print("Theorem 3 for its %d graphs X: %d graphs G, %d values, %d of them not zero, all as stated" % (len(seen), graphs, values, nonzero))


# -------------------------------------------------------------------------------- Theorem 5: graphs with five vertices
def check_theorem_5(five):
    require(len(five) == 21, "number of connected graphs with five vertices")
    kinds = {}
    for X in five:
        s = sum(contains(X, h) for h in (P4, PAW, union(P3, K1)))
        kinds.setdefault(s, []).append(X)
        for n in range(1, 5):
            want = 0 if s <= 1 else catalan(n) if s == 2 else comb(3 * n + 1, n) // (n + 1)
            require(mu(n, times(n, X)) == want, "Theorem 5 for %r, n = %d" % (X, n))
    require(sorted(kinds[2] + kinds[3]) == sorted(NAMES.values()) and kinds[3] == [NAMES["bull"]], "the graphs of Figure 2")
    print("Theorem 5 for all 21 connected graphs with five vertices, n <= 4: all as stated")
    print("  the graphs of Figure 2:", ", ".join(NAMES))
    print("  mu(n K_1, n bull) for n = 1, ..., 4:", [mu(n, times(n, NAMES["bull"])) for n in range(1, 5)])


# ------------------------------------------------------------------------------- the lemmas, for all graphs of order <= 7
def check_lemmas(connected, every):
    null = set()                                        # null graphs, found with the criterion of Lemma 12
    for Z in sorted(connected):
        inner = [h for h in all_below(Z) if h != Z and not any((part,) in null for part in h)]
        if any(len(H) == 1 and order(H) >= 2 and all(contains(H, h) for h in inner) for H in inner):
            null.add(Z)
    require({K3, K4, C4, DIAMOND} <= null and not {K2, P3, P4, PAW, CLAW} & null, "null graphs with at most four vertices")
    for g in every:
        i, j = g.count(K1[0]), g.count(K2[0])
        want = f(tuple(part for part in g if part not in (K1[0], K2[0])))
        if i:
            want = mal([0] * (i - 1) + [-1, 1], want)   # Lemma 10
        if j:
            want = mal([0, -1], want) if j == 1 else [] # Lemma 11
        if any((part,) in null for part in g):
            want = []                                   # Lemma 12
        require(plus(f(g), want, -1) == [], "Lemmas 10 to 12 for %r" % (g,))
        if i == 0:                                      # Lemma 14: t^c divides f(g)
            require(all(v == 0 for v in f(g)[:len(g)]), "Lemma 14 for %r" % (g,))
    print("Lemmas 10, 11, 12 and 14 for all %d graphs with at most 7 vertices: true" % len(every))
    # weakly null graphs: mu(c K_1, G + Z) = 0, where c is the number of components of G + Z
    weak = [CLAW] + [X for X in connected if order(X) == 5 and contains(X, CLAW)
                     and sum(contains(X, h) for h in (P4, PAW, union(P3, K1))) <= 1]
    count = 0
    for Z in weak:
        for g in every:
            if K1[0] not in g and order(g) <= 6:
                require(mu(len(g) + 1, union(g, Z)) == 0, "Lemma 15 for %r and %r" % (Z, g))
                count += 1
    require(len(weak) == 5, "weakly null graphs")
    print("Lemma 15 for the claw and four graphs with five vertices: %d values, all zero" % count)


# --------------------------------------------------------------------- Theorem 7: level numbers, and Table 1: all small intervals
def is_unimodal(numbers):
    i = 1
    while i < len(numbers) and numbers[i - 1] <= numbers[i]:
        i += 1
    while i < len(numbers) and numbers[i - 1] >= numbers[i]:
        i += 1
    return i == len(numbers)


def levels(top, only_connected):
    """level numbers of [K_1, top]; a connected graph below a connected graph is reached through connected graphs"""
    rows = [{top}]
    while order(next(iter(rows[-1]))) > 1:
        rows.append({h for g in rows[-1] for h in smaller(g) if len(h) == 1 or not only_connected})
    return [len(row) for row in reversed(rows)]


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


count_bits = getattr(int, "bit_count", lambda mask: bin(mask).count("1"))


class SmallGraphs:
    """all graphs with 1 to 7 vertices with their numbers, and the sets below and above them as bit masks"""

    def __init__(self, every):
        self.graphs = sorted((g for g in every if g), key=order)
        self.number = {g: i for i, g in enumerate(self.graphs)}
        self.size = [order(g) for g in self.graphs]
        self.level = [sum(1 << i for i, k in enumerate(self.size) if k == n) for n in range(8)]
        self.all = (1 << len(self.graphs)) - 1
        self.connected = sum(1 << i for i, g in enumerate(self.graphs) if len(g) == 1)
        self.down, self.up = [], [0] * len(self.graphs)
        for i, g in enumerate(self.graphs):
            self.down.append(1 << i)
            for h in smaller(g):
                if h:
                    self.down[i] |= self.down[self.number[h]]
            for j in bits(self.down[i]):
                self.up[j] |= 1 << i

    def level_numbers(self, h, below, n):
        """level numbers of [H, G]; G has n vertices, `below` is the set of all graphs < G"""
        inside = below & self.up[h]
        return [count_bits(inside & self.level[k]) for k in range(self.size[h], n)] + [1]

    def is_boolean(self, h, below, numbers):
        """is [H, G] a Boolean lattice? Every graph F in it has to be determined by the set of the minimal graphs > H below F. If F has k
        vertices more than H, this set must have k elements, and there must be 2^k graphs between H and F"""
        r = len(numbers) - 1
        if numbers != [comb(r, k) for k in range(r + 1)]:
            return False
        if r <= 1:
            return True
        inside = below & self.up[h]
        atoms = inside & self.level[self.size[h] + 1]
        seen = set()
        for i in bits(inside):
            key, k = self.down[i] & atoms, self.size[i] - self.size[h]
            if key in seen or count_bits(key) != k or count_bits(self.down[i] & self.up[h]) != 1 << k:
                return False
            seen.add(key)
        return True

    def moebius_from_the_top(self, below):
        """mu(H, G) for all H < G"""
        value, not_zero = {}, 0
        for h in reversed(list(bits(below))):
            v = -1 - sum(value[k] for k in bits(self.up[h] & not_zero))
            value[h] = v
            if v:
                not_zero |= 1 << h
        return value


def check_small_intervals(every):
    require(levels(Q, False) == levels(Q_COMPLEMENT, False) == [1, 2, 3, 6, 5, 6, 2, 1], "level numbers of Q")
    require(levels(R, True) == [1, 1, 1, 3, 2, 3, 1], "level numbers of R")
    require(levels(Q, True) == [1, 1, 2, 4, 3, 4, 2, 1] and levels(Q_MINUS, True) == [1, 1, 2, 4, 3, 4, 1], "connected graphs below Q")
    S = SmallGraphs(every)
    table = {n: [0, 0, 0, 0] for n in range(1, 9)}      # n: graphs, intervals, mu = 0, Boolean lattices

    def study(below, n, weight):
        """counts the intervals [H, G] with a given G for Table 1. Is one of them not unimodal?"""
        row, exception = table[n], False
        row[0] += weight
        row[1] += weight                                # the interval [G, G]
        row[3] += weight
        value = S.moebius_from_the_top(below)
        for h, v in value.items():
            numbers = S.level_numbers(h, below, n)
            row[1] += weight
            row[2] += weight * (v == 0)
            row[3] += weight * S.is_boolean(h, below, numbers)
            exception = exception or not is_unimodal(numbers)
        return exception

    for i, g in enumerate(S.graphs):
        require(not study(S.down[i] ^ 1 << i, order(g), 1), "Theorem 7 (c) for %r" % (g,))
    found = []
    for i in bits(S.connected):
        below = (S.down[i] ^ 1 << i) & S.connected
        if any(not is_unimodal(S.level_numbers(h, below, S.size[i])) for h in bits(below)):
            found.append(S.graphs[i])
    require(sorted(found) == sorted([Q_MINUS, R]), "tops with at most 7 vertices for connected graphs")
    # Graphs with 8 vertices: a graph with 7 vertices and a new vertex. Deleting an old vertex v gives a graph with 6 vertices
    # and a new vertex, so all subgraphs with 7 vertices can be looked up in a table for the 156 graphs with 6 vertices.
    six, seven = [[g for g in S.graphs if order(g) == k] for k in (6, 7)]
    extended = {}
    for s in six:
        for ends in range(64):
            extended[s, ends] = S.number[graph(range(7), edges_of(s) + [(v, 6) for v in range(6) if ends >> v & 1])]
    cards = {}
    for g in seven:
        without = []
        for v in range(7):
            s, place = placed([u for u in range(7) if u != v], edges_of(g))
            without.append((s, [(1 << u, 1 << place[u]) for u in range(7) if u != v]))
        for ends in range(128):
            key = frozenset([S.number[g]] + [extended[s, sum(new for old, new in move if ends & old)] for s, move in without])
            cards.setdefault(key, (g, ends))
    # 12346 is the number of graphs with 8 vertices, so all of them occur, and no two of them have the same subgraphs with 7 vertices
    require(len(cards) == 12346, "number of graphs with 8 vertices")
    found = set()
    for key, (g, ends) in cards.items():
        edges = len(edges_of(g)) + count_bits(ends)
        if edges <= 14:                                 # taking complements does not change the order, and K_8 has 28 edges
            below = 0
            for i in key:
                below |= S.down[i]
            if study(below, 8, 1 if edges == 14 else 2):
                found.add(graph(range(8), edges_of(g) + [(v, 7) for v in range(7) if ends >> v & 1]))
    require(found == {Q, Q_COMPLEMENT}, "tops with 8 vertices")
    require(table[8][0] == 12346, "number of graphs with 8 vertices")
    print("Theorem 7: level numbers of Q and R as stated. The intervals with a top of at most 7 vertices are unimodal. Among the 12346 graphs")
    print("  with 8 vertices only Q and its complement are tops of intervals that are not unimodal. For connected graphs the smallest tops")
    print("  have 7 vertices, they are R and Q without a vertex of degree 3")
    print("Table 1:  n  graphs  intervals  mu = 0  Boolean")
    for n in range(4, 9):
        graphs, intervals, zero, boolean = table[n]
        print("        %3d  %6d  %9d  %5.1f%%  %6.1f%%   (%d, %d)" % (n, graphs, intervals, 100 * zero / intervals, 100 * boolean / intervals, zero, boolean))
    sums = [[sum(table[k][i] for k in range(1, n + 1)) for i in (2, 1)] for n in range(4, 8)]
    require(sums == [[20, 81], [111, 399], [725, 2857], [5943, 32631]], "intervals with mu = 0 and at most n vertices")
    print("  intervals with at most n = 4, 5, 6, 7 vertices and mu = 0:", ", ".join("%d of %d" % tuple(s) for s in sums))


# ------------------------------------------------------------------------------------------------- numbers in Section 9
def check_questions():
    values = [mu(n, times(n, path(6))) for n in range(1, 7)]
    require(values == [-1, 3, -14, 81, -533, 3822], "copies of the path with six vertices")
    tree = graph(range(13), [(0, 1), (1, 2), (1, 3), (0, 4), (4, 5), (4, 6), (0, 7), (7, 8), (8, 9), (0, 10), (10, 11), (11, 12)])
    require(levels(tree, True) == [1, 1, 1, 2, 3, 5, 9, 8, 9, 7, 5, 2, 1], "the tree with 13 vertices")
    print("Section 9: mu(n K_1, n P_6) =", values, "and the numbers of subtrees of the tree with 13 vertices are as stated")


def main():
    connected = [g for k in range(1, 8) for g in connected_graphs(k)]
    require([sum(order(g) == k for g in connected) for k in range(1, 8)] == [1, 1, 2, 6, 21, 112, 853], "connected graphs")
    five = [g for g in connected if order(g) == 5]
    every = {(): 0}
    for part in sorted(connected):                      # all multisets of components with at most 7 vertices
        for g in list(every):
            h = union(g, part)
            while order(h) <= 7:
                every[h] = 0
                h = union(h, part)
    require(len(every) == 1 + 1 + 2 + 4 + 11 + 34 + 156 + 1044, "number of graphs with at most 7 vertices")
    for check, data in ((check_questions, ()), (check_conjecture_2, ()), (check_theorem_3, (five,)), (check_theorem_5, (five,)),
                        (check_lemmas, (connected, every)), (check_small_intervals, (every,))):
        check(*data)
        print("  %.1f seconds" % (time.time() - START), flush=True)
    print("CONFIRMED")


main()
