#!/usr/bin/env python3
"""Second check of the paper "Intervals in the poset of graphs". No code in common with verify.py.

Python 3.8 or later, no other packages. The last line is CONFIRMED, or the program stops with an error.

What is done differently here:
- Connected graphs with at most five vertices are recognized by their degrees and their number of triangles.
- H <= G is decided by placing the components of H into the components of G, not by deleting vertices.
- The Moebius function is computed from the top: mu(G,G) = 1, and mu(H,G) = -(sum of mu(K,G) over all K with H < K <= G).
- Equation (1) of the paper is not solved. The computed values are inserted into it.
- The numbers T(n,k) are found by counting Schroeder paths.
- Level numbers are counted with all sets of vertices, and the small graphs are classified as orbits of numbered graphs.
"""
import random
import sys
import time
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product

START = time.time()


def fail(text):
    sys.exit("ERROR: " + text)


# --------------------------------------------------------------------- connected graphs with at most five vertices
def pieces(matrix, chosen):
    """the components of the subgraph induced by the chosen vertices, each described by (order, degrees, triangles)"""
    chosen, found = list(chosen), []
    while chosen:
        block = {chosen[0]}
        while True:
            more = {v for v in chosen if v not in block and any(matrix[v][u] for u in block)}
            if not more:
                break
            block |= more
        chosen = [v for v in chosen if v not in block]
        degrees = tuple(sorted(sum(matrix[v][u] for u in block) for v in block))
        triangles = sum(matrix[u][v] and matrix[v][w] and matrix[u][w] for u, v, w in combinations(sorted(block), 3))
        found.append((len(block), degrees, triangles))
    return tuple(sorted(found))


INSIDE = {}                             # description of a connected graph Z -> the set of all induced subgraphs of Z
for size in range(1, 6):
    spots = [(i, j) for j in range(size) for i in range(j)]
    for bits in product((0, 1), repeat=len(spots)):
        matrix = [[0] * size for _ in range(size)]
        for (i, j), bit in zip(spots, bits):
            matrix[i][j] = matrix[j][i] = bit
        whole = pieces(matrix, range(size))
        if len(whole) == 1:
            subgraphs = frozenset(pieces(matrix, [v for v in range(size) if mask >> v & 1]) for mask in range(1 << size))
            # two graphs with the same description must have the same induced subgraphs
            if INSIDE.setdefault(whole[0], subgraphs) != subgraphs:
                fail("the description does not determine the graph")
if [sum(z[0] == size for z in INSIDE) for size in range(1, 6)] != [1, 1, 2, 6, 21]:
    fail("number of connected graphs")          # these are the known numbers, so different graphs have different descriptions

DOT, EDGE, PATH3 = (1, (0,), 0), (2, (1, 1), 0), (3, (1, 1, 2), 0)
PATH4, PAW, CLAW = (4, (1, 1, 2, 2), 0), (4, (1, 2, 2, 3), 1), (4, (1, 1, 1, 3), 0)
PATH5, HOUSE = (5, (1, 1, 2, 2, 2), 0), (5, (2, 2, 2, 3, 3), 1)
BULL = (5, (1, 1, 2, 3, 3), 1)


# ------------------------------------------------------------------------------------- the order and the Moebius function
def vertices(G):
    return sum(z[0] for z in G)


def without(H, part):
    """the components of H that remain when those of part are taken away, or None if this is impossible"""
    rest = list(H)
    for z in part:
        if z not in rest:
            return None
        rest.remove(z)
    return tuple(rest)


@lru_cache(maxsize=None)
def fits(H, G):
    """is H an induced subgraph of G? The first component of G takes some of the components of H, the others take the rest"""
    if not H:
        return True
    if vertices(H) > vertices(G):
        return False
    for part in INSIDE[G[0]]:
        rest = without(H, part)
        if rest is not None and fits(rest, G[1:]):
            return True
    return False


def everything_below(G):
    lower = {()}
    for z in G:
        lower = {tuple(sorted(H + part)) for H in lower for part in INSIDE[z]}
    return lower


@lru_cache(maxsize=None)
def from_the_top(G):
    """[mu(0 K_1, G), mu(1 K_1, G), mu(2 K_1, G), ...]"""
    value = {G: 1}
    for H in sorted(everything_below(G) - {G}, key=vertices, reverse=True):
        total = sum(v for K, v in value.items() if vertices(K) > vertices(H) and fits(H, K))
        if total:
            value[H] = -total
    result = [value.get((DOT,) * n, 0) for n in range(vertices(G) + 1)]
    while result and result[-1] == 0:
        result.pop()
    return result


def number(n, G):
    values = from_the_top(tuple(sorted(G)))
    return values[n] if n < len(values) else 0


# -------------------------------------------------------------------------------------------- Conjecture 2 and Theorem 5
def schroeder_paths(n):
    """[number of paths from (0,0) to (2n,0), never below the axis, with steps (1,1), (1,-1), (2,0) and exactly k steps (1,1)], k = 0..n"""
    counts = [0] * (n + 1)

    def walk(x, height, ups):
        if x == 2 * n:
            counts[ups] += height == 0
            return
        if x + height < 2 * n:
            walk(x + 1, height + 1, ups + 1)
            if x + 2 <= 2 * n:
                walk(x + 2, height, ups)
        if height:
            walk(x + 1, height - 1, ups)

    walk(0, 0, 0)
    return counts


def ternary_pairs(n):
    """number of pairs of ternary trees with n inner vertices together; the formula for it is binom(3n+1,n)/(n+1)"""
    trees = [1]
    for m in range(1, n + 1):
        trees.append(sum(trees[i] * trees[j] * trees[m - 1 - i - j] for i in range(m) for j in range(m - i)))
    return sum(trees[i] * trees[n - i] for i in range(n + 1))


def conjecture_2():
    for n in range(1, 4):
        row = schroeder_paths(n)
        for top in (PATH5, HOUSE):
            for x in range(n + 1):
                if number(n, (top,) * x + (PATH4,) * (n - x)) != (-1) ** (n - x) * row[x]:
                    fail("Schroeder numbers for n = %d, x = %d" % (n, x))
            if [number(n + r, (top,) * n) for r in range(n + 1)] != [(-1) ** r * row[n - r] for r in range(n + 1)]:
                fail("the values below %d copies" % n)
    print("Conjecture 2 and Corollary 4 for n <= 3, compared with the numbers of Schroeder paths", *map(schroeder_paths, (1, 2, 3)))


def theorem_5():
    count = {0: 0, 1: 0, 2: 0, 3: 0}
    for X in sorted(z for z in INSIDE if z[0] == 5):
        s = sum(h in INSIDE[X] for h in ((PATH4,), (PAW,), (DOT, PATH3)))
        count[s] += 1
        for n in range(1, 4):
            want = {0: 0, 1: 0, 2: schroeder_paths(n)[n], 3: ternary_pairs(n)}[s]
            if number(n, (X,) * n) != want:
                fail("Theorem 5 for %r, n = %d" % (X, n))
    print("Theorem 5 for all 21 connected graphs with five vertices and n <= 3; number of graphs with s = 0, 1, 2, 3:", list(count.values()))


# ----------------------------------------------------------------------------------------- Theorem 3 and its Lemma 13
def data(X):
    """the graphs D_1, ..., D_a and the number b for X, or None if X does not satisfy the conditions of Theorem 3"""
    if (CLAW,) in INSIDE[X]:
        return None
    D = [d for d in (PATH4, PAW) if (d,) in INSIDE[X]]
    return (D, int((DOT, PATH3) in INSIDE[X])) if D else None


def family(X, D, size):
    """all graphs k P_3 + l_1 D_1 + ... + l_a D_a + m X with at most `size` components, with their numbers (k, l_1, ..., m)"""
    kinds = [PATH3] + D + [X]
    for n in range(size + 1):
        for G in combinations_with_replacement(kinds, n):
            yield tuple(G.count(z) for z in kinds), tuple(sorted(G))


def largest(G, H):
    """the largest j with H + j K_1 <= G"""
    j = 0
    while fits(tuple(sorted(H + (DOT,) * (j + 1))), G):
        j += 1
    return j


def lemma_13(size):
    pairs = 0
    for X in INSIDE:
        if X[0] < 5 or not data(X):
            continue
        D, b = data(X)
        for (k, *l, m), G in family(X, D, size):
            for (k1, *l1, m1), H in family(X, D, size):
                e = [i - j for i, j in zip(l1, l)]
                p, j = sum(max(i, 0) for i in e), m - m1
                J = k + j - sum(e)
                pairs += 1
                if fits(H, G) != (p <= j and k1 <= J):
                    fail("Lemma 13 (a)")
                if not fits(H, G):
                    continue
                kappa = largest(G, H)
                if kappa != 2 * (J - k1) + b * (j - p):
                    fail("Lemma 13 (b)")
                edge = tuple(sorted(H + (EDGE,)))
                with_edge = largest(G, edge) if fits(edge, G) else None
                # beta = t^kappa - t^(with_edge + 1) has to be t^kappa, or t^kappa - t^(kappa-1), or 0
                if k1 == J:
                    good = with_edge is None
                elif min(e) >= 0 and (b == 1 or j == p):
                    good = with_edge == kappa - 2
                else:
                    good = with_edge == kappa - 1
                if not good:
                    fail("Lemma 13 (c)")
    print("Lemma 13 for %d pairs of graphs with at most %d components: true" % (pairs, size))


def times(A, B, size):
    """product of two series: dictionary (exponents) -> {power of t: coefficient}, only terms of degree <= size"""
    C = {}
    for u, p in A.items():
        for v, q in B.items():
            if sum(u) + sum(v) <= size:
                into = C.setdefault(tuple(i + j for i, j in zip(u, v)), {})
                for i, c in p.items():
                    for j, d in q.items():
                        into[i + j] = into.get(i + j, 0) + c * d
    return C


def combine(*terms):
    C = {}
    for factor, A in terms:
        for u, p in A.items():
            into = C.setdefault(u, {})
            for i, c in p.items():
                into[i] = into.get(i, 0) + factor * c
    return C


def is_zero(A):
    return not any(c for p in A.values() for c in p.values())


def equation_1(X, size):
    D, b = data(X)
    a, none = len(D), (0,) * (len(D) + 1)
    unit = [tuple(int(i == j) for j in range(a + 1)) for i in range(a + 1)]
    values = {key: dict(enumerate(from_the_top(G))) for key, G in family(X, D, size)}
    Y = {key[1:]: p for key, p in values.items() if key[0] == 0}
    one, t = {none: {0: 1}}, {none: {1: 1}}
    left = combine((1, Y), (-1, t))
    for _ in range(a + b - 1):
        left = times(left, combine((1, one), (-1, times({unit[a]: {1: 1}}, Y, size))), size)
    right = {none: {0: 1, 1: -1}}
    for i in range(a):
        right = times(right, combine((1, one), (-1, times({unit[i]: {1: 1}}, Y, size))), size)
    if not is_zero(combine((1, left), (-1, right))):
        fail("equation (1) for %r" % (X,))
    # the components P_3: the coefficient of c^k is t^k Y^(k+1) - t^(k+1) Y^k
    powers = [one, Y]
    for k in range(1, size + 1):
        powers.append(times(powers[-1], Y, size))
        want = combine((1, times({none: {k: 1}}, powers[k + 1], size)), (-1, times({none: {k + 1: 1}}, powers[k], size)))
        have = {key[1:]: p for key, p in values.items() if key[0] == k}
        want = {u: p for u, p in want.items() if sum(u) + k <= size}
        if not is_zero(combine((1, want), (-1, have))):
            fail("components P_3 for %r" % (X,))
    return len(values)


# ------------------------------------------------------------------------------------------------------- level numbers
def two_cliques(m):
    """Q_m: complete graphs on a_1, ..., a_2m and on b_1, ..., b_2m, and the edges a_i b_i for i <= m. Returns the triples
    (p, q, i) of all induced subgraphs: p and q vertices in the two parts, p >= q, and i of the m edges"""
    triples = set()
    for a_in, a_out, b_in, b_out in product(range(m + 1), repeat=4):    # numbers of chosen vertices with index <= m and > m
        for i in range(max(0, a_in + b_in - m), min(a_in, b_in) + 1):   # number of common indices <= m
            p, q = a_in + a_out, b_in + b_out
            if p + q:
                triples.add((max(p, q), min(p, q), i))
    return triples


def level_numbers(m):
    """level numbers of [K_1, Q_m], for all graphs and for connected graphs; the graphs are told apart by `pieces`"""
    found = [set() for _ in range(4 * m + 1)]
    for p, q, i in two_cliques(m):
        n = p + q
        matrix = [[int(u != v and (u < p) == (v < p) or abs(u - v) == p and min(u, v) < i) for v in range(n)] for u in range(n)]
        found[n].add(pieces(matrix, range(n)))
    return [len(s) for s in found[1:]], [sum(len(g) == 1 for g in s) for s in found[1:]]


def subsets(edges, n):
    """level numbers of [K_1, G] for all graphs and for connected graphs: all sets of vertices of G, isomorphism by trying all bijections"""
    joined = [[int((u, v) in edges or (v, u) in edges) for v in range(n)] for u in range(n)]
    every, connected = [], []
    for k in range(1, n + 1):
        classes = []
        for A in combinations(range(n), k):
            shape = pieces(joined, A)
            if not any(shape == other and any(all(joined[A[i]][A[j]] == joined[B[i]][B[j]] for i in range(k) for j in range(i))
                                              for B in permutations(first)) for other, first in classes):
                classes.append((shape, A))
        every.append(len(classes))
        connected.append(sum(len(shape) == 1 for shape, _ in classes))
    return every, connected


def peaks(numbers):
    """the places k = 1, 2, ... of the strict local maxima"""
    row = [0] + numbers + [0]
    return [k for k in range(1, len(row) - 1) if row[k - 1] < row[k] > row[k + 1]]


def theorem_7():
    if len(two_cliques(2)) != 27:                       # Table 3 has 26 graphs, because (1,1)_1 and (2,0)_0 are both K_2
        fail("Table 3")
    q_edges = set(combinations(range(4), 2)) | set(combinations(range(4, 8), 2)) | {(0, 4), (1, 5)}
    for numbers in (level_numbers(2), subsets(q_edges, 8)):
        if numbers != ([1, 2, 3, 6, 5, 6, 2, 1], [1, 1, 2, 4, 3, 4, 2, 1]):
            fail("level numbers of Q")
    cube = {(u, u ^ bit) for u in range(8) for bit in (1, 2, 4)}
    if subsets({(u, v) for u, v in cube if u < 7 and v < 7}, 7)[1] != [1, 1, 1, 3, 2, 3, 1]:
        fail("level numbers of the cube without a vertex")
    print("Theorem 7 (a) and (b): the level numbers of Q and of the cube without a vertex are as stated")
    for m in (2, 4, 6):
        every, connected = level_numbers(m)
        for k in range(2 * m, 3 * m + 1):
            if every[k - 1] != sum(min(q, m) + 1 for q in range(k - 2 * m, k // 2 + 1)):
                fail("level numbers of Q_%d" % m)
        want = list(range(2 * m, 3 * m + 1, 2))
        if peaks(every) != want or peaks(connected) != want:
            fail("peaks of Q_%d" % m)
        print("Proposition 16 for m = %d: %s, peaks at %s" % (m, every, want))


def small_graphs(limit):
    """no interval with a top of at most `limit` vertices fails to be unimodal, for all graphs and for connected graphs.
    Isomorphism classes are found as orbits of the numbered graphs under exchanges of neighboring numbers."""
    below = {}                                          # (n, class) -> set of all classes below, as pairs (n, class)
    connected = set()
    previous = {}
    for n in range(1, limit + 1):
        spot = {pair: i for i, pair in enumerate(combinations(range(n), 2))}
        leader = {}
        for g in range(1 << len(spot)):
            if g in leader:
                continue
            leader[g], todo = g, [g]
            while todo:
                h = todo.pop()
                for s in range(n - 1):
                    turn = lambda v: s + 1 if v == s else s if v == s + 1 else v
                    image = sum(1 << spot[tuple(sorted((turn(u), turn(v))))] for (u, v), i in spot.items() if h >> i & 1)
                    if image not in leader:
                        leader[image] = g
                        todo.append(image)
            under = {(n, g)}
            if n > 1:
                old = {pair: i for i, pair in enumerate(combinations(range(n - 1), 2))}
                for v in range(n):
                    short = lambda u: u - (u > v)
                    h = sum(1 << old[short(a), short(b)] for (a, b), i in spot.items() if g >> i & 1 and v not in (a, b))
                    under |= below[n - 1, previous[h]]
            below[n, g] = under
            reached = {0}
            for _ in range(n):
                reached |= {w for (a, b), i in spot.items() if g >> i & 1 for u, w in ((a, b), (b, a)) if u in reached}
            if len(reached) == n:
                connected.add((n, g))
        previous = leader
    count = 0
    for allowed in (set(below), connected):
        for top in allowed:
            for bottom in below[top] & allowed:
                numbers = [0] * (limit + 1)
                for F in below[top] & allowed:
                    if bottom in below[F]:
                        numbers[F[0]] += 1
                row = numbers[bottom[0]:top[0] + 1]
                high = row.index(max(row))
                if row[:high + 1] != sorted(row[:high + 1]) or row[high:] != sorted(row[high:], reverse=True):
                    fail("an interval with a top of %d vertices is not unimodal" % top[0])
                count += 1
    print("All %d intervals with tops of at most %d vertices, for all graphs and for connected graphs, are unimodal" % (count, limit))
    # Table 1 for n <= limit. In a Boolean lattice every element is determined by the set of the coatoms above it
    found = []
    for n in range(4, limit + 1):
        intervals = zero = boolean = 0
        for top in below:
            if top[0] != n:
                continue
            for bottom in below[top]:
                inside = sorted(F for F in below[top] if bottom in below[F])
                value = {}
                for F in inside:
                    value[F] = 1 if F == bottom else -sum(v for K, v in value.items() if K in below[F])
                coatoms_ = [F for F in inside if F[0] == n - 1]
                above = {F: frozenset(C for C in coatoms_ if F in below[C]) for F in inside}
                r = n - bottom[0]
                intervals += 1
                zero += value[top] == 0
                boolean += (len(coatoms_) == r and len(inside) == len(set(above.values())) == 2 ** r
                            and all((F in below[K]) == (above[F] >= above[K]) for F in inside for K in inside))
        found.append((n, intervals, zero, boolean))
    if found != [(4, 62, 18, 39), (5, 318, 91, 166), (6, 2458, 614, 1126)]:
        fail("Table 1")
    print("Table 1 for n = 4, 5, 6 (n, intervals, mu = 0, Boolean lattices):", *found)


# ------------------------------------------------------------------------------------- Section 2: good sets of vertices
def is_good(near, n, A):
    """is A good for the graph? near[v] is the set of the neighbors of v as a bit mask"""
    inside = sum(1 << v for v in A)
    outside = [near[v] & inside for v in range(n) if not inside >> v & 1]
    if len(set(outside)) < len(outside):
        return False
    everything = (1 << n) - 1

    def other(images, used, moved):
        """can the map that sends the first vertices of A to `images` be extended to an embedding different from the identity?"""
        i = len(images)
        if i == len(A):
            return moved
        free = everything & ~used
        for a, image in zip(A, images):
            free &= near[image] if near[A[i]] >> a & 1 else ~near[image]
        while free:
            low = free & -free
            free ^= low
            v = low.bit_length() - 1
            if other(images + [v], used | low, moved or v != A[i]):
                return True
        return False

    return not other([], 0, False)


def good_sets(samples):
    random.seed(2026)
    rows = []
    for n in (20, 30, 40):
        good = 0
        for _ in range(samples):
            near = [0] * n
            for u, v in combinations(range(n), 2):
                if random.getrandbits(1):
                    near[u] |= 1 << v
                    near[v] |= 1 << u
            good += is_good(near, n, [v for v in range(n) if random.getrandbits(1)])
        rows.append((n, good))
    print("Random graphs with n vertices and random sets A of vertices, %d of each kind; number of good sets:" % samples,
          ", ".join("%d for n = %d" % (good, n) for n, good in rows))


def coatoms():
    """the intervals from s K_1 to K_{2,s} and to K_{1,1,s} have the only coatom K_{1,s}"""
    for s, tops, star in ((2, ((4, (2, 2, 2, 2), 0), (4, (2, 2, 3, 3), 2)), PATH3), (3, ((5, (2, 2, 2, 3, 3), 0), (5, (2, 2, 2, 4, 4), 3)), CLAW)):
        for top in tops:
            interval = {H for H in everything_below((top,)) if fits((DOT,) * s, H)}
            if interval != {(DOT,) * s, (star,), (top,)}:
                fail("the example on coatoms")
    print("The intervals [s K_1, K_{2,s}] and [s K_1, K_{1,1,s}] for s = 2, 3 have the same coatoms")


def main():
    conjecture_2()
    theorem_5()
    lemma_13(3)
    good = [X for X in INSIDE if X[0] == 5 and data(X)]
    if len(good) != 11:
        fail("number of graphs X in Theorem 3")
    graphs = sum(equation_1(X, 3 if X in (PATH5, HOUSE, BULL) else 2) for X in good)
    print("Equation (1) with the values for %d graphs inserted, for all 11 graphs X of Theorem 3: true" % graphs)
    print("  %.1f seconds" % (time.time() - START), flush=True)
    theorem_7()
    print("  %.1f seconds" % (time.time() - START), flush=True)
    small_graphs(6)
    print("  %.1f seconds" % (time.time() - START), flush=True)
    good_sets(20)
    coatoms()
    print("  %.1f seconds" % (time.time() - START))
    print("CONFIRMED")


main()
