#!/usr/bin/env python3
"""Exact checks (integers only, standard library) for the paper "Every violation of a holographic entropy inequality needs
six kinds of regions around one causally connected group of surfaces".

 1. All 32 maps f for the cyclic five-party inequality are contractions with the right values.
 2. Every cluster with parts of at most four of the five surfaces: the inequality is a sum of the listed instances of
    strong subadditivity (SSA) and monogamy (MMI), for all constants, all missing indices and all 32 maps.
 3. The three-set form of MMI (Lemma 6) is a sum of MMI and SSA.
 4. The example with three half cubes (Section 6): contraction map, and a function with SA and MMI that violates it.
 5. The two identities of Section 7.
 6. The inequality of the known violation (Section 4): contraction map, six different vectors, pairwise crossing regions.
 7. A contraction map with real values (Section 2) and its splitting at the levels into a map with values 0 and 1.

Sets are bit masks over cells. A certificate is a list of moves; the program replays the moves on a list of sets with
multiplicities and compares the end with the smaller side. Nothing is searched. Controls: wrong certificates and a
wrong map must be rejected. The last line is "RESULT ALL CHECKS PASSED" only if every check holds.
"""
import itertools
import sys
from collections import Counter

OK = True


def report(name, good, info=""):
    global OK
    OK = OK and bool(good)
    print(("ok      " if good else "FAILED  ") + name + (("  " + info) if info else ""))


# ---------------------------------------------------------------- the map f of the cyclic inequality
def bits(w, n=5):
    return [w >> j & 1 for j in range(n)]


def fmap(choice, valley=True):
    """f(w) as a set of labels 0..4 (Y_0..Y_4) and 5 (V). choice[j]=0: b_j to Y_j, 1: b_j to Y_(j-1)."""
    table = []
    for w in range(32):
        b = bits(w)
        v = {k for k in range(5) if b[k] and b[(k + 1) % 5] and not b[(k + 3) % 5]}
        for j in range(5):
            if valley and sum(b) == 2 and b[j - 1] and b[(j + 1) % 5]:
                v.add((j - choice[j]) % 5)
        if w:
            v.add(5)
        table.append(frozenset(v))
    return table


def is_contraction(f, n=5):
    return all(len(f[w] ^ f[w ^ (1 << j)]) <= 1 for w in range(1 << n) for j in range(n))


# party A_p lies in X_j = A_j A_(j+1) A_(j+2) for j = p-2, p-1, p, and in Y_k = A_(k+1) A_(k+2) for k = p-2, p-1
PARTY = [sum(1 << ((p - i) % 5) for i in range(3)) for p in range(5)]


def right_values(f):
    return f[0] == frozenset() and all(f[PARTY[p]] == {(p - 2) % 5, (p - 1) % 5, 5} for p in range(5))


CHOICES = list(itertools.product((0, 1), repeat=5))
good = [c for c in CHOICES if is_contraction(fmap(c)) and right_values(fmap(c))]
report("map f: contraction with the right values", len(good) == 32, "%d of 32 choices" % len(good))
report("control: without the valley cells f is not a contraction", not is_contraction(fmap((0,) * 5, valley=False)))


# ---------------------------------------------------------------- replay of certificates
class Ledger:
    """Multiset of sets modulo complement. Every move replaces sets by sets whose entropies have at most the same sum."""

    def __init__(self, ncells, start):
        self.full = (1 << ncells) - 1
        self.c = Counter()
        for s in start:
            self.c[self.canon(s)] += 1

    def canon(self, s):
        return min(s, self.full ^ s)

    def _move(self, old, new):
        for s in old:
            if self.canon(s):
                self.c[self.canon(s)] -= 1
        for s in new:
            if self.canon(s):
                self.c[self.canon(s)] += 1

    def ssa(self, p, r):
        self._move((p, r), (p & r, p | r))
        return p & r, p | r

    def dif(self, p, r):
        self._move((p, r), (p & ~r, r & ~p))
        return p & ~r, r & ~p

    def mmi(self, p, r, t):
        out = (p & r & ~t, p & t & ~r, r & t & ~p, p | r | t)
        self._move((p, r, t), out)
        return out

    def ends_with(self, target):
        """The sum over all moves is: start >= end. Catalysts may be negative on the way, not at the end."""
        want = Counter(self.canon(s) for s in target if self.canon(s))
        left = Counter({s: m for s, m in self.c.items() if m and s})
        return all(m > 0 for m in left.values()) and not (want - left)


def cell_set(cells, test):
    return sum(1 << i for i, w in enumerate(cells) if test(w))


def certificate(i, w, choice):
    """Moves for a cluster without parts of M_i; w = constant bit w_i. Written for i = 4 and turned. Clusters with parts of
    fewer surfaces are the case in which some sets are empty or full."""
    x = [(i + 1 + a) % 5 for a in range(4)]           # positions of x0, x1, x2, x3
    cells = list(range(16))                           # bit a of a cell = value of x_a
    X = [cell_set(cells, lambda c, a=a: c >> a & 1) for a in range(4)]
    full = (1 << 16) - 1
    f = fmap(choice)
    embed = lambda c: sum(1 << x[a] for a in range(4) if c >> a & 1) | (w << i)
    target = [cell_set(cells, lambda c, k=k: k in f[embed(c)]) for k in range(6)]
    L = Ledger(16, X)
    # choices of the two relevant valley cells in the frame i = 4
    b = lambda j: choice[(i + 1 + j) % 5]             # b(j) belongs to b_(i+1+j): in the frame i = 4 this is b_j
    if w == 0:
        u12 = X[1] | X[2]
        z, zz = u12 & X[0] & ~X[3], u12 & X[3] & ~X[0]
        if (b(1), b(2)) == (1, 0):                    # b_1 to Y_0, b_2 to Y_2
            L.ssa(X[1], X[2])
        elif (b(1), b(2)) == (0, 0):                  # Case I
            _, u = L.ssa(X[1], z)
            L.ssa(u, X[2])
        elif (b(1), b(2)) == (1, 1):                  # its mirror image
            _, u = L.ssa(X[2], zz)
            L.ssa(u, X[1])
        else:                                         # Case II
            _, u = L.ssa(X[1], z)
            _, t = L.ssa(X[2], zz)
            L.ssa(u, t)
        L.mmi(X[0], u12, X[3])
    else:
        if (b(0), b(3)) == (0, 0):                    # b_0 to Y_0, b_3 to Y_3
            _, v = L.dif(X[0], X[2])
            _, u = L.ssa(X[3], v)
            L.dif(X[1], u)
        elif (b(0), b(3)) == (1, 1):                  # its mirror image
            _, v = L.dif(X[3], X[1])
            _, u = L.ssa(X[0], v)
            L.dif(X[2], u)
        elif (b(0), b(3)) == (0, 1):                  # b_0 to Y_0, b_3 to Y_2
            p, q = L.dif(X[0], X[2])
            r, s = L.dif(X[1], X[3])
            L.dif(r, q)
        else:                                         # Case III: b_0 to Y_4, b_3 to Y_3
            v = X[2] & ~X[0]
            z = X[1] & ~(X[3] | v)
            _, u = L.ssa(X[0], z)
            L.ssa(u, full & ~X[2])
            _, t = L.ssa(X[3], v)
            L.dif(X[1], t)
    return L, target


count = 0
bad = 0
for i in range(5):
    for w in (0, 1):
        for c in CHOICES:
            L, target = certificate(i, w, c)
            count += 1
            bad += not L.ends_with(target)
report("clusters with at most four surfaces: every certificate ends with the smaller side", bad == 0,
       "%d cases (5 missing indices, 2 constants, 32 maps), all 16 cells" % count)

L, target = certificate(4, 0, (0,) * 5)
_, wrong = certificate(4, 0, (0, 1, 0, 0, 0))
report("control: the certificate of one choice is rejected for another choice", not L.ends_with(wrong))


# ---------------------------------------------------------------- three-set form of MMI
def coeff(plus, minus, ncells):
    full = (1 << ncells) - 1
    c = Counter()
    for s in plus:
        c[min(s, full ^ s)] += 1
    for s in minus:
        c[min(s, full ^ s)] -= 1
    return {s: m for s, m in c.items() if m and s}


def add(*cs):
    t = Counter()
    for c in cs:
        for s, m in c.items():
            t[s] += m
    return {s: m for s, m in t.items() if m}


P, R, T = (cell_set(range(8), lambda c, a=a: c >> a & 1) for a in range(3))
ssa = lambda p, r: coeff((p, r), (p & r, p | r), 8)
dif = lambda p, r: coeff((p, r), (p & ~r, r & ~p), 8)
mmi = lambda a, b, c: coeff((a | b, a | c, b | c), (a, b, c, a | b | c), 8)
a, c, x = P & T & ~R, R & T & ~P, P & R
rhs = add(mmi(a, c, x), ssa(P, a | c | x), ssa(R, P | c), dif(T, x), ssa(T & ~x, P | R))
lhs = coeff((P, R, T), (P & R & ~T, P & T & ~R, R & T & ~P, P | R | T), 8)
report("three-set form = MMI + 4 instances of SSA, as an identity", lhs == rhs)

# ---------------------------------------------------------------- the example with three half cubes
cell = lambda s: int(s[0]) | int(s[1]) << 1 | int(s[2]) << 2
P1 = sum(1 << cell(s) for s in ("100", "000", "010", "011"))
P2 = sum(1 << cell(s) for s in ("010", "110", "100", "101"))
g = [frozenset(k for k, s in enumerate((P1, P2)) if s >> w & 1) for w in range(8)]
report("half cubes: contraction map", is_contraction(g, 3))
half = {min(s, 255 ^ s) for s in (P, R, T)}


def S(s):
    n = bin(s).count("1")
    return 2 if min(s, 255 ^ s) in half else min(n, 8 - n)


sets = range(1, 255)
sa = all(S(p) + S(q) >= S(p | q) for p in sets for q in range(p + 1, 255) if not p & q)
slack = min(S(p | q) + S(p | r) + S(q | r) - S(p) - S(q) - S(r) - S(p | q | r)
            for p in sets for q in range(p + 1, 255) if not p & q
            for r in range(q + 1, 255) if not r & (p | q))
report("half cubes: the function S obeys SA and MMI", sa and slack == 0, "least slack of MMI %d" % slack)
report("half cubes: S violates the inequality", S(P) + S(R) + S(T) < S(P1) + S(P2),
       "%d < %d" % (S(P) + S(R) + S(T), S(P1) + S(P2)))

# ---------------------------------------------------------------- identities; parties 0..4 are bits, O is the purifier (bit 5)
s5 = lambda *p: sum(1 << q for q in p)
O = 5
X5 = [s5(j, (j + 1) % 5, (j + 2) % 5) for j in range(5)]
Y5 = [s5((k + 1) % 5, (k + 2) % 5) for k in range(5)] + [s5(0, 1, 2, 3, 4)]
Q = coeff(X5, Y5, 6)
cmi = lambda a, b, z=0: coeff((a | z, b | z), (z, a | b | z), 6)
neg = lambda c: {s: -m for s, m in c.items()}
report("first identity", Q == add(cmi(s5(0), s5(3), s5(1, 2)), cmi(s5(4), s5(0, 1), s5(2, 3)),
                                  cmi(s5(1), s5(3), s5(4, 0)), neg(cmi(s5(0, 1), s5(3, 4)))))
minus_i3 = add(cmi(s5(4), s5(O), s5(0)), neg(cmi(s5(4), s5(O))))
report("second identity", Q == add(minus_i3, cmi(s5(0), s5(3), s5(4, O)), cmi(s5(4), s5(1), s5(0, O)),
                                   neg(cmi(s5(0), s5(3), s5(4))), neg(cmi(s5(4), s5(1), s5(0)))))

# ---------------------------------------------------------------- the known violation, parties A..E = 0..4
A, B, C, D, E = range(5)
big = [s5(A, B, E), s5(A, C, E), s5(A, D, E), s5(B, D, E), s5(C, D, E)]
small = [s5(A, B, D, E), s5(A, C, D, E), s5(B, C, E), s5(A, E), s5(D, E)]
VALUES = (0, 1, 2, 3, 1, 3, 3, 11, 1, 5, 3, 7, 3, 7, 7, 15, 2, 3, 6, 7, 3, 7, 7, 15, 3, 7, 7, 15, 19, 23, 23, 31)
h = [frozenset(k for k in range(5) if v >> k & 1) for v in VALUES]
vec = [sum(1 << l for l in range(5) if big[l] >> p & 1) for p in range(6)]
val = [frozenset(k for k in range(5) if small[k] >> p & 1) for p in range(6)]
report("known violation: contraction map with the right values", is_contraction(h) and all(h[vec[p]] == val[p] for p in range(6)))
report("known violation: six different vectors", len(set(vec)) == 6)
cross = all(big[a] & big[b] and big[a] & ~big[b] and big[b] & ~big[a] and (big[a] | big[b]) != 63
            for a in range(5) for b in range(a))
report("known violation: the five regions cross pairwise", cross)

# ---------------------------------------------------------------- a contraction map with real values, and its splitting
# S(1) + S(2) + S(3) + S(123) >= S(12) + S(13), map of Table 1 in arXiv:2612.19239. A word has one digit for each term on the
# larger side, in this order. All values are doubled, so that they are integers: 1 stands for 1/2, 2 for 1.
WORDS = ["".join(t) for t in itertools.product("01", repeat=4)]
TABLE = {"0001": (1, 1), "0011": (0, 2), "0101": (2, 0), "1000": (0, 2), "1001": (2, 2), "1011": (0, 2), "1101": (2, 0)}
real = {w: TABLE.get(w, (0, 0)) for w in WORDS}
party = {"1001": (1, 1), "0101": (1, 0), "0011": (0, 1), "0000": (0, 0)}          # regions 1, 2, 3 and the purifier


def dist(a, b):
    return sum(abs(p - q) for p, q in zip(a, b))


def hamming(v, w):
    return sum(p != q for p, q in zip(v, w))


def contracts(m, weight):
    """Every term of m has the coefficient weight/2; the larger side has coefficients 1."""
    return all(weight * dist(m[v], m[w]) <= 2 * hamming(v, w) for v in WORDS for w in WORDS)


level = lambda i: {w: tuple(int(v >= i) for v in real[w]) for w in WORDS}         # 1 where the value is at least i/2
split = {w: level(1)[w] + level(2)[w] for w in WORDS}                             # each term as two halves
report("real contraction map: contraction with the right values", contracts(real, 1)
       and all(real[w] == tuple(2 * v for v in y) for w, y in party.items()))
report("its splitting at the levels 1/2 and 1: the same distances, values 0 and 1, right values",
       contracts(split, 1) and all(dist(split[v], split[w]) == dist(real[v], real[w]) for v in WORDS for w in WORDS)
       and all(split[w] == y + y for w, y in party.items()))
report("control: one level alone is not a contraction map", not contracts(level(1), 2) and not contracts(level(2), 2))
report("control: without the splitting no value 0 or 1 is possible at 0001", all(hamming("0001", w) == 1 for w in party)
       and all(max(dist(v, y) for y in party.values()) > 1 for v in itertools.product((0, 1), repeat=2)))

print("RESULT ALL CHECKS PASSED" if OK else "RESULT NOT ALL CHECKS PASSED")
sys.exit(0 if OK else 1)
