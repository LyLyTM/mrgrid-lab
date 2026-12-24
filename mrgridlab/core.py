"""Exact laboratory for maximally recoverable (MR) grid codes T_{m x n}(1,1,1).

Model defined explicitly by this lab (only the abstract of
arXiv:2612.39280 was read; the author's proofs are not reproduced):

* Symbols form an ``m x n`` array over a finite field ``F_q``.
* One local parity per row: every row sums to zero.
* One local parity per column: every column sums to zero.
* One global parity: ``sum_{i,j} g[i][j] * X[i][j] = 0`` for a chosen
  coefficient matrix ``g`` (the design variable).

An erasure pattern ``E`` is recoverable iff no non-zero codeword is
supported inside ``E``.  Row/column parities alone leave a kernel of
dimension equal to the cyclomatic number of the bipartite graph with
row/column vertices and edges ``E``; one global parity can kill at
most one further dimension.  Hence patterns with cyclomatic number
>= 2 are unrecoverable for *every* choice of ``g``, and a pattern
with cyclomatic number exactly 1 is recoverable iff the alternating
sum of ``g`` around its unique cycle is non-zero.  So ``g`` is
maximally recoverable (in this lab's sense) iff the alternating sum
of ``g`` around every simple cycle of ``K_{m,n}`` is non-zero.

A *rank-one* global parity has ``g[i][j] = x[i] * y[j]``.  Rectangle
cycles then force all ``x`` distinct and all ``y`` distinct, and
affine reparametrisations ``x -> a*x + b``, ``y -> c*y + d`` multiply
every cycle sum by ``a*c`` (the other terms cancel around a cycle),
so searches may fix ``x = (0, 1, ...)`` and ``y = (0, 1, ...)``.

Everything is exact: finite fields ``GF(p^s)`` are implemented from
scratch (irreducible polynomial found by search), searches are
exhaustive backtracking with the symmetries above, and erasure
recoverability is checked by exact Gaussian elimination as an
independent oracle.  Standard library only.
"""

import itertools
import random
from fractions import Fraction


# ----------------------------------------------------------------------
# Finite fields GF(p^s)
# ----------------------------------------------------------------------

def _is_prime(p):
    if p < 2:
        return False
    d = 2
    while d * d <= p:
        if p % d == 0:
            return False
        d += 1 if d == 2 else 2
    return True


def _poly_mod(a, mod, p):
    """Remainder of polynomial a modulo mod over F_p (coeff lists, low first)."""
    a = list(a)
    while len(a) >= len(mod) and any(a):
        deg = len(a) - 1
        while deg > 0 and a[deg] % p == 0:
            deg -= 1
        if deg < len(mod) - 1:
            break
        coef = a[deg] % p  # mod is monic
        shift = deg - (len(mod) - 1)
        for k, c in enumerate(mod):
            a[shift + k] = (a[shift + k] - coef * c) % p
    return [c % p for c in a[: len(mod) - 1]] + [0] * max(0, len(mod) - 1 - len(a))


def _find_irreducible(p, s):
    """First monic irreducible polynomial of degree s over F_p (coeff list)."""
    if s == 1:
        return [0, 1]
    for code in range(p ** s):
        coeffs, t = [], code
        for _ in range(s):
            coeffs.append(t % p)
            t //= p
        if coeffs[0] == 0:
            continue
        cand = coeffs + [1]
        # Irreducible iff no monic factor of degree 1..s//2.
        ok = True
        for d in range(1, s // 2 + 1):
            for fcode in range(p ** d):
                f, t = [], fcode
                for _ in range(d):
                    f.append(t % p)
                    t //= p
                f.append(1)
                if all(c == 0 for c in _poly_mod(cand, f, p)):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return cand
    raise ValueError(f"no irreducible polynomial for GF({p}^{s})")


class Field:
    """GF(p^s); elements are ints 0..p**s-1 read in base p."""

    def __init__(self, p, s=1):
        if not _is_prime(p) or s < 1:
            raise ValueError("need prime p and s >= 1")
        self.p, self.s, self.q = p, s, p ** s
        self.mod = _find_irreducible(p, s)
        self._add = [[self._add_raw(a, b) for b in range(self.q)]
                     for a in range(self.q)]
        self._mul = [[self._mul_raw(a, b) for b in range(self.q)]
                     for a in range(self.q)]
        self._inv = [None] + [next(b for b in range(1, self.q)
                                   if self._mul[a][b] == 1)
                              for a in range(1, self.q)]
        self._neg = [next(b for b in range(self.q) if self._add[a][b] == 0)
                     for a in range(self.q)]

    def _digits(self, a):
        out = []
        for _ in range(self.s):
            out.append(a % self.p)
            a //= self.p
        return out

    def _from_digits(self, ds):
        v = 0
        for c in reversed(ds):
            v = v * self.p + (c % self.p)
        return v

    def _add_raw(self, a, b):
        return self._from_digits([x + y for x, y in
                                  zip(self._digits(a), self._digits(b))])

    def _mul_raw(self, a, b):
        da, db = self._digits(a), self._digits(b)
        prod = [0] * (2 * self.s)
        for i, x in enumerate(da):
            for j, y in enumerate(db):
                prod[i + j] += x * y
        if self.s == 1:
            return prod[0] % self.p
        return self._from_digits(_poly_mod(prod, self.mod, self.p))

    def add(self, a, b):
        return self._add[a][b]

    def neg(self, a):
        return self._neg[a]

    def sub(self, a, b):
        return self._add[a][self._neg[b]]

    def mul(self, a, b):
        return self._mul[a][b]

    def inv(self, a):
        if a == 0:
            raise ZeroDivisionError("0 has no inverse")
        return self._inv[a]

    def div(self, a, b):
        return self._mul[a][self.inv(b)]

    def __repr__(self):
        return f"GF({self.p})" if self.s == 1 else f"GF({self.p}^{self.s})"


_FIELD_CACHE = {}


def field_of_q(q):
    """Field with q elements for prime-power q (cached)."""
    if q not in _FIELD_CACHE:
        for p in range(2, q + 1):
            if _is_prime(p):
                s, t = 0, 1
                while t < q:
                    t *= p
                    s += 1
                if t == q:
                    _FIELD_CACHE[q] = Field(p, s)
                    break
        else:
            raise ValueError(f"{q} is not a prime power")
    return _FIELD_CACHE[q]


# ----------------------------------------------------------------------
# Cycles of K_{m,n} and the MR condition
# ----------------------------------------------------------------------

_CYCLE_CACHE = {}


def cycles(m, n):
    """All simple cycles of K_{m,n} as tuples of signed edges (i, j, sign).

    A cycle through rows i_1..i_k and columns j_1..j_k has edges
    (i_t, j_t) with sign +1 and (i_{t+1}, j_t) with sign -1 (indices
    cyclic); the sign pattern is defined up to global flip and each
    undirected cycle is returned once.
    """
    if (m, n) not in _CYCLE_CACHE:
        out = set()
        for k in range(2, min(m, n) + 1):
            for rows in itertools.permutations(range(m), k):
                if rows[0] != min(rows):
                    continue
                for cols in itertools.permutations(range(n), k):
                    edges = []
                    for t in range(k):
                        edges.append((rows[t], cols[t], 1))
                        edges.append((rows[(t + 1) % k], cols[t], -1))
                    key = frozenset(edges)
                    flipped = frozenset((i, j, -s) for i, j, s in edges)
                    out.add(min(key, flipped, key=lambda e: sorted(e)))
        _CYCLE_CACHE[(m, n)] = [tuple(sorted(c)) for c in out]
    return _CYCLE_CACHE[(m, n)]


def cycle_count_formula(m, n):
    """sum_k C(m,k) C(n,k) k! (k-1)! / 2 over k = 2..min(m,n)."""
    from math import comb, factorial
    return sum(comb(m, k) * comb(n, k) * factorial(k) * factorial(k - 1) // 2
               for k in range(2, min(m, n) + 1))


def cycle_sum(g, cyc, F):
    total = 0
    for i, j, s in cyc:
        total = F.add(total, g[i][j] if s > 0 else F.neg(g[i][j]))
    return total


def failing_cycles(g, F):
    """Cycles whose alternating sum is zero, grouped by half-length k."""
    m, n = len(g), len(g[0])
    bad = {}
    for cyc in cycles(m, n):
        if cycle_sum(g, cyc, F) == 0:
            bad.setdefault(len(cyc) // 2, []).append(cyc)
    return bad


def is_mr(g, F):
    m, n = len(g), len(g[0])
    return all(cycle_sum(g, cyc, F) != 0 for cyc in cycles(m, n))


def rank_one_g(x, y, F):
    return [[F.mul(xi, yj) for yj in y] for xi in x]


def additive_g(x, y, F):
    return [[F.add(xi, yj) for yj in y] for xi in x]


# ----------------------------------------------------------------------
# Erasure oracle: exact linear algebra
# ----------------------------------------------------------------------

def cyclomatic(m, n, erasures):
    """|E| - |V(E)| + components(E) for the row/column bipartite graph."""
    parent = {}

    def find(v):
        parent.setdefault(v, v)
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    verts = set()
    for i, j in erasures:
        verts.add(("r", i))
        verts.add(("c", j))
        ri, cj = find(("r", i)), find(("c", j))
        if ri != cj:
            parent[ri] = cj
    comps = len({find(v) for v in verts})
    return len(erasures) - len(verts) + comps


def _rank(rows, F):
    rows = [list(r) for r in rows]
    rank = 0
    ncols = len(rows[0]) if rows else 0
    for col in range(ncols):
        piv = next((r for r in range(rank, len(rows)) if rows[r][col] != 0),
                   None)
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = F.inv(rows[rank][col])
        rows[rank] = [F.mul(v, inv) for v in rows[rank]]
        for r in range(len(rows)):
            if r != rank and rows[r][col] != 0:
                factor = rows[r][col]
                rows[r] = [F.sub(a, F.mul(factor, b))
                           for a, b in zip(rows[r], rows[rank])]
        rank += 1
    return rank


def erasure_recoverable(m, n, erasures, globals_list, F):
    """True iff row/col parities plus the given global parities recover E.

    ``globals_list`` is a list of coefficient matrices (possibly empty).
    Independent oracle: rank of the restricted parity-check matrix.
    """
    erasures = list(erasures)
    if not erasures:
        return True
    rows = []
    for i in range(m):
        rows.append([1 if ei == i else 0 for ei, _ in erasures])
    for j in range(n):
        rows.append([1 if ej == j else 0 for _, ej in erasures])
    for g in globals_list:
        rows.append([g[i][j] for i, j in erasures])
    return _rank(rows, F) == len(erasures)


# ----------------------------------------------------------------------
# Rank-one search (exhaustive, with affine + permutation symmetry)
# ----------------------------------------------------------------------

def _rank_one_y_search(x, n, F):
    """Find y = (0, 1, ...) of length n, distinct, making rank-one MR.

    ``x`` is fixed with x[0]=0, x[1]=1.  Remaining y values are chosen
    as an increasing subset (column permutation symmetry); cycles are
    checked as soon as their largest column index is assigned.
    Returns the y tuple or None (exhaustive).
    """
    m = len(x)
    by_col = [[] for _ in range(n)]
    for cyc in cycles(m, n):
        by_col[max(j for _, j, _ in cyc)].append(cyc)
    rest = list(range(2, F.q))
    y = [0, 1]

    def rec(start):
        if len(y) == n:
            return tuple(y)
        for idx in range(start, len(rest)):
            if len(y) + (len(rest) - idx) < n:
                break
            y.append(rest[idx])
            ok = True
            for cyc in by_col[len(y) - 1]:
                total = 0
                for i, j, s in cyc:
                    term = F.mul(x[i], y[j])
                    total = F.add(total, term if s > 0 else F.neg(term))
                if total == 0:
                    ok = False
                    break
            if ok:
                found = rec(idx + 1)
                if found is not None:
                    return found
            y.pop()
        return None

    return rec(0)


def search_rank_one(m, n, F):
    """Exhaustive rank-one MR search; returns (x, y) or None.

    Affine symmetry fixes x[0]=y[0]=0, x[1]=y[1]=1; row/column
    permutation symmetry makes the remaining x and y values increasing
    subsets.  Requires m, n >= 2 and F.q >= max(m, n) for any hope.
    """
    if m < 2 or n < 2:
        raise ValueError("need m, n >= 2")
    if F.q < max(m, n):
        return None
    rest = list(range(2, F.q))
    for x_rest in itertools.combinations(rest, m - 2):
        x = (0, 1) + x_rest
        y = _rank_one_y_search(x, n, F)
        if y is not None:
            return x, y
    return None


def max_rank_one_n(m, F, x_fixed=None):
    """Largest n for which a rank-one MR code exists over F (exhaustive).

    Existence is monotone in n (drop a column), so this increases n
    from 2 with the exhaustive search until the first impossibility,
    which certifies maximality.  With ``x_fixed`` the x set is held
    fixed and only y varies.  Returns (n_max, x, y).
    """
    best = (0, None, None)
    n = 2
    while n <= F.q:
        if x_fixed is not None:
            y = _rank_one_y_search(tuple(x_fixed), n, F)
            sol = (tuple(x_fixed), y) if y is not None else None
        else:
            sol = search_rank_one(m, n, F)
        if sol is None:
            break
        best = (n, sol[0], sol[1])
        n += 1
    return best


def greedy_rank_one_y(x, F, order=None):
    """Greedy column set: scan values in ``order``, keep if still valid."""
    m = len(x)
    y = [0, 1]
    for v in (order if order is not None else range(2, F.q)):
        if v in y:
            continue
        trial = y + [v]
        g = rank_one_g(x, trial, F)
        if is_mr(g, F):
            y = trial
    return tuple(y)


# ----------------------------------------------------------------------
# General g search (exhaustive backtracking with symmetry breaking)
# ----------------------------------------------------------------------

def search_general(m, n, F, node_limit=None):
    """Exhaustive search for any MR coefficient matrix g over F.

    Symmetries used: adding row/column constants to g does not change
    cycle sums, so the first row and column are normalised to zero;
    scaling g fixes g[1][1] = 1; permuting rows 2.. and columns 2..
    makes the first column / row increasing there.  Variables are the
    remaining entries (all non-zero by the rectangle with (0,0));
    MRV ordering with forward checking on cycles that have exactly
    one unassigned entry.  Returns g, or None if exhaustive search
    proves none exists, or raises TimeoutError past ``node_limit``.
    """
    if F.q < max(m, n):
        return None
    variables = [(i, j) for i in range(1, m) for j in range(1, n)]
    vidx = {v: k for k, v in enumerate(variables)}
    cons = {}
    for cyc in cycles(m, n):
        terms = tuple(sorted((vidx[(i, j)], s) for i, j, s in cyc
                             if i > 0 and j > 0))
        flipped = tuple(sorted((v, -s) for v, s in terms))
        cons[min(terms, flipped)] = terms
    cons = list(cons.values())
    var_cons = [[] for _ in variables]
    for ci, terms in enumerate(cons):
        for v, _ in terms:
            var_cons[v].append(ci)
    assign = [None] * len(variables)
    assign[vidx[(1, 1)]] = 1
    nodes = [0]

    def domain(v):
        i, j = variables[v]
        forbidden = set()
        for ci in var_cons[v]:
            terms = cons[ci]
            unassigned = [(vv, s) for vv, s in terms if assign[vv] is None]
            if len(unassigned) == 1:
                total = 0
                for vv, s in terms:
                    if assign[vv] is not None:
                        total = F.add(total, assign[vv] if s > 0
                                      else F.neg(assign[vv]))
                # need s * value + total != 0
                bad = F.neg(total) if unassigned[0][1] > 0 else total
                forbidden.add(bad)
        vals = []
        for a in range(1, F.q):
            if a in forbidden:
                continue
            if j == 1 and i > 2 and assign[vidx[(i - 1, 1)]] is not None \
                    and a <= assign[vidx[(i - 1, 1)]]:
                continue
            if i == 1 and j > 2 and assign[vidx[(1, j - 1)]] is not None \
                    and a <= assign[vidx[(1, j - 1)]]:
                continue
            vals.append(a)
        return vals

    def rec(done):
        nodes[0] += 1
        if node_limit is not None and nodes[0] > node_limit:
            raise TimeoutError(f"node limit {node_limit} exceeded")
        if done == len(variables):
            return True
        best, best_vals = None, None
        for v in range(len(variables)):
            if assign[v] is not None:
                continue
            vals = domain(v)
            if best_vals is None or len(vals) < len(best_vals):
                best, best_vals = v, vals
                if len(vals) <= 1:
                    break
        if not best_vals:
            return False
        for a in best_vals:
            assign[best] = a
            if rec(done + 1):
                return True
            assign[best] = None
        return False

    if not rec(1):
        return None
    g = [[0] * n for _ in range(m)]
    for (i, j), v in zip(variables, assign):
        g[i][j] = v
    return g


def search_general_m3(n, F):
    """Exhaustive general-g search specialised to m = 3 (point oracle).

    After row/column shifts g has rows (0,...,0), (0,a_1,...),
    (0,b_1,...); columns are points (a_j, b_j) plus the origin.
    Rectangles force a_j, b_j and a_j-b_j each distinct across all
    columns; 6-cycles force, for distinct columns p, q, r,
    ``(a_q-b_q) != a_p - b_r`` and ``(a_q-b_q) != a_r - b_p``.
    Points are chosen with increasing a (column permutation symmetry).
    Returns g or None; independent of :func:`search_general`.
    """
    points = [(0, 0)]

    def ok_with(pt):
        pts = points + [pt]
        a, b = pt
        if a == 0 or b == 0 or a == b:
            return False
        for (x, y) in points:
            if x == a or y == b or F.sub(x, y) == F.sub(a, b):
                return False
        for p in pts:
            for q_ in pts:
                for r in pts:
                    if len({p, q_, r}) < 3:
                        continue
                    w = F.sub(q_[0], q_[1])
                    if w == F.sub(p[0], r[1]) or w == F.sub(r[0], p[1]):
                        return False
        return True

    def rec(start_a):
        if len(points) == n:
            return list(points)
        for a in range(start_a, F.q):
            if len(points) + (F.q - a) < n:
                break
            for b in range(1, F.q):
                if ok_with((a, b)):
                    points.append((a, b))
                    found = rec(a + 1)
                    if found is not None:
                        return found
                    points.pop()
        return None

    found = rec(1)
    if found is None:
        return None
    return [[0] * n,
            [a for a, _ in found],
            [b for _, b in found]]


# ----------------------------------------------------------------------
# Random experiments (seeded) and small helpers
# ----------------------------------------------------------------------

def random_general_success(m, n, F, trials, seed):
    rng = random.Random(seed)
    hits = 0
    for _ in range(trials):
        g = [[rng.randrange(F.q) for _ in range(n)] for _ in range(m)]
        if is_mr(g, F):
            hits += 1
    return hits


def random_rank_one_success(m, n, F, trials, seed):
    rng = random.Random(seed)
    hits = 0
    for _ in range(trials):
        x = rng.sample(range(F.q), m)
        y = rng.sample(range(F.q), n)
        if is_mr(rank_one_g(x, y, F), F):
            hits += 1
    return hits


def ap_free_max(p):
    """Largest cap/AP-free subset of F_p containing 0 and 1 (exact).

    For m = 3 with x = (0, 1, 2) the rank-one cycle condition on y is
    exactly that y has no 3-term arithmetic progression.
    """
    F = field_of_q(p)
    return max_rank_one_n(3, F, x_fixed=(0, 1, 2))


def expected_random_general(m, n, q):
    """Union-bound style heuristic exp(-#cycles / q) as a Fraction-free float."""
    import math
    return math.exp(-cycle_count_formula(m, n) / q)


def dimension(m, n):
    """Code dimension mn - m - n (row+col rank m+n-1, plus one global)."""
    return m * n - m - n


def min_prime_rank_one(m, n, primes):
    """First prime in ``primes`` admitting rank-one MR, with witness."""
    for q in primes:
        F = field_of_q(q)
        sol = search_rank_one(m, n, F)
        if sol is not None:
            return q, sol
    return None, None
