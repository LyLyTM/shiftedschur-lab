"""Exact census tools for shifted Schur equations x + y + c = z.

Lab model (defined here explicitly; only the abstract of
arXiv:2612.38934 was read, so no proof of the authors is reproduced):

* Domain is [1..N].  A coloring assigns each value a color in
  range(r).  Variables x, y, z need not be distinct unless a variant
  says so.
* Off-diagonal model: color i owns shift c_i; a forbidden pattern is
  x, y, z all of color i with x + y + c_i = z.  Equal shifts give the
  ordinary r-color Rado number of x + y + c = z.
* Two-equation systems (2 colors, all variables monochromatic):
    - "sharez": x + y + c = z and a + b + k = z  (shared sum z)
    - "sharex": x + y + c = z and x + a + k = b  (shared variable x)
    - "sum":    x + y + c = z1 and x + y + k = z2 (shared pair x, y)
  The abstract does not print the systems; sharez/sharex are the lab's
  explicit definitions and they reproduce the abstract's numbers
  (4k + 5 for equal parity, infinite otherwise), while "sum" does not,
  which is reported as a definition-sensitivity check.

All counts are exact integers, ratios are Fraction, standard library
only.
"""

from fractions import Fraction
from itertools import product


# ---------------------------------------------------------------- solutions

def solutions(N, c, mode="plain"):
    """All (x, y, z) with x <= y, x + y + c = z in [1..N].

    mode: "plain" (x, y arbitrary), "weak" (x < y),
    "distinct" (x, y, z pairwise distinct).
    """
    out = []
    for x in range(1, N + 1):
        for y in range(x, N + 1):
            if mode == "weak" and x == y:
                continue
            z = x + y + c
            if not 1 <= z <= N:
                continue
            if mode == "distinct" and len({x, y, z}) < 3:
                continue
            out.append((x, y, z))
    return out


def offdiag_constraints(N, shifts, mode="plain"):
    """Forbidden (frozenset of values, color) pairs for the off-diagonal
    model.  Repeated values collapse: a triple (3, 3, 6) forbids the set
    {3, 6} being monochromatic in that color."""
    cons = []
    for i, c in enumerate(shifts):
        for x, y, z in solutions(N, c, mode):
            cons.append((frozenset((x, y, z)), i))
    return list(dict.fromkeys(cons))


def system_constraints(N, c, k, kind):
    """Forbidden (frozenset of values, color) pairs, 2 colors."""
    cons = []
    if kind == "sharez":
        for z in range(1, N + 1):
            first = [(x, z - c - x) for x in range(1, N + 1)
                     if 1 <= z - c - x <= N]
            second = [(a, z - k - a) for a in range(1, N + 1)
                      if 1 <= z - k - a <= N]
            for x, y in first:
                for a, b in second:
                    for i in range(2):
                        cons.append((frozenset((x, y, a, b, z)), i))
    elif kind == "sharex":
        for x in range(1, N + 1):
            first = [(y, x + y + c) for y in range(1, N + 1)
                     if 1 <= x + y + c <= N]
            second = [(a, x + a + k) for a in range(1, N + 1)
                      if 1 <= x + a + k <= N]
            for y, z in first:
                for a, b in second:
                    for i in range(2):
                        cons.append((frozenset((x, y, z, a, b)), i))
    elif kind == "sum":
        for x in range(1, N + 1):
            for y in range(1, N + 1):
                z1, z2 = x + y + c, x + y + k
                if 1 <= z1 <= N and 1 <= z2 <= N:
                    for i in range(2):
                        cons.append((frozenset((x, y, z1, z2)), i))
    else:
        raise ValueError(kind)
    return list(dict.fromkeys(cons))


# ------------------------------------------------------------------- search

def _adjacency(N, cons):
    adj = {v: [] for v in range(1, N + 1)}
    for vs, i in cons:
        for v in vs:
            adj[v].append((vs - {v}, i))
    return adj


def find_avoid(N, r, cons):
    """One coloring of [1..N] with r colors avoiding all constraints,
    or None.  Backtracking with MRV (fewest options first)."""
    adj = _adjacency(N, cons)
    color = [-1] * (N + 1)

    def forbidden(v):
        return {i for others, i in adj[v]
                if all(color[u] == i for u in others)}

    def bt(assigned):
        if assigned == N:
            return True
        best, best_opts = None, None
        for v in range(1, N + 1):
            if color[v] < 0:
                opts = [i for i in range(r) if i not in forbidden(v)]
                if not opts:
                    return False
                if best_opts is None or len(opts) < len(best_opts):
                    best, best_opts = v, opts
                    if len(opts) == 1:
                        break
        for i in best_opts:
            color[best] = i
            if bt(assigned + 1):
                return True
            color[best] = -1
        return False

    return color[1:] if bt(0) else None


def count_avoid(N, r, cons):
    """Exact number of avoiding colorings (fixed variable order)."""
    adj = _adjacency(N, cons)
    color = [-1] * (N + 1)
    total = 0

    def bt(v):
        nonlocal total
        if v > N:
            total += 1
            return
        fb = {i for others, i in adj[v]
              if all(color[u] == i for u in others)}
        for i in range(r):
            if i not in fb:
                color[v] = i
                bt(v + 1)
                color[v] = -1

    bt(1)
    return total


def rado_number(shifts, cap=80, mode="plain"):
    """Smallest N forcing a forbidden pattern, searching N = 1, 2, ...

    Returns (N, coloring of [1..N-1]) or (None, coloring of [1..cap])
    if no threshold is found up to cap."""
    last = None
    for N in range(1, cap + 1):
        col = find_avoid(N, len(shifts),
                         offdiag_constraints(N, shifts, mode))
        if col is None:
            return N, last
        last = col
    return None, last


def system_rado(c, k, kind, cap=40):
    """Smallest N forcing a monochromatic system solution (2 colors)."""
    last = None
    for N in range(1, cap + 1):
        col = find_avoid(N, 2, system_constraints(N, c, k, kind))
        if col is None:
            return N, last
        last = col
    return None, last


def verify_offdiag(N, shifts, coloring):
    """True iff coloring (list, index 0 = value 1) has no forbidden
    monochromatic triple."""
    for i, c in enumerate(shifts):
        for x, y, z in solutions(N, c):
            if coloring[x - 1] == coloring[y - 1] == coloring[z - 1] == i:
                return False
    return True


def verify_system(N, c, k, kind, coloring):
    """Direct check (no constraint enumeration, so large N is cheap)."""
    classes = [[v for v in range(1, N + 1) if coloring[v - 1] == i]
               for i in range(2)]
    if kind == "sharez":
        for members in classes:
            sums = {x + y for x in members for y in members}
            for z in members:
                if z - c in sums and z - k in sums:
                    return False
        return True
    if kind == "sharex":
        for members in classes:
            member_set = set(members)
            for x in members:
                first = any(x + y + c in member_set for y in members)
                second = any(x + a + k in member_set for a in members)
                if first and second:
                    return False
        return True
    if kind == "sum":
        for members in classes:
            member_set = set(members)
            for x in members:
                for y in members:
                    if x + y + c in member_set and x + y + k in member_set:
                        return False
        return True
    raise ValueError(kind)


# ------------------------------------------------------- modular construction

def modular_assignments(shifts, m):
    """Assignments of residues mod m to colors such that the periodic
    coloring avoids every equation: for each color i, no residues
    a, b, d assigned to i may satisfy a + b + c_i = d (mod m).  Note a
    color class is a union of residue classes, so the diagonal
    condition a + c_i != 0 alone is NOT sufficient."""
    r = len(shifts)
    assign = [-1] * m
    classes = [set() for _ in range(r)]
    out = []

    def ok(i, a):
        s = classes[i] | {a}
        return all((u + v + shifts[i]) % m not in s
                   for u in s for v in s)

    def bt(a):
        if a == m:
            out.append(tuple(assign))
            return
        for i in range(r):
            if ok(i, a):
                assign[a] = i
                classes[i].add(a)
                bt(a + 1)
                classes[i].discard(a)
                assign[a] = -1

    bt(0)
    return out


def minimal_modulus(shifts, cap=10):
    """Smallest m >= 2 with a modular assignment, or None up to cap."""
    for m in range(2, cap + 1):
        found = modular_assignments(shifts, m)
        if found:
            return m, found
    return None, []


def modular_coloring(N, shifts):
    """Avoiding coloring of [1..N] from the minimal modular assignment,
    or None if the shifts are all equal (no assignment exists: the
    residue a = -c mod m is forbidden for every color)."""
    m, found = minimal_modulus(shifts)
    if m is None:
        return None
    assign = found[0]
    return [assign[v % m] for v in range(1, N + 1)]


def parity_coloring(N):
    """Color by parity: odd -> 0, even -> 1.  A monochromatic solution
    of x + y + c = z in parity class p forces c = p (mod 2), so a
    system whose shifts have opposite parity has no monochromatic
    solution under this coloring, for every N."""
    return [(v + 1) % 2 for v in range(1, N + 1)]


# ------------------------------------------------------------------ census

def avoid_counts(shifts, n_max, mode="plain"):
    return [count_avoid(N, len(shifts),
                        offdiag_constraints(N, shifts, mode))
            for N in range(1, n_max + 1)]


def greedy_reach(r, c, cap=200):
    """Color 1, 2, 3, ... in order, always taking the smallest color
    that creates no monochromatic solution among colored values.
    Returns (largest N reached, coloring)."""
    color = {}
    for v in range(1, cap + 1):
        placed = False
        for i in range(r):
            color[v] = i
            bad = any(color.get(x) == color.get(y) == color.get(z) == i
                      for x, y, z in solutions(v, c)
                      if v in (x, y, z))
            if not bad:
                placed = True
                break
            del color[v]
        if not placed:
            return v - 1, [color[u] for u in range(1, v)]
    return cap, [color[u] for u in range(1, cap + 1)]


def solution_count_distribution(N, r, c):
    """Census over all r^N colorings: distribution of the number of
    monochromatic solutions (x <= y triples), plus exact mean."""
    triples = solutions(N, c)
    dist = {}
    for col in product(range(r), repeat=N):
        s = sum(1 for x, y, z in triples
                if col[x - 1] == col[y - 1] == col[z - 1])
        dist[s] = dist.get(s, 0) + 1
    mean = Fraction(sum(s * n for s, n in dist.items()), r ** N)
    return dist, mean, len(triples)
