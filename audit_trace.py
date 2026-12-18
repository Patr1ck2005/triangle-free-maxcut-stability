"""Independent replay of the finite trace inequality used in the paper.

Python 3.10+ with the standard library. Supply a folder containing the two
integer tables from Cai, Chen and Zhang, or request their download explicitly.
No external program, precomputed graph catalogs, or pickle files are used.
See CHECKS.md for the identity and the normalization.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
from math import factorial, lcm
from pathlib import Path
from urllib.request import urlopen

REVISION = "a686eab8f50ace7149192f0e349a20d4af6287d3"
BASE = ("https://raw.githubusercontent.com/Diudiutse/"
        f"triangle-free-signless-laplacian/{REVISION}/programs/")
DIGESTS = {
    "spectral_data.py": "ac2842bca683130def754db8a978889ccad0d70e3a4a9964aa41113eed24c16a",
    "sigma_data.py": "f30fefe3da4bbeefb9c02a8a7af107a1280caf113693e63443404717ef61dfb1",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def literal(node):
    """Decode the inert data syntax of the pinned files, never run them."""
    if isinstance(node, ast.Constant) and type(node.value) in (int, str):
        return node.value
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -literal(node.operand)
    if isinstance(node, (ast.List, ast.Tuple)):
        return tuple(map(literal, node.elts))
    if isinstance(node, ast.Dict):
        result = {literal(k): literal(v) for k, v in zip(node.keys, node.values)}
        require(len(result) == len(node.keys), "duplicate key")
        return result
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and not node.keywords:
        if node.func.id == "int" and len(node.args) == 1:
            return int(literal(node.args[0]))
        if node.func.id == "symmetric_integer_matrix" and len(node.args) == 2:
            n, entries = map(literal, node.args)
            matrix = [[0] * n for _ in range(n)]
            for i, j, x in entries:
                require(0 <= i <= j < n and matrix[i][j] == 0, "invalid triangle")
                matrix[i][j] = matrix[j][i] = x
            return matrix
    raise ValueError("unexpected syntax in integer tables")


def read_tables(directory):
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(20000)
    data = {}
    for filename, digest in DIGESTS.items():
        if directory is None:
            with urlopen(BASE + filename, timeout=90) as f:
                raw = f.read(8_000_000)
        else:
            raw = (directory / filename).read_bytes()
        raw = raw.replace(b"\r\n", b"\n")
        require(hashlib.sha256(raw).hexdigest() == digest, f"hash mismatch in {filename}")
        for statement in ast.parse(raw).body:
            if isinstance(statement, ast.Assign):
                target, = statement.targets
                require(isinstance(target, ast.Name), "expected a name")
                data[target.id] = literal(statement.value)
    return data["L"], data["q"], data["X_star"], data["sigma_data"]


def gram(v, q, x):
    """Return V(q I + X)V^T, checking the positive definiteness of q I + X."""
    n = len(x)
    require(n and all(len(row) == n for row in v), "bad Gram dimensions")
    for i, row in enumerate(x):
        require(q + row[i] > sum(abs(z) for j, z in enumerate(row) if j != i),
                "failed diagonal dominance")
    nonzero = [(i, j, z) for i, row in enumerate(x) for j, z in enumerate(row) if z]
    result = [[0] * len(v) for _ in v]
    for i, a in enumerate(v):
        active = [(k, z * a[j]) for j, k, z in nonzero if a[j]]
        for j, b in enumerate(v[:i + 1]):
            value = q * sum(s * t for s, t in zip(a, b))
            value += sum(z * b[k] for k, z in active if b[k])
            result[i][j] = result[j][i] = value
    return result


# Graphs are tuples of adjacency bit masks. Every canonical form returned
# below is an actual relabeling. Distinct isomorphism classes cannot merge.
def extension(a, mask):
    n = len(a)
    return tuple(row | (((mask >> i) & 1) << n) for i, row in enumerate(a)) + (mask,)


def children(a):
    for mask in range(1 << len(a)):
        if all(not (mask >> i & 1 and row & mask) for i, row in enumerate(a)):
            yield extension(a, mask)


def relabel(a, order):
    return tuple(sum(((a[i] >> j) & 1) << k for k, j in enumerate(order)) for i in order)


def canonical(a):
    def refine(cells):
        while True:
            masks = [sum(1 << v for v in c) for c in cells]
            smaller = []
            for cell in cells:
                buckets = defaultdict(list)
                for v in cell:
                    buckets[tuple((a[v] & m).bit_count() for m in masks)].append(v)
                smaller.extend(buckets[s] for s in sorted(buckets))
            if len(smaller) == len(cells):
                break
            cells = smaller
        for i, cell in enumerate(cells):
            if len(cell) > 1:
                # Identical rows are freely interchangeable.
                choices = {a[v]: v for v in cell}.values()
                return min(refine(cells[:i] + [[v], [u for u in cell if u != v]]
                                  + cells[i + 1:]) for v in choices)
        return relabel(a, [c[0] for c in cells])
    return refine([list(range(len(a)))]) if a else ()


def catalog():
    current = {()}
    for n, size in enumerate((1, 2, 3, 7, 14, 38, 107, 410), start=1):
        current = {canonical(b) for a in current for b in children(a)}
        require(len(current) == size, f"catalog of order {n}")
    return sorted(current)


# A monomial is an edge set on the eight formal positions. Repeated
# adjacency factors coincide, since the target is a simple graph.
def edge(i, j):
    require(i != j, "loop in a test polynomial")
    return [(1, frozenset({tuple(sorted((i, j)))}))]


def times(c, poly):
    return [(c * x, edges) for x, edges in poly]


def product(first, second):
    return [(x * y, a | b) for x, a in first for y, b in second]


def columns(z, s, t):
    # Roots 0 and 1. Positions s,t are private to this copy of a column.
    def diff(a):
        return edge(a, 0) + times(-1, edge(a, 1))

    ell = diff(z)
    paths = product(edge(z, s), diff(s))
    paths3 = product(product(edge(z, s), edge(s, t)), diff(t))
    degdiff = edge(z, s) + times(Q(-1, 2), edge(0, s) + edge(1, s))
    b0 = paths + times(Q(-1, 50), ell)
    b1 = product(diff(s), edge(z, 0) + edge(z, 1))
    b2 = product(degdiff, ell)
    b3 = paths3 + times(Q(3, 50), paths) + times(Q(-1, 625), ell)
    b4 = product(degdiff, product(edge(z, t), diff(t)) + times(Q(-1, 50), ell))
    b4 += times(Q(1, 4), product(product(diff(s), diff(t)), ell))
    return b0, b1, b2, b3, b4


@cache
def pattern(edges):
    active = sorted({v for pair in edges for v in pair})
    adj = [0] * len(active)
    for u, v in edges:
        i, j = active.index(u), active.index(v)
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    if any(adj[i] & adj[j] for i, row in enumerate(adj)
           for j in range(i) if row >> j & 1):
        return None
    return canonical(tuple(adj))


def expand():
    # K_ij = E A01 b_i(2) [A23(b_j(2)+b_j(3)) - (7/50)b_j(2)].
    # Keep each entry separate until denominators have been cleared.
    polys = {}
    left, right, shifted = columns(2, 4, 5), columns(2, 6, 7), columns(3, 6, 7)
    for i in range(5):
        for j in range(5):
            term = product(edge(2, 3), right[j] + shifted[j])
            term += times(Q(-7, 50), right[j])
            poly = Counter()
            for coefficient, edges in product(product(edge(0, 1), left[i]), term):
                key = pattern(edges)
                if key is not None:
                    poly[key] += coefficient
            polys[i, j] = {key: value for key, value in poly.items() if value}
    for i, j in polys:
        require(polys[i, j] == polys[j, i], "test matrix is not symmetric")
    return polys


def spectral_terms(r):
    polys = expand()
    scale = lcm(*(c.denominator for p in polys.values() for c in p.values()))
    weights = Counter()
    for (i, j), poly in polys.items():
        for a, c in poly.items():
            # Every injection has (8-|a|)! completions to an ordering.
            weights[a] += r[i][j] * int(scale * c) * factorial(8 - len(a))
    return scale, {a: w for a, w in weights.items() if w}


@cache
def constraints(a):
    # Order the pattern vertices greedily for early rejection of nonedges.
    seq, prior = [], []
    while len(seq) < len(a):
        v = max((u for u in range(len(a)) if u not in seq),
                key=lambda u: (sum(a[u] >> s & 1 for s in seq), a[u].bit_count()))
        prior.append(tuple(i for i, s in enumerate(seq) if a[v] >> s & 1))
        seq.append(v)
    return prior


def injections(a, target):
    prior = constraints(a)
    images = [0] * len(a)

    def visit(depth, unused):
        possible = unused
        for i in prior[depth]:
            possible &= target[images[i]]
        if depth == len(a) - 1:
            return possible.bit_count()
        count = 0
        while possible:
            bit = possible & -possible
            images[depth] = bit.bit_length() - 1
            count += visit(depth + 1, unused ^ bit)
            possible ^= bit
        return count
    return visit(0, 255)


# For a graph in a specified order, append its lower triangle one row at
# a time. The bit offset for a new row is choose(current_size, 2).
def append(prefix, order, row):
    k = len(order)
    return prefix | (sum(((row >> v) & 1) << i for i, v in enumerate(order)) << (k*(k-1)//2))


def code(a, order):
    value = 0
    for k, v in enumerate(order):
        value = append(value, order[:k], a[v])
    return value


def flags(roots):
    """Match the row convention of the authors' integer table.

    Extend in increasing bit-mask order, retaining first occurrences
    up to permutations of the unlabelled suffix. Build a lookup table
    for *all* orders of that suffix.
    """
    k = len(roots)
    reps = [roots]
    for n in range(k + 1, (8 + k) // 2 + 1):
        index = {}
        new = []
        for a in reps:
            for b in children(a):
                if code(b, tuple(range(n))) in index:
                    continue
                for free in permutations(range(k, n)):
                    key = code(b, tuple(range(k)) + free)
                    index[key] = len(new)
                new.append(b)
        reps = new
    return len(reps), index


def make_blocks(table, q):
    den = lcm(*(d["a_sigma"] ** 2 for d in table.values()))
    blocks, rows = {}, 0
    for (labels, edges), data in table.items():
        k = len(labels)
        require(tuple(range(1, k + 1)) == labels and 0 <= k <= 6, "type labels")
        roots = [0] * k
        for i, j in edges:
            roots[i - 1] |= 1 << (j - 1)
            roots[j - 1] |= 1 << (i - 1)
        require(all(not (roots[i] & roots[j]) for i in range(k)
                    for j in range(i) if roots[i] >> j & 1), "triangle in a type")
        key = k, code(roots, tuple(range(k)))
        require(key not in blocks, "duplicate type")
        size, index = flags(tuple(roots))
        v, x, a = data["V_sigma"], data["X_sigma"], data["a_sigma"]
        require(a > 0 and len(v) == size, "flag dimension")
        rows += len(x)
        m = (8 - k) // 2
        # We visit each unordered pair of disjoint m-sets once. Their
        # orientations, internal orders, and the 0 or 1 spare positions
        # contribute 2(m!)^2 to the full permutation sum.
        factor = (den // (a * a)) * 2 * factorial(m) ** 2
        block = gram(v, q, x)
        for row in block:
            for j in range(len(row)):
                row[j] *= factor
        blocks[key] = (index, block)
    # The pinned types use representatives closed under taking prefixes.
    # Check this property before pruning the ordered-root search below.
    for k, key in blocks:
        if k:
            mask = (1 << ((k - 1) * (k - 2) // 2)) - 1
            require((k-1, key & mask) in blocks, "missing prefix")
    return den, rows, blocks


def flag_sum(target, blocks):
    """Evaluate all flag products by exploring ordered roots jointly."""
    def visit(order, remaining, prefix):
        k = len(order)
        pair = blocks.get((k, prefix))
        if pair is None:
            return 0
        index, block = pair
        m = (8 - k) // 2
        values, total = [], 0
        for free in combinations(remaining, m):
            key, mask, vertices = prefix, 0, order
            for v in free:
                key = append(key, vertices, target[v])
                mask |= 1 << v
                vertices += (v,)
            i = index[key]
            for earlier, j in values:
                if not (mask & earlier):
                    total += block[i][j]
            values.append((mask, i))
        if k < 6:
            for i, v in enumerate(remaining):
                child = append(prefix, order, target[v])
                total += visit(order + (v,), remaining[:i] + remaining[i+1:], child)
        return total
    return visit((), tuple(range(8)), 0)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--tables", type=Path, help="folder of pinned data files")
    group.add_argument("--fetch", action="store_true", help="read pinned data over HTTPS")
    args = cli.parse_args()
    ell, q, x, table = read_tables(args.tables)
    require(q > 0 and len(x) == len(ell) == 5, "spectral dimensions")
    require(all(row[i] and not any(row[i+1:]) for i, row in enumerate(ell)),
            "L must be invertible lower triangular")
    r = gram(ell, q, x)
    graphs = catalog()
    scale, terms = spectral_terms(r)
    print(f"{len(graphs)} graphs, {len(terms)} test patterns, {len(table)} types", flush=True)
    den, rows, blocks = make_blocks(table, q)
    print(f"{rows + 5} strict diagonal dominance checks passed", flush=True)
    for i, h in enumerate(graphs, 1):
        spectral = sum(value * injections(a, h) for a, value in terms.items())
        flags_total = flag_sum(h, blocks)
        # Multiply the trace decomposition by 8! * scale * den.
        require(den * spectral + (1 << 80) * scale * flags_total == 0,
                f"nonzero trace identity on graph {i}: {h}")
        if i % 50 == 0 or i == len(graphs):
            print(f"{i}/{len(graphs)} exact identities passed", flush=True)


if __name__ == "__main__":
    main()
