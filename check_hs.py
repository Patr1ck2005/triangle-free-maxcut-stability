"""Finite checks for the Higman--Sims graph. Python 3.10+, standard library.

All arithmetic is integral or rational. The graph is generated from scratch.
The two permutations below are witnesses, not assumed automorphisms.
"""
from fractions import Fraction as Q
from itertools import combinations

V = range(100)
ALL = (1 << 100) - 1


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask -= bit


def graph():
    # Generate the cyclic binary Golay code of length 23. Take the
    # weight-seven words containing coordinate zero and delete it.
    polynomial = sum(1 << i for i in (11, 9, 7, 6, 5, 1, 0))
    words = [0]
    for shift in range(12):
        words += [v ^ (polynomial << shift) for v in words]
    blocks = [v >> 1 for v in words if v & 1 and v.bit_count() == 7]
    check(len(set(blocks)) == len(blocks) == 77, "block count")
    triples = [t for b in blocks for t in combinations(members(b), 3)]
    check(len(set(triples)) == len(triples) == 1540, "Steiner triples")
    # Vertex zero, then 22 points, then the 77 blocks in codeword order.
    rows = [(1 << 23) - 2]
    for i in range(22):
        rows.append(1 + sum(1 << (j + 23) for j, b in enumerate(blocks) if b >> i & 1))
    for a in blocks:
        rows.append((a << 1) + sum(1 << (j + 23) for j, b in enumerate(blocks) if not a & b))
    for i, row in enumerate(rows):
        check(row.bit_count() == 22 and not row >> i & 1, "degree or loop")
        for j in range(i):
            edge = row >> j & 1
            check(edge == (rows[j] >> i & 1), "asymmetry")
            check((row & rows[j]).bit_count() == (0 if edge else 6), "codegree")
    return rows, blocks


# Found by matching vertices using refinement of the adjacency partition.
PERMUTATIONS = (
    (1, 87, 37, 85, 56, 70, 74, 45, 31, 44, 52, 89, 30, 0, 77, 96, 61, 33, 68, 80,
     23, 50, 29, 55, 15, 47, 10, 28, 86, 72, 25, 64, 14, 13, 38, 17, 91, 12, 62, 21,
     84, 58, 36, 63, 49, 22, 32, 69, 20, 40, 42, 9, 53, 94, 51, 97, 43, 5, 26, 82,
     48, 73, 11, 24, 66, 2, 19, 18, 78, 83, 54, 88, 81, 35, 27, 34, 98, 6, 76, 7,
     75, 90, 65, 95, 92, 41, 59, 16, 67, 60, 93, 3, 8, 46, 39, 79, 71, 99, 4, 57),
    (24, 85, 13, 5, 74, 58, 41, 94, 64, 75, 80, 70, 50, 10, 53, 28, 12, 61, 7, 97,
     3, 95, 93, 15, 71, 92, 79, 8, 87, 59, 65, 1, 84, 67, 99, 90, 83, 40, 81, 96,
     69, 91, 16, 39, 4, 60, 2, 57, 46, 23, 62, 0, 78, 86, 89, 32, 63, 88, 82, 98,
     49, 38, 56, 44, 21, 27, 31, 48, 35, 18, 9, 20, 33, 42, 47, 45, 34, 43, 25, 73,
     51, 68, 54, 19, 11, 14, 77, 76, 36, 72, 66, 55, 37, 17, 52, 29, 22, 26, 30, 6),
)


def orbit(seed, action):
    seen, todo = {seed}, [seed]
    while todo:
        x = todo.pop()
        for perm in PERMUTATIONS:
            image = action(x, perm)
            if image not in seen:
                seen.add(image)
                todo.append(image)
    return seen


def image(mask, perm):
    return sum(1 << perm[i] for i in members(mask))


def symmetries(rows):
    for perm in PERMUTATIONS:
        check(sorted(perm) == list(V), "not a permutation")
        check(all(image(rows[i], perm) == rows[perm[i]] for i in V), "not an automorphism")
    sizes = [len(orbit((0, j), lambda pair, g: (g[pair[0]], g[pair[1]]))) for j in (0, 1, 23)]
    check(sizes == [100, 2200, 7700], "pair orbits")
    print("srg(100,22,0,6), ordered-pair orbits:", *sizes)


def cuts(rows, blocks):
    # Seek a bisection with the root positive. A sign assignment in the
    # least eigenspace has seven positive points, say T, and its entry
    # at a block b is 2-|T intersect b|. Verify the result directly.
    good = set()
    for chosen in combinations(range(22), 7):
        t = sum(1 << i for i in chosen)
        if all((t & b).bit_count() in (1, 3) for b in blocks):
            pos = 1 + (t << 1) + sum(1 << (23+j) for j, b in enumerate(blocks)
                                       if (t & b).bit_count() == 1)
            good.add(pos)
    check(len(good) == 352, "number of bisections")

    def positive_at_zero(mask, perm):
        out = image(mask, perm)
        return out if out & 1 else out ^ ALL

    check(orbit(min(good), positive_at_zero) == good, "orbit of bisections")
    for pos in good:
        check(pos.bit_count() == 50, "unbalanced")
        uncut = [row & (pos if pos >> i & 1 else ALL ^ pos) for i, row in enumerate(rows)]
        check(all(row.bit_count() == 7 for row in uncut), "internal degree")
        root_n = uncut[0].bit_count()
        n_rest = sum((uncut[i] >> 23).bit_count() for i in range(1, 23))
        rest = sum((row >> 23).bit_count() for row in uncut[23:])
        check((root_n, n_rest, rest) == (7, 147, 392), "uncut layer counts")
    for i, j in combinations(V, 2):
        separated = sum(((p >> i) ^ (p >> j)) & 1 for p in good)
        check(separated == (240 if rows[i] >> j & 1 else 160), "cut correlation")
    print("352 bisections, 7/147/196 uncut edges by layer, all 4,950 correlations")


def scalar_checks():
    norm2 = lambda k: 1 - (18 + 15*k - Q((18 - 5*k)**2, 28)) / 110
    check(all(norm2(k) < 0 for k in range(7, 18)), "18-set exclusion")
    check(norm2(6) == Q(5, 77), "residual norm")
    allowed = [j for j in range(7) if abs(Q(40, 77)-Q(5*j, 22)) <= norm2(6)]
    check(allowed == [2] and Q(40, 77)-Q(10, 22) == norm2(6), "residual inner product")
    check((42 + Q(42**2, 40))*norm2(6) == Q(123, 22) > Q(100, 22), "residual contradiction")
    # The independent-set residuals above only use the Gram matrix.
    check(1 - Q(53, 110)/Q(77, 100) < Q(3, 8), "large-coordinate threshold")
    check(44*Q(7**2, 100*77) == Q(7, 25), "quadratic term")
    check(16*Q(6, 77) < Q(28, 25)**2, "cubic term")
    for z in [0, Q(3, 8)]:
        slack = Q(53,55)*(2-z) - Q(7,25)*(1-z) - Q(14,25) - 2*z
        check(slack >= Q(2,25), "fourth-degree estimate")
    print("independent-set and fourth-degree scalar inequalities passed")


if __name__ == "__main__":
    adjacency, design = graph()
    symmetries(adjacency)
    cuts(adjacency, design)
    scalar_checks()
