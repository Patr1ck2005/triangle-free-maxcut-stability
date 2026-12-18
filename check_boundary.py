"""Exact arithmetic for the two boundary branches and the finite example.

Python 3.10+, standard library. This checks coefficients using the original
three weight formulas and a truncated-series Newton iteration, independently
of the Taylor formula for the stationary value in the paper.
"""
from fractions import Fraction as Q


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


class Series:
    """Rational power series modulo t^6."""
    n = 6

    def __init__(self, entries):
        if isinstance(entries, Series):
            self.c = entries.c
        elif isinstance(entries, (int, Q)):
            self.c = (Q(entries),) + (Q(0),) * (self.n - 1)
        else:
            values = tuple(map(Q, entries))
            self.c = (values + (Q(0),) * self.n)[:self.n]

    def __add__(self, other):
        return Series(a + b for a, b in zip(self.c, Series(other).c))

    __radd__ = __add__

    def __neg__(self):
        return Series(-x for x in self.c)

    def __sub__(self, other):
        return self + (-Series(other))

    def __rsub__(self, other):
        return Series(other) - self

    def __mul__(self, other):
        b = Series(other).c
        return Series(sum(self.c[j] * b[k-j] for j in range(k+1)) for k in range(self.n))

    __rmul__ = __mul__

    def inverse(self):
        check(self.c[0] != 0, "division by a nonunit")
        out = [1 / self.c[0]]
        for k in range(1, self.n):
            out.append(-sum(self.c[j] * out[k-j] for j in range(1, k+1)) / self.c[0])
        return Series(out)

    def __truediv__(self, other):
        return self * Series(other).inverse()

    def __rtruediv__(self, other):
        return Series(other) * self.inverse()

    def __pow__(self, power):
        value = Series(1)
        for _ in range(power):
            value = value * self
        return value


def ordered_cut(x, n, r):
    return 4 * (7*x*n + 147*n*r + 196*r*r)


def adjacency(x, n, r):
    return 44*x*n + 924*n*r + 1232*r*r


def parameters(x, n, r):
    # Partial fractions: psi(s) = a/(s-5) + b*s + c/s + d.
    return Q(126, 5)*x*x, 22*n*n, 1232*r*r - Q(16, 5)*x*x, 462*r*r


def cost_and_derivatives(p, s):
    a, b, c, d = p
    return (a/(s-5) + b*s + c/s + d,
            b - a/(s-5)**2 - c/s**2,
            2*a/(s-5)**3 + 2*c/s**3)


def series_at(sign, y):
    t = Series([0, 1])
    factor = 1 + Q(8, 7)*y*y*t*t
    root = Series(1)
    for _ in range(3):
        root = (root + factor / root) / 2
    check((root*root-factor).c == Series(0).c, "square root")
    x, n, r = [(1 + sign*a*t*root + b*y*t*t)/100
               for a, b in ((77, 22), (7, -8), (-3, 2))]
    check((x+22*n+77*r).c == Series(1).c, "total weight")
    check(ordered_cut(x, n, r).c == Series([Q(7, 50), 0, Q(49, 50)]).c, "cut series")
    p = parameters(x, n, r)
    s = Series(8)
    for _ in range(3):
        _, derivative, second = cost_and_derivatives(p, s)
        s -= derivative / second
    psi, derivative, _ = cost_and_derivatives(p, s)
    check(derivative.c == Series(0).c, "stationary series")
    cost = adjacency(x, n, r) - psi
    check(cost.c[:4] == (Q(7, 50), 0, -Q(231, 50), 0), "low-order terms")
    return cost.c[4:]


def boundary():
    # Reconstruct the leading quadratic in y by three exact evaluations.
    m, c, p = [series_at(1, y)[0] for y in (-1, 0, 1)]
    b, a = (p-m)/2, (p+m)/2-c
    check(a < 0, "curvature")
    y0 = -b / (2*a)
    check(y0 == Q(924, 95), "stationary coefficient")
    for y in (-7, 0, 1, 19, Q(7, 6), y0):
        for sign in (-1, 1):
            lhs, fifth = series_at(sign, y)
            check(lhs == a*y*y + b*y + c, "quadratic interpolation")
            f = Q(77, 50) + Q(11, 200)*y
            g = Q(231, 200)*y
            check(lhs == 750*f*f - Q(44, 5)*y*y, "fourth order")
            check(fifth == sign*1500*f*(g-Q(77, 4)*f), "fifth order")
    j, ell = series_at(-1, y0)
    check((j, ell) == (Q(1138368, 475), Q(4032099456, 45125)), "winning branch")
    check(series_at(1, y0) == (j, -ell), "opposite branch")
    # Independent calculation using the two orthogonal projections.
    A, B = Q(77, 100), Q(22, 100)
    alpha = (77, 7, -3)
    beta = (22, -8, 2)
    mult = (1, 22, 77)
    dot = sum(k*i*i*b for k, i, b in zip(mult, alpha, beta)) * Q(1, 100**3)
    check(dot / B == Q(14, 25), "projection of alpha squared")
    norm = dot**2 / (B*A**2)
    check(norm == Q(32, 275), "maximal squared projection")
    K = 1 / (Q(1, 10)-Q(1, 330))
    check(K == Q(165, 16) and K*28 / (40-K) == y0, "Schur coefficient")
    check((40*K/(40-K))*50**2*A**2*norm == j, "two fourth-order calculations")
    linear = Q(49, 200)/Q(231, 200)
    quadratic = Q(49, 800)*j / Q(231, 200)**3
    check((linear, quadratic) == (Q(7, 33), Q(179200, 1881)), "inverse coefficients")
    print(f"y(0) = {y0}, fourth coefficient = {j}, winning fifth coefficient = {ell}")
    print(f"envelope coefficients = {linear}, {quadratic}, positive term in delta^(5/2)")


def example():
    # The input is a 30,000-vertex graph represented by its three class sizes.
    order = 30_000
    x, n, r = [Q(k, order) for k in (223, 293, 303)]
    check(x+22*n+77*r == 1, "example total")
    # Every nonoptimal sign assignment on the uniform template misses
    # at least two more edges. Apply the signless Cauchy bounds at gap 2.
    check(2*r*r > 4*(r-x)*n + 19*(r-n)*r and 19**2 > 2*176, "example sign gap")
    cut = ordered_cut(x, n, r) / 4
    check(order**2 * cut == 31_502_450, "example number of deletions")
    p = parameters(x, n, r)
    lo, hi = Q(8), Q(81, 10)
    check(p[0] > 0 and p[2] > 0, "strict convexity")
    check(cost_and_derivatives(p, lo)[1] < 0 < cost_and_derivatives(p, hi)[1], "root bracket")
    check(7 < (22*hi+16)/(hi*(hi-5)) < 8 and n > 8*x/22, "kernel construction")
    for _ in range(80):
        mid = (lo+hi)/2
        if cost_and_derivatives(p, mid)[1] < 0:
            lo = mid
        else:
            hi = mid
    psi, derivative, _ = cost_and_derivatives(p, lo)
    # Tangent and endpoint bounds for convex psi, using the left endpoint.
    lower = (adjacency(x, n, r) - psi)/4
    upper = lower - derivative*(hi-lo)/4
    lo_text, hi_text = "0.03498722863383780", "0.03498722863383781"
    check(Q(lo_text) < lower <= upper < Q(hi_text), "example interval")
    check(cut > Q(7, 200)+Q(7, 33)*(Q(7, 200)-lower), "linear term alone")
    print(f"example: {order} vertices, {order**2 * cut} uncut edges, {lo_text} < S < {hi_text}")


if __name__ == "__main__":
    boundary()
    example()
