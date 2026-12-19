"""Exact finite checks for the massless sinh-Gordon estimates.

Run with python3 -I -B verify_pc12656.py. The finite models are diagnostics.
They do not establish limits, identify random measures or prove stationarity.
"""

from fractions import Fraction as Q
from math import lcm
from random import Random


def coercivity_constant(gap, mean, c2):
    return 1 / gap + 2 / mean + 2 * c2 * (1 + 1 / gap) / mean**2


def scalar_cases(rng):
    def pos():
        return Q(rng.randint(1, 97), rng.randint(1, 97))

    for i in range(2000):
        gamma, mu, a = pos(), pos(), pos()
        variance = a / gamma * (1 if i % 2 == 0 else Q(1, 1 + i))
        mean = a / (mu * variance) * (1 if i % 3 else (1 + pos()))
        assert a**2 <= variance * mu * mean * a and gamma * variance <= a
        assert mean >= gamma / mu

        # Choose perfect squares so both radicals in the comparison are exact.
        root_m, root_v, c = pos(), pos() if i % 5 else Q(0), pos() if i % 7 else Q(0)
        m, v = root_m**2, root_v**2
        u = pos() if i % 11 else Q(0)
        b = (1 + gamma) * u + pos()
        d = b**2 - u**2
        r = (root_m * root_v + c * b) / m
        if i % 2:
            r /= 1 + pos()
        assert gamma * u**2 <= d and m * r**2 <= root_m * r * root_v + c * r * b
        assert r**2 + u**2 <= coercivity_constant(gamma, m, c**2) * (d + v)
        q = Q(i, i + 1)
        terms = i % 43 + 1
        total = sum(a * q**j for j in range(terms))
        assert total * (1 - q) == a * (1 - q**terms) <= a
    print("PASS  2000 scalar coercivity, constant mode and geometric cases")


def positive_definite(matrix):
    """Sylvester's criterion via exact fraction-free elimination."""
    size = len(matrix)
    scale = lcm(*(v.denominator for row in matrix for v in row))
    t = [[int(v * scale) for v in row] for row in matrix]
    assert all(t[i][j] == t[j][i] for i in range(size) for j in range(i))
    previous = 1
    for k in range(size):
        pivot = t[k][k]
        if pivot <= 0:
            return False
        for i in range(k + 1, size):
            for j in range(i, size):
                numerator = pivot * t[i][j] - t[k][i] * t[k][j]
                t[i][j], rem = divmod(numerator, previous)
                assert rem == 0
        previous = pivot
    return True


def spatial_graph(n):
    """The positive operator -n^2 times the periodic nearest-neighbor Laplacian."""
    sites = range(n**2)
    bonds = []
    lap = [[0 for _ in sites] for _ in sites]
    for x in sites:
        i, j = divmod(x, n)
        for y in ((i + 1) % n * n + j, i * n + (j + 1) % n):
            bonds.append((x, y))
            lap[x][x] += n**2
            lap[y][y] += n**2
            lap[x][y] -= n**2
            lap[y][x] -= n**2
    return sites, bonds, lap


def green(lap):
    """Invert I + Laplacian exactly and check the inverse."""
    s = range(len(lap))
    a = [[row[j] + int(i == j) for j in s] for i, row in enumerate(lap)]
    t = [list(map(Q, a[i])) + [Q(i == j) for j in s] for i in s]
    for j in s:
        assert t[j][j] > 0
        t[j] = [v / t[j][j] for v in t[j]]
        for i in s:
            if i != j:
                t[i] = [x - t[i][j] * y for x, y in zip(t[i], t[j])]
    g = [row[len(lap):] for row in t]
    for x in s:
        assert min(g[x]) >= 0 and sum(g[x]) == 1
        for y in s:
            assert sum(a[x][z] * g[z][y] for z in s) == int(x == y)
    return g


def finite_product(n, gap, m, rng):
    """Uniform Gibbs law on n states, refresh at rate gap, spatial n-by-n torus.

    In state i killing has height n*m on column i and vanishes elsewhere.
    The Schur kernel is the second moment times the Green kernel.
    Each finite matrix certificate applies to every real vector of that size.
    """
    env = range(n)
    s, bonds, lap = spatial_graph(n)
    g = green(lap)
    w = [[m * n if x % n == i else Q(0) for x in s] for i in env]
    assert all(sum(w[i][x] for i in env) / n == m for x in s)
    second = [[sum(w[i][x] * w[i][y] for i in env) / n
            for y in s] for x in s]
    kernel = [[g[x][y] * second[x][y] for y in s] for x in s]
    assert all(kernel[x][y] == kernel[y][x] for x in s for y in s)
    c2 = max(map(sum, kernel))
    constant = coercivity_constant(gap, m, c2)

    # Unweighted matrix representation. A common Gibbs factor 1/n cancels.
    pairs = [(i, x) for i in env for x in s]
    matrix = []
    for i, x in pairs:
        row = []
        for j, y in pairs:
            diffusion = gap * (int(i == j) - Q(1, n)) * int(x == y)
            spatial = int(i == j) * lap[x][y]
            diag = int((i, x) == (j, y))
            row.append(constant * (diffusion + spatial + w[i][x] * diag) - diag)
        matrix.append(row)
    assert positive_definite(matrix)

    for trial in range(40):
        f = [[Q(rng.randint(-8, 8), rng.randint(1, 5)) for _ in s] for _ in env]
        if trial == 0:
            f = [[Q(1) for _ in s] for _ in env]
        if trial == 1:
            f = [[Q(w[i][x] == 0) for x in s] for i in env]
        mean = [sum(f[i][x] for i in env) / n for x in s]
        r2 = sum(x**2 for x in mean)
        u2 = sum((f[i][x] - mean[x])**2 for i, x in pairs) / n
        norm = sum(f[i][x]**2 for i, x in pairs) / n
        d = gap * u2 + n * sum((f[i][x] - f[i][y])**2 for i in env for x, y in bonds)
        v = sum(w[i][x] * f[i][x]**2 for i, x in pairs) / n
        mixed = sum(mean[x] * w[i][x] * f[i][x] for i, x in pairs) / n
        centered = sum(mean[x] * (w[i][x] - m) * (f[i][x] - mean[x])
                       for i, x in pairs) / n
        assert norm == r2 + u2 and m * r2 == mixed - centered
        assert mixed**2 <= m * r2 * v
        dual = sum(kernel[x][y] * mean[x] * mean[y] for x in s for y in s)
        assert 0 <= dual <= c2 * r2
        assert centered**2 <= dual * (d + u2)
        assert norm <= constant * (d + v)
    print(f"PASS  n={n}, dimension={n**3}, C^2={c2}, all leading minors and 40 fields")


def negative_controls():
    # With no environmental mixing, mass can avoid a positive-mean potential.
    potential, field = (Q(0), Q(2)), (Q(1), Q(0))
    assert sum(potential) / 2 == 1
    norm = sum(t**2 for t in field) / 2
    killing = sum(v * t**2 for v, t in zip(potential, field)) / 2
    assert norm > 0 and killing == 0

    # A constant test field invalidates a fixed bound as the mean goes to zero.
    tiny = Q(1, 10**7)
    assert 1 > coercivity_constant(Q(1), Q(1), Q(0)) * tiny
    assert 1 <= coercivity_constant(Q(1), tiny, Q(0)) * tiny

    # Row sums alone do not suffice for nonsymmetric kernels.
    x, k = (2, 1), ((1, 0), (1, 0))
    assert sum(k[i][j] * x[i] * x[j] for i in range(2) for j in range(2)) > (
        max(map(sum, k)) * sum(t**2 for t in x))
    assert not positive_definite([[1, 1], [1, 1]])
    assert not positive_definite([[1, 2], [2, 1]])
    print("PASS  missing gap, vanishing mean, asymmetric kernel and two matrix controls")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    rng = Random(12656)
    scalar_cases(rng)
    for side in (2, 3, 4, 5):
        finite_product(side, Q(side + 1, 3), Q(2, side - 1), rng)
    negative_controls()
    print("Finite diagnostics only. No continuum limit or uniqueness claim is tested.")

