"""Flag recurrences, oriented interval counts, and exact exponential cutoffs."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, prod


def check_rank_bands():
    # Upper bounds on 100*log(W)/E, rounded upwards at each rank split.
    cost = [0, 0]
    for n in range(2, 257):
        mass = 2**n - 2
        possibilities = []
        for h in range(1, n // 2 + 1):
            charge = (100 * 2**n + mass - 1) // mass
            possibilities.append(charge + max(cost[h : n - h + 1]))
            mass -= 2 * comb(n, h)
        cost.append(min(possibilities))
    assert max(cost) == 1414
    for exponent, levels, bound, threshold in [
        (50, 62, 81, Fraction(157, 100)),
        (80, 107, 129, Fraction(2)),
    ]:
        assert 2**exponent * 5**levels <= 256 * 8**levels
        assert Fraction(1414, 100) + Fraction(16 * levels, 15) <= bound
        assert 140 * Fraction(201, 200) ** (139 * bound) < threshold**139
    return max(cost)


def zonotope(d, n):
    faces = 1 + 2 * sum(2**j * comb(n, j) for j in range(d - 1, -1, -2))
    flags = 2**d * factorial(d - 1) * comb(n, d - 1)
    # A separate sum counts k-faces from chambers of the restricted arrangement.
    by_rank = [
        2 * comb(n, k) * sum(comb(n - k - 1, j) for j in range(d - k)) for k in range(d)
    ]
    assert faces == 1 + sum(by_rank)
    return faces, Fraction(flags, factorial(d) * faces)


def subsets(size, degree):
    return [
        sum(1 << i for i in indices) for indices in combinations(range(size), degree)
    ]


def segre_checks():
    # Independent path count, with the order and labels represented explicitly.
    for q in range(1, 6):
        layers = [
            [(a, b) for a in subsets(q, k) for b in subsets(q, k)] for k in range(q + 1)
        ]
        assert sum(map(len, layers)) == comb(2 * q, q)
        counts = {(0, 0): 1}
        for layer in layers[1:]:
            counts = {
                (c, d): sum(
                    v for (a, b), v in counts.items() if a & c == a and b & d == b
                )
                for c, d in layer
            }
        assert sum(counts.values()) == factorial(q) ** 2
    for q in range(1, 61):
        for k in range(q + 1):
            assert comb(2 * k, k) * comb(2 * (q - k), q - k) <= comb(2 * q, q)

    # Compare sparse chain counts to direct incidence, including the Boolean factor.
    q, t = 3, 3
    layers = [[] for _ in range(q + t + 1)]
    for k in range(q + 1):
        for a, b, c in product(subsets(q, k), subsets(q, k), range(1 << t)):
            layers[k + bin(c).count("1")].append(a | b << q | c << (2 * q))
    for mask in range(1 << (q + t - 1)):
        cuts = [0] + [k for k in range(1, q + t) if mask >> (k - 1) & 1] + [q + t]
        gaps = [b - a for a, b in zip(cuts, cuts[1:])]
        counts = {0: 1}
        for cut in cuts[1:]:
            counts = {
                b: sum(v for a, v in counts.items() if a & b == a) for b in layers[cut]
            }
        weighted = 0
        for active in product(*(range(min(q, gap) + 1) for gap in gaps)):
            if sum(active) == q:
                weight = prod(comb(g, h) for g, h in zip(gaps, active))
                weighted += weight * (
                    factorial(q) // prod(factorial(h) for h in active)
                )
        simplex = factorial(q + t) // prod(factorial(g) for g in gaps)
        assert sum(counts.values()) * comb(q + t, q) == weighted * simplex


def oriented_size(q):
    if q < 3:
        return 2**q
    return 2 * comb(2 * q, q) - 2 * q * q - 2


def oriented_ranks(q):
    if q <= 2:
        return [comb(q, j) for j in range(q + 1)]
    return [comb(q, j) ** 2 * (2 if 2 <= j <= q - 2 else 1) for j in range(q + 1)]


def oriented_checks():
    for q in range(2, 7):
        count = {(0, 0, 0): 1}
        arcs = []
        for _ in range(q):
            following, layer_arcs = {}, {}
            for (a, b, sign), paths in count.items():
                children = []
                for i in range(q):
                    for j in range(q):
                        if a >> i & 1 or b >> j & 1:
                            continue
                        flip = (
                            bin(a >> (i + 1)).count("1") + bin(b >> (j + 1)).count("1")
                        ) % 2
                        child = (a | 1 << i, b | 1 << j, sign ^ flip)
                        children.append(child)
                        following[child] = following.get(child, 0) + paths
                layer_arcs[a, b, sign] = children
            arcs.append(layer_arcs)
            count = following
        top = (2**q - 1, 2**q - 1, 0)
        assert count[top] == factorial(q) ** 2 // 2
        good = {top}
        ranks = [1]
        for layer_arcs in reversed(arcs):
            good = {
                a for a, children in layer_arcs.items() if good.intersection(children)
            }
            ranks.append(len(good))
        assert ranks == oriented_ranks(q)
        assert sum(ranks) == oriented_size(q)
        if q == 4:
            assert ranks == [1, 16, 72, 16, 1]
    for r in range(61):
        for k in range(r + 1):
            assert oriented_size(k) * oriented_size(r - k) <= oriented_size(r)
    rows = [oriented_ranks(r) for r in range(41)]
    for r, row in enumerate(rows):
        for a in range(r + 1):
            b = r - a
            for j, value in enumerate(row):
                assert value >= sum(
                    rows[a][i] * rows[b][j - i]
                    for i in range(max(0, j - b), min(a, j) + 1)
                )
    assert 19 * comb(12, 6) > 40 * comb(6, 3) ** 2
    assert 10 * (2 * 6**2 + 2) <= comb(12, 6)


def hypersimplex_faces(m, k):
    vertices = comb(m, k)
    mixed = sum(
        comb(m, i) * comb(m - i, j)
        for i in range(k)
        for j in range(m - i + 1)
        if 0 < k - i < j
    )
    return 1 + vertices + mixed  # full lattice, including empty


def check_formulas():
    flags = {}
    for m in range(2, 35):
        for k in range(1, m):
            if k in (1, m - 1):
                flags[m, k] = factorial(m)
            else:
                flags[m, k] = m * (flags[m - 1, k - 1] + flags[m - 1, k])
            assert flags[m, k] == factorial(m) * comb(m - 2, k - 1)
            if 2 <= k <= m // 2:
                assert hypersimplex_faces(m, k) >= comb(m, k - 1) * 2 ** (m - k)
    assert 2**8 >= 2 * (2 * 16 + 1)
    assert 2 * 33**2 > 35**2
    for a in range(1, 9):
        s = (2 ** (a + 1) - 1) ** 2
        for r in range(1, 5):
            d = 4 * a * r
            flags_cart = factorial(d) * (a + 1) ** (4 * r)
            assert Fraction(flags_cart, factorial(d + 1)) == Fraction(
                (a + 1) ** (4 * r), d + 1
            )
            assert s ** (2 * r) + 1 <= (s + 1) ** (2 * r)
    assert 3 * 275**8 > 32 * 204**8
    assert 157 * 71 < 223 * 50
    moment_bound = Fraction(64, 47) ** 64 * Fraction(65**65, 64**64) * Fraction(512, 15)
    assert moment_bound < Fraction(157, 100) ** 64


def verify():
    rank_cost = check_rank_bands()
    ratios = {}
    for d in (5, 6, 16, 32, 64):
        faces, ratio = zonotope(d, 2 * d)
        assert Fraction(1, 2 * d) < ratio < Fraction(1, d)
        assert zonotope(d, d)[0] == 3**d
        ratios[str(d)] = {"s": faces, "flags_over_factorial_faces": str(ratio)}
    for d in range(1, 185):
        assert ((2 ** (d + 1) - 1) * 100**d <= 201**d) == (d >= 139)
        if d >= 2:
            assert ((10 * 2 ** (d - 2) - 1) * 100**d <= 201**d) == (d >= 184)
    segre_checks()
    oriented_checks()
    check_formulas()
    return {
        "maximum_rank_cost_hundredths": rank_cost,
        "largest_rank": 256,
        "dimension_exponents": [50, 80],
        "zonotopes": ratios,
        "segre_direct_max": 5,
        "segre_interval_max": 60,
        "segre_rank_sets": 32,
        "orientation_direct_max": 6,
        "orientation_split_max": 60,
        "orientation_convolution_max": 40,
        "hypersimplex_max": 34,
        "few_pairs_face_base": "51/25",
        "few_pairs_volume_upper_base": "157/100",
    }


if __name__ == "__main__":
    verify()
    print("Flag bounds passed.")
