"""Formal cd-indices, lifted inequalities, and necessary six-dimensional endpoints."""

from functools import lru_cache
from itertools import combinations, product
from math import comb, prod


def cross_faces(dim, top, lower):
    if top == dim:
        return 1 if lower == dim else 2 ** (lower + 1) * comb(dim, lower + 1)
    return comb(top + 1, lower + 1)


@lru_cache(maxsize=None)
def product_chains(p, q, ranks):
    if not ranks:
        return 1
    largest = ranks[-1]
    return sum(
        cross_faces(2, p, i)
        * cross_faces(4, q, largest - i)
        * product_chains(i, largest - i, ranks[:-1])
        for i in range(max(0, largest - q), min(p, largest) + 1)
    )


def cd_flag(word, ranks):
    """Sum the flag h-coefficients whose b-positions are contained in ranks."""
    i, coefficient = 0, 1
    for letter in word:
        if letter == "c":
            coefficient *= 1 + (i in ranks)
            i += 1
        else:
            coefficient *= int(i in ranks) + int(i + 1 in ranks)
            i += 2
    return coefficient


@lru_cache(maxsize=None)
def toric_chain_weight(dim, ranks):
    # Coefficient of one flag number in Stanley's toric h-polynomial.
    j = ranks[-1] if ranks else -1
    power = dim - j - 1
    if ranks:
        h = toric_chain_weight(j, ranks[:-1])
        g = [h[i] - (h[i - 1] if i else 0) for i in range(j // 2 + 1)]
    else:
        g = [1]
    result = [0] * (dim + 1)
    for i, value in enumerate(g):
        for k in range(power + 1):
            result[i + k] += value * comb(power, k) * (-1) ** (power - k)
    return result


def h_vector(flags, dual=False):
    h = [0] * 7
    for ranks, count in flags.items():
        key = tuple(5 - i for i in reversed(ranks)) if dual else ranks
        for i, weight in enumerate(toric_chain_weight(6, key)):
            h[i] += count * weight
    return h


@lru_cache(maxsize=None)
def polygon_test(v, e, p):
    """Test polygon incidences with p polygons, including antipodal pairing."""
    if p < 36 or e < 3 * v + 2:
        return False
    # At each vertex the 5-figure has minimum degree five. Symmetric rigidity
    # gives the second term. Work with one member of each antipodal polygon pair.
    min_incidences = max(5 * e, 3 * p + 6 * v - 12 - e, 3 * p)
    max_degree = min(35, v - 2)
    if 2 * min_incidences > 30 * v + (max_degree + 5) * (2 * e - 6 * v):
        return False
    pair_count = p // 2
    k, remainder = divmod((min_incidences + 1) // 2, pair_count)
    max_size = min(14, v // 2)
    if v == 18:
        max_size = 4  # A rank-three set has at most four representatives.
    if k + bool(remainder) > max_size:
        return False
    # Each nonedge diagonal belongs to at most one polygon. The v/2 antipodal
    # pairs are excluded. The discrete convex minimum uses consecutive lengths.
    diagonal = k * (k - 3) // 2
    total_diagonals = 2 * (pair_count * diagonal + remainder * (k - 1))
    return total_diagonals <= comb(v, 2) - v // 2 - e


def endpoint_witness(v, b):
    """Project the even rows, keeping a concrete witness at each feasible endpoint."""
    incidence = 6 * max(v, b)

    def eligible_edges(vertices, facets):
        cap = min(362 - facets - 36, vertices * (vertices - 2) // 2)
        return [
            edges
            for edges in range(3 * vertices + 2, cap + 1, 2)
            if degree_test(vertices, edges, incidence) and ridge_test(facets, edges)
        ]

    edges = eligible_edges(v, b)
    ridges = eligible_edges(b, v)
    if not edges or not ridges:
        return None
    # The common parity sum t need not preserve feasibility when increased.
    lowest = max(b + edges[0] + 36, v + ridges[0] + 36)
    for total in range(362, lowest - 1, -2):
        for e in edges:
            q = total - b - e
            if q < 36:
                break
            for r in ridges:
                p = total - v - r
                if p < 36:
                    break
                if (
                    polygon_test(v, e, p)
                    and polygon_test(b, r, q)
                    and defect_test(v, e, p, q, r, b, incidence)
                    and defect_test(b, r, q, p, e, v, incidence)
                ):
                    return v, e, p, q, r, b
    return None


@lru_cache(maxsize=None)
def degree_test(v, e, min_incidence):
    excess = 2 * e - 6 * v
    return (
        3 * (2 * e + min_incidence) <= 125 * v
        and min_incidence <= 6 * v + 8 * excess
        and 46096 <= 120 * (6 * v + 19 * excess)
    )


def ridge_test(v, r):
    max_vertices = 6 if v == 18 else min(27, v // 2)
    return 5762 <= 3 * max_vertices * (max_vertices - 3) * r


def defect_test(v, e, p, q, r, b, incidence):
    m3 = 5 if v == 18 else min(18, v // 2)
    m4 = 6 if v == 18 else min(27, v // 2)
    polygon_excess = max(0, 5 * e - 3 * p, 6 * v - 12 - e)
    other_defects = 2 * (m3 - 4) * q + (2 * (m4 - 5) + 4 * comb(m4 - 4, 2)) * r
    lower = (
        2 * incidence
        - 8 * b
        + 42 * (v - 18)
        + 16 * (e - 6 * v + 12)
        + 14 * polygon_excess
    )
    return other_defects >= lower


def formal_vector():
    flags = {}
    for size in range(7):
        for ranks in combinations(range(6), size):
            flags[ranks] = (
                product_chains(2, 4, ranks)
                - 2 * cd_flag("ccdcc", ranks)
                - 16 * cd_flag("dccd", ranks)
                + 42 * cd_flag("ddd", ranks)
            )
    return flags


def dual(form, rank):
    return {tuple(rank - 2 - i for i in reversed(s)): n for s, n in form.items()}


def factors(rank):
    forms = [{(): 1}]
    for i in range(rank - 1):
        forms.append({(i,): 1, (): -comb(rank, i + 1)})
    if rank == 4:  # polyhedra
        forms.append({(1,): 2, (0,): -3})
    if rank == 5:  # four-polytopes
        forms.extend(
            [
                {(2,): 6, (3,): -6, (0, 2): -1},
                {(1,): 1, (0, 2): 1, (2,): -3, (0,): -4, (): 10},
            ]
        )
    if rank == 6:  # five-polytopes, with no symmetry assumption
        forms.extend(
            [
                {(1,): 1, (3,): 1, (0,): -3, (4,): -3, (): 6},
                {(0, 2, 4): 1, (0, 2): -3, (2, 4): -3, (2,): 9},
                {(1, 3): 2, (0, 3): -3},
                {(2, 4): 6, (3,): -12, (0, 2, 4): -1},
                {(1,): 1, (0, 2): 1, (2,): -3, (0,): -5, (): 15},
            ]
        )
    return forms + [dual(form, rank) for form in forms]


def interval_tests():
    tests = set()
    for ncuts in range(1, 7):
        for cuts in combinations(range(1, 7), ncuts):
            bounds = (0, *cuts, 7)
            cut_ranks = tuple(i - 1 for i in cuts)
            blocks = [factors(b - a) for a, b in zip(bounds, bounds[1:])]
            for forms in product(*blocks):
                terms = []
                for monomials in product(*(form.items() for form in forms)):
                    ranks = tuple(
                        i + j for j, (s, _) in zip(bounds, monomials) for i in s
                    )
                    terms.append(
                        (
                            tuple(sorted(cut_ranks + ranks)),
                            prod(n for _, n in monomials),
                        )
                    )
                tests.add(tuple(sorted(terms)))
    return tests


def ordinary_checks(f):
    v, e, p, q, r, b = (f[i,] for i in range(6))
    n = [v, e, p, q, r, b]
    if any(
        value <= 0 or value % 2 or value * 2 ** (len(s) - 1) > prod(n[i] for i in s)
        for s, value in f.items()
        if s
    ):
        return False
    for flip in (False, True):
        a = dual(f, 7) if flip else f
        v, e, p, q, r, b = (a[i,] for i in range(6))
        h = h_vector(a)
        excess = [x - comb(6, i) for i, x in enumerate(h)]
        if not (
            excess == excess[::-1]
            and all(t >= 0 and t % 2 == 0 for t in excess)
            and excess[:4] == sorted(excess[:4])
        ):
            return False
        x, incidence = a[0, 2], a[0, 5]
        k, rem = divmod(x // 2, p // 2)
        minimum = p * (k * (k - 3) // 2) + 2 * rem * (k - 1)
        if not (
            polygon_test(v, e, p)
            and degree_test(v, e, incidence)
            and ridge_test(v, r)
            and defect_test(v, e, p, q, r, b, incidence)
            and x >= max(5 * e, 3 * p + 6 * v - 12 - e)
            and incidence <= v * b // 2
            and x >= 3 * p
            and k + bool(rem) <= min(14, v // 2)
            and 2 * x <= 30 * v + (min(35, v - 2) + 5) * (2 * e - 6 * v)
            and minimum <= comb(v, 2) - v // 2 - e
            and 3 * (2 * e + incidence) <= a[0, 2] + a[0, 4] + 6 * v
            and a[0, 2] + a[0, 4] <= 119 * v
        ):
            return False
    return True


def slacks(f, tests):
    return [sum(f[s] * n for s, n in form) for form in tests]


def cd_coefficients(flags):
    """Recover degree-six cd coefficients by triangular elimination in the ab-basis."""

    def words(degree):
        if degree == 0:
            yield ""
        if degree >= 1:
            yield from ("c" + w for w in words(degree - 1))
        if degree >= 2:
            yield from ("d" + w for w in words(degree - 2))

    def ab_flag_h(word, ranks):
        # In a specific ab-word each d must cover exactly one b.
        i = 0
        for letter in word:
            if letter == "d":
                if (i in ranks) == (i + 1 in ranks):
                    return 0
                i += 2
            else:
                i += 1
        return 1

    h = {
        s: sum(
            (-1) ** (len(s) - len(t)) * v
            for t, v in flags.items()
            if set(t).issubset(s)
        )
        for s in flags
    }
    # With a<b the least ab-word of a cd-word replaces c by a and d by ab.
    # These least words are distinct (every b pairs with its preceding a).
    coefficients = {}
    for word in sorted(words(6), key=lambda w: w.replace("c", "a").replace("d", "ab")):
        least = word.replace("c", "a").replace("d", "ab")
        ranks = tuple(i for i, letter in enumerate(least) if letter == "b")
        coefficient = h[ranks]
        coefficients[word] = coefficient
        for s in h:
            h[s] -= coefficient * ab_flag_h(word, s)
    assert all(value == 0 for value in h.values())
    return coefficients


def verify():
    tests = interval_tests()
    assert len(tests) == 452
    first = formal_vector()
    second = {
        s: n + 6 * cd_flag("ddcc", s) + 8 * cd_flag("cddc", s) - 28 * cd_flag("ddd", s)
        for s, n in first.items()
    }
    rows = {}
    for label, candidate, negatives, expected_h in [
        ("star", first, 24, ([1, 26, 89, 158, 89, 26, 1], [1, 14, 41, 110, 41, 14, 1])),
        ("prime", second, 0, ([1, 26, 95, 130, 95, 26, 1], [1, 14, 41, 76, 41, 14, 1])),
    ]:
        values = slacks(candidate, tests)
        assert len(candidate) == 64 and ordinary_checks(candidate)
        assert sum(x < 0 for x in values) == negatives
        cd = cd_coefficients(candidate)
        assert cd["cccccc"] == 1 and all(value >= 0 for value in cd.values())
        poly = [candidate[i,] for i in range(6)]
        assert poly == [32, 128, 230, 214, 100, 20] and 1 + sum(poly) == 725
        assert candidate[0, 5] == 304
        full = candidate[tuple(range(6))]
        assert full == 46096 == 8 * candidate[0, 2, 4] == 8 * candidate[1, 3, 5]
        details = []
        for i, side in enumerate((candidate, dual(candidate, 7))):
            h = h_vector(side)
            assert h == expected_h[i]
            v, e, p, q, r, b = (side[j,] for j in range(6))
            x, incidence = side[0, 2], side[0, 5]
            G, H = h[2] - h[1] - 9, h[3] - h[2] - 5
            defect = (
                sum((2**j - 4) * t for j, t in enumerate(h))
                + 2 * incidence
                - 8 * b
                - 725
            )
            assert defect == 2 * incidence - 8 * b + 42 * (v - 18) + 16 * G + 4 * H
            k, rem = divmod(x // 2, p // 2)
            diagonal = p * (k * (k - 3) // 2) + 2 * rem * (k - 1)
            cap = 6 * (side[2, 4] - side[3, 4])
            details.append(
                {
                    "toric_h": h,
                    "G": G,
                    "H": H,
                    "defect": defect,
                    "four_face_cap": cap,
                    "diagonal_minimum": diagonal,
                    "diagonal_capacity": comb(v, 2) - v // 2 - e,
                    "figure_sum": x + side[0, 4],
                    "figure_cap": 119 * v,
                }
            )
        if label == "star":
            assert candidate[0, 2, 4] - details[0]["four_face_cap"] == 2
        else:
            assert min(values) == 0
            assert [t["defect"] for t in details] == [2116, 844]
            assert [t["four_face_cap"] for t in details] == [5808, 6192]
        rows[label] = {
            "cd_coefficients": cd,
            "flags_by_dimension_set": {
                ",".join(map(str, s)): f for s, f in candidate.items()
            },
            "f": poly,
            "s": 725,
            "I": incidence,
            "full_flags": full,
            "negative_interval_slacks": sorted(x for x in values if x < 0),
            "rank_set_capacities_checked": len(candidate) - 1,
            "sides": details,
        }

    coarse = [
        (v, b)
        for v in range(18, 82, 2)
        for b in range(v, 104, 2)
        if max(3 * v + b, v + 3 * b) <= 326
    ]
    retained = [(v, b) for v, b in coarse if endpoint_witness(v, b)]
    upper = [74, 72, 72, 70, 70, 68, 66, 66, 66, 64, 64, 62, 62, 60, 58, 58, 58, 56, 56]
    assert retained == [
        (v, b) for v, m in zip(range(18, 56, 2), upper) for b in range(v, m + 1, 2)
    ]
    assert len(coarse) == 715 and len(retained) == 288
    assert sum(v > 18 for v, b in retained) == 259
    return {
        "formal_polynomials": rows,
        "distinct_interval_tests": len(tests),
        "coarse_pairs": len(coarse),
        "retained_pairs": len(retained),
        "pairs_above_18": 259,
        "endpoint_maxima": dict(zip(map(str, range(18, 56, 2)), upper)),
    }


if __name__ == "__main__":
    verify()
    print("Six-dimensional obstructions passed.")
