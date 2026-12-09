"""Exact volume products, face counts, and sharp three-dimensional strata."""

from fractions import Fraction
from itertools import product
from math import comb, factorial, prod


def split_volumes(clique, stable, neighbors):
    """Return k! times the volume of every induced stable-set polytope."""
    n = len(clique) + len(stable)
    volumes = []
    for mask in range(1 << n):
        bins = [c for c in clique if mask & (1 << c)]
        choices = [
            [-1] + [c for c in bins if c not in neighbors[s]]
            for s in stable
            if mask & (1 << s)
        ]
        weight = 0
        for assignment in product(*choices):
            weight += prod(factorial(assignment.count(c)) for c in set(assignment))
        volumes.append(weight)
    return volumes


def volume_sum(volumes):
    full = len(volumes) - 1
    return sum(value * volumes[full ^ mask] for mask, value in enumerate(volumes))


def face_excess(clique, stable, neighbors):
    """Freij–Henze–Schmitt–Ziegler's exceptional signed partitions."""
    total = 0
    for mask in range(1, 1 << (len(clique) + len(stable))):
        cset = {c for c in clique if mask & (1 << c)}
        sset = {s for s in stable if mask & (1 << s)}
        if all(neighbors[c] & sset for c in cset) and all(
            cset - neighbors[s] for s in sset
        ):
            total += 1 << (len(cset) + len(sset))
    return total


def hansen_example(m):
    # Path 2--0--1--3. Each extra node sees exactly the middle two.
    n = m + 4
    d = n + 1
    clique, stable = (0, 1), range(2, n)
    neighbors = [set() for _ in range(n)]
    edges = [(2, 0), (0, 1), (1, 3)]
    edges.extend((s, c) for s in range(4, n) for c in clique)
    for u, v in edges:
        neighbors[u].add(v)
        neighbors[v].add(u)
    complement = [set(range(n)) - {i} - row for i, row in enumerate(neighbors)]
    u = volume_sum(split_volumes(clique, stable, neighbors))
    v = volume_sum(split_volumes(stable, clique, complement))
    excess = face_excess(clique, stable, neighbors)
    normalized = Fraction(u * v, (1 << n) * factorial(d))
    falling_four = d * (d - 1) * (d - 2) * (d - 3)
    assert u == 4 * factorial(m + 1) * (m * m + 7 * m + 11)
    assert v == 2 ** (m + 2) * (m * m + 7 * m + 11)
    assert normalized == 1 + Fraction(1, falling_four)
    assert excess == 16
    faces = 3**d + excess
    ratio = normalized * Fraction(3**d, faces)
    assert (ratio > 1) == (d >= 11)
    return d, u, v, faces, normalized, ratio


def clipped_faces(d, k):
    vertices_and_boxes = sum(comb(d, i) * 2**i for i in range(k + 1))
    on_one_norm = sum(
        comb(d, m) * 2**m * sum(comb(m, i) for i in range(k))
        for m in range(k + 1, d + 1)
    )
    return vertices_and_boxes + on_one_norm


def clipped_volume_product(d, k):
    numerator = sum((-1) ** j * comb(d, j) * (k - j) ** d for j in range(k))
    return Fraction(4**d * numerator, factorial(k) * k ** (d - k))


def check_volume():
    assert 3**8 * 8**8 * 2 * 8**8 > 3 * 7**7 * 33**8
    assert 81 * 8**3 > 33**3
    assert 3 * 33**300 >= 32 * 301 * 32**300
    full_tests = []
    for d in range(1, 300):
        for k in range(1, d + 1):
            if 8 * k <= d or 3 * k >= 2 * d:
                continue  # Analytic outer ranges.
            free = d - k + 1
            layer = 2 ** (k - 1) * comb(d, k - 1) * (3**free - 1 - 2 * free)
            if layer >= 4**d:
                continue  # Strict Santaló cutoff.
            faces = clipped_faces(d, k)
            value = clipped_volume_product(d, k) / faces
            assert value < Fraction(157, 100) ** d
            full_tests.append((d, k))
    assert len(full_tests) == 80 and max(d for d, k in full_tests) == 87
    sample = {}
    for d, k in [(3, 2), (4, 2), (12, 2), (24, 3), (24, 12), (24, 20)]:
        faces = clipped_faces(d, k)
        volume = clipped_volume_product(d, k)
        assert volume < faces * Fraction(157, 100) ** d
        sample[f"{d},{k}"] = [faces, str(volume)]
    return {"middle_pairs": full_tests, "sample_faces_and_normalized_volumes": sample}


def cross_projection(weights):
    """Normalized product for a projected cross-polytope via signed sums and box splines."""
    n = len(weights)
    mean = sum(
        abs(sum(s * w for s, w in zip(signs, weights)))
        for signs in product((-1, 1), repeat=n)
    ) / Fraction(2**n)
    density_sum = 0
    for mask in range(1 << n):
        subtotal = sum(w for i, w in enumerate(weights) if mask & (1 << i))
        term = max(0, sum(weights) - 2 * subtotal) ** (n - 1)
        density_sum += (-1) ** bin(mask).count("1") * term
    density = density_sum / (Fraction(2**n * factorial(n - 1)) * prod(weights))
    return 2 * mean * density


def check_small_strata():
    table = {}
    for n, expected in enumerate(
        [(27, "1"), (141, "575/512"), (303, "33/32"), (1429, "41209/36864")], 4
    ):
        faces = sum(
            comb(n, j) * comb(n - j, k)
            for j in range(n + 1)
            for k in range(n - j + 1)
            if abs(2 * k - n + j) < j or j == 0 == 2 * k - n
        )
        value = cross_projection([1] * n)
        assert (faces, str(value)) == expected
        table[str(n - 1)] = [faces, str(value)]
    for i in range(1, 20):
        r = Fraction(i, 20)
        assert cross_projection([1, 1, r, r]) == 1 + (r - r * r) / 6
        t = r / 2
        for u in (t, (t + Fraction(1, 2)) / 2, Fraction(1, 2)):
            value = cross_projection([1 - t, 1 - u, u, t])
            maximum_at_t = (2 - t) * (3 - 4 * t * t) / (6 * (1 - t))
            assert value <= maximum_at_t
            if u == Fraction(1, 2):
                assert value == maximum_at_t
    peak = cross_projection([1, 1, Fraction(1, 2), Fraction(1, 2)])
    assert peak * Fraction(4**3, factorial(3)) == Fraction(100, 9)
    lo, hi = Fraction(26721438, 10**8), Fraction(26721439, 10**8)

    def derivative(t):
        return 3 - 16 * t + 20 * t * t - 8 * t**3

    assert derivative(lo) > 0 > derivative(hi)
    # Rational interval evaluation bounds the maximum without rounding its root.
    upper = Fraction(32, 3) * (2 - lo) * (3 - 4 * lo**2) / (6 * (1 - hi))
    assert upper < Fraction(32 * 35, 81)
    return {
        "equal_weights_faces_X": table,
        "maximum_product_31": "100/9",
        "maximizer_35_root_interval": [str(lo), str(hi)],
    }


def verify():
    hansen = {}
    for m in range(7):
        d, u, v, faces, value, ratio = hansen_example(m)
        hansen[str(d)] = {
            "U": u,
            "U_complement": v,
            "s": faces,
            "X": str(value),
            "R": str(ratio),
        }
    eps = Fraction(1, 10**7)
    assert ratio == Fraction(155909043, 155903440)
    assert ((1 - eps) / (1 + eps)) ** 11 >= 1 - 22 * eps
    assert (1 - 22 * eps) * ratio > 1
    # In height and clique coordinates the complementary facet normals are independent.
    assert (1 + eps) * 2 - (-2) * (-1 + eps) == 4 * eps != 0

    projected = {}
    for d in range(1, 76):
        faces = 3 ** (d + 1) - 2 ** (d + 2) + 2
        numerator = (d + 1) * comb(2 * d, d)
        ratio = Fraction(numerator * 3**d, 4**d * faces)
        assert (ratio > 1) == (d >= 27)
        if d in (26, 27, 75):
            projected[str(d)] = {
                "s": faces,
                "X": str(Fraction(numerator, 4**d)),
                "R": str(ratio),
            }
    base_power = Fraction(numerator, faces)
    assert Fraction(1342240, 10**6) ** 75 < base_power < Fraction(1342241, 10**6) ** 75
    return {
        "hansen": hansen,
        "projective_epsilon": str(eps),
        "diagonal": projected,
        "clipped_cubes": check_volume(),
        "strata": check_small_strata(),
    }


if __name__ == "__main__":
    verify()
    print("Mahler examples passed.")
