"""Exact face lattices from facet supports, Gale sections, and radial subdivisions."""

from itertools import combinations, permutations, product
from math import comb, factorial, gcd


def det2(a, b):
    return a[0] * b[1] - a[1] * b[0]


def plane_test(free):
    axes = [a for a in free if a != (0, 0)]
    if not axes:
        return 0, lambda w: w == (0, 0)
    first = axes[0]
    if all(det2(first, a) == 0 for a in axes):
        j = 0 if first[0] else 1
        radius = sum(abs(a[j]) for a in axes)
        return 1, lambda w: det2(first, w) == 0 and abs(w[j]) < radius
    widths = [(a, sum(abs(det2(a, b)) for b in axes)) for a in axes]
    return 2, lambda w: all(abs(det2(a, w)) < h for a, h in widths)


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def space_test(free):
    axes = [a for a in free if any(a)]
    if not axes:
        return 0, lambda w: not any(w)
    normals = set()
    for a, b in combinations(axes, 2):
        v = cross(a, b)
        divisor = gcd(gcd(v[0], v[1]), v[2])
        if divisor:
            if next(x for x in v if x) < 0:
                divisor = -divisor
            normals.add(tuple(x // divisor for x in v))
    if not normals:
        a = axes[0]
        j = next(i for i, x in enumerate(a) if x)
        radius = sum(abs(b[j]) for b in axes)
        return 1, lambda w: not any(cross(a, w)) and abs(w[j]) < radius
    normal = next(iter(normals))
    if len(normals) == 1:
        drop = next(i for i, x in enumerate(normal) if x)
        keep = [i for i in range(3) if i != drop]

        def project(a):
            return a[keep[0]], a[keep[1]]

        _, inside = plane_test([project(a) for a in axes])
        return 2, lambda w: dot(w, normal) == 0 and inside(project(w))
    widths = [(v, sum(abs(dot(v, a)) for a in axes)) for v in normals]
    return 3, lambda w: all(abs(dot(v, w)) < h for v, h in widths)


def face_vector(columns):
    n = len(columns)
    ambient = len(columns[0])
    test = {2: plane_test, 3: space_test}[ambient]
    if test(columns)[0] != ambient:
        raise ValueError("The matrix must have full row rank.")
    counts = [0] * (n - ambient + 1)
    for size in range(n + 1):
        for free in combinations(range(n), size):
            rank, meets = test([columns[i] for i in free])
            fixed = [a for i, a in enumerate(columns) if i not in free]
            for signs in product((-1, 1), repeat=len(fixed)):
                w = tuple(
                    sum(sign * a[j] for sign, a in zip(signs, fixed))
                    for j in range(ambient)
                )
                if meets(w):
                    counts[size - rank] += 1
    assert counts[-1] == 1
    assert all(f % 2 == 0 for f in counts[:-1])
    assert sum((-1) ** i * f for i, f in enumerate(counts)) == 1
    return counts


def face_total_by_vertices(columns):
    """Enumerate basic feasible points, then intersect their tight vertex sets."""
    n, r = len(columns), len(columns[0])
    vertices = set()
    for basis in combinations(range(n), r):
        a, b = (columns[i] for i in basis[:2])
        if r == 2:
            denominator = det2(a, b)
            dual = [(b[1], -b[0]), (-a[1], a[0])]
        else:
            c = columns[basis[2]]
            dual = [cross(b, c), cross(c, a), cross(a, b)]
            denominator = dot(a, dual[0])
        if not denominator:
            continue
        fixed = [i for i in range(n) if i not in basis]
        for signs in product((-1, 1), repeat=len(fixed)):
            target = [
                -sum(s * columns[i][j] for i, s in zip(fixed, signs)) for j in range(r)
            ]
            numerators = [sum(x * y for x, y in zip(row, target)) for row in dual]
            if any(abs(x) > abs(denominator) for x in numerators):
                continue
            tight = sum(1 << (2 * i + int(s > 0)) for i, s in zip(fixed, signs))
            for i, x in zip(basis, numerators):
                if abs(x) == abs(denominator):
                    tight |= 1 << (2 * i + int(x == denominator))
            vertices.add(tight)
    vertices = sorted(vertices)
    faces = {(1 << len(vertices)) - 1}
    for bit in range(2 * n):
        side = sum(1 << i for i, v in enumerate(vertices) if v & (1 << bit))
        faces.update({face & side for face in faces})
    return len(faces - {0})


def lattice(ground_size, supports):
    """Intersect facet supports. Input may include redundant supporting inequalities."""
    whole = (1 << ground_size) - 1
    supports = set(supports) - {0, whole}
    levels = [[whole]]
    chains = {whole: 1}
    while levels[-1] != [0]:
        lower = {}
        for face in levels[-1]:
            candidates = {face & support for support in supports} - {face}
            candidates.add(0)
            maximal = []
            for part in sorted(
                candidates, key=lambda v: bin(v).count("1"), reverse=True
            ):
                if not any(part & larger == part for larger in maximal):
                    maximal.append(part)
                    lower[part] = lower.get(part, 0) + chains[face]
        levels.append(sorted(lower))
        chains = lower
    ranks = tuple(map(len, reversed(levels)))
    assert sum((-1) ** k * v for k, v in enumerate(ranks)) == 0
    assert all(v >= comb(len(ranks) - 1, k) for k, v in enumerate(ranks))
    return ranks, chains[0]


def support(points, predicate):
    return sum(1 << i for i, p in enumerate(points) if predicate(p))


def orientations(points):
    """Return side/plane masks for the planes through triples of integer points in 3D."""
    out = set()
    for a, b, c in combinations(points, 3):
        u = [bi - ai for ai, bi in zip(a, b)]
        v = [ci - ai for ai, ci in zip(a, c)]
        normal = (
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        )
        if not any(normal):
            continue
        heights = [
            sum(t * (pi - ai) for t, pi, ai in zip(normal, p, a)) for p in points
        ]
        masks = [
            sum(1 << i for i, h in enumerate(heights) if h * sign > 0)
            for sign in (1, -1)
        ]
        on = ((1 << len(points)) - 1) ^ (masks[0] | masks[1])
        out.add((on, min(masks), max(masks)))
    return out


def hull3(points):
    planes = orientations(points)
    return lattice(len(points), (on for on, a, b in planes if not a or not b))


def det(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum(
        (-1) ** i * v * det([row[:i] + row[i + 1 :] for row in matrix[1:]])
        for i, v in enumerate(matrix[0])
        if v
    )


def radial_facets(vectors, heights):
    """Supports of facets of conv(+-v_i/h_i), by Cramer's rule in the polar."""
    d = len(vectors[0])
    facets = set()
    for basis in combinations(range(len(vectors)), d):
        rows = [vectors[i] for i in basis]
        denominator = det(rows)
        if not denominator:
            continue
        for signs in product((-1, 1), repeat=d):
            rhs = [heights[i] * s for i, s in zip(basis, signs)]
            numerator = [
                det([row[:j] + [r] + row[j + 1 :] for row, r in zip(rows, rhs)])
                for j in range(d)
            ]
            values = [sum(a * b for a, b in zip(numerator, v)) for v in vectors]
            if all(abs(v) <= abs(denominator) * h for v, h in zip(values, heights)):
                facets.add(
                    frozenset(
                        (i, sign)
                        for i, (v, h) in enumerate(zip(values, heights))
                        for sign in (-1, 1)
                        if v == sign * denominator * h
                    )
                )
    return facets


def radial_examples():
    basis = [[2 * int(i == j) for i in range(4)] for j in range(4)]
    results = {}
    for extras in ([[1, 1, 1, 1]], [[1, 1, 1, 1], [1, 1, -1, -1]]):
        vectors = basis + extras
        original = radial_facets(vectors, [1] * len(vectors))
        refined = radial_facets(vectors, [100000 + 3**i for i in range(len(vectors))])
        assert all(len(f) == 4 and any(f <= h for h in original) for f in refined)
        faces = {frozenset(product(range(len(vectors)), (-1, 1)))}
        for f in original:
            faces.update({a & f for a in faces})
        simplex_faces = {frozenset()}
        for face in faces:
            subsets = [
                frozenset(t)
                for j in range(len(face) + 1)
                for t in combinations(face, j)
            ]
            if all(s in faces for s in subsets):
                simplex_faces.add(face)
        new_faces = {
            frozenset(s) for f in refined for j in range(5) for s in combinations(f, j)
        }
        for s in new_faces:
            assert any(g <= s and len(s - g) <= len(extras) for g in simplex_faces)
        results[str(len(extras))] = [len(faces) - 1, len(new_faces)]
    assert results == {"1": [93, 109], "2": [97, 137]}, results
    return results


def transportation_blocks():
    """Count the product face obtained by pairing a permutation's support components."""
    m = 4
    permutations4 = list(permutations(range(m)))
    vertex = tuple(range(m))
    # Each supported row-column edge of the permutation is a component.
    assert len({(i, vertex[i]) for i in range(m)}) == m
    face = [p for p in permutations4 if all(i // 2 == p[i] // 2 for i in range(m))]
    supports = [
        support(face, lambda p: p[i] != j) for i, j in product(range(m), repeat=2)
    ]
    ranks, flags = lattice(len(face), supports)
    assert ranks == (1, 4, 4, 1) and flags == 8
    assert m * m - m == (m - 1) ** 2 + (m - 1)
    return {"components": m, "paired_face_rank_sizes": ranks}


def mixed_product_and_join():
    vertices = list(product(range(3), repeat=2))
    primal = [
        support(vertices, lambda p: p[i] != j) for i in range(2) for j in range(3)
    ]
    dual = [
        sum(1 << j for j, facet in enumerate(primal) if facet >> i & 1)
        for i in range(9)
    ]
    pairs = list(product(range(9), range(6)))
    cart = [support(pairs, lambda p: f >> p[0] & 1) for f in primal]
    cart += [support(pairs, lambda p: f >> p[1] & 1) for f in dual]
    ranks, flags = lattice(len(pairs), cart)
    assert sum(ranks) - 1 == 7**4 and flags == factorial(8) * 3**4
    join = [f | (63 << 9) for f in primal] + [511 | (f << 9) for f in dual]
    ranks, flags = lattice(15, join)
    assert sum(ranks) == 50**2 and flags * 25 == factorial(10) * 81
    return {"product_faces": 7**4, "join_faces": 50**2 - 1}


def examples():
    counts_by_type = {}

    def measure(label, ranks, flags):
        counts_by_type[label] = [len(ranks) - 2, sum(ranks) - 1, flags]

    for m in (3, 4):
        vertices = list(permutations(range(m)))
        facets = [
            support(vertices, lambda p: p[i] != j)
            for i, j in product(range(m), repeat=2)
        ]
        ranks, flags = lattice(len(vertices), facets)
        assert len(ranks) - 2 == (m - 1) ** 2
        measure(f"Birkhoff B{m}", ranks, flags)

    # A 2 by 5 transportation polytope, modeled by the first row.
    caps, mass = (2, 2, 3, 3, 4), 6
    points = [
        p
        for p in product(*(range(c + 1) for c in caps))
        if sum(p) == mass and sum(x not in (0, c) for x, c in zip(p, caps)) <= 1
    ]
    facets = [
        support(points, lambda p: p[i] == bound)
        for i in range(len(caps))
        for bound in (0, caps[i])
    ]
    measure("degenerate transportation", *lattice(len(points), facets))

    for name, n, order, antichain in [
        ("fence order polytope", 5, [(0, 1), (2, 1), (2, 3), (4, 3)], {0, 2, 4}),
        (
            "ordinal sum of 3-antichains",
            6,
            list(product(range(3), range(3, 6))),
            {0, 1, 2},
        ),
    ]:
        points = [
            p
            for p in product(range(2), repeat=n)
            if all(p[i] <= p[j] for i, j in order)
        ]
        facets = [
            support(points, lambda p: p[i] == v) for i in range(n) for v in (0, 1)
        ]
        facets += [support(points, lambda p: p[i] == p[j]) for i, j in order]
        ranks, flags = lattice(len(points), facets)
        assert flags <= factorial(n + 1) * comb(2 * (n + 1), n + 1)
        measure(name, ranks, flags)
        free_vertices = [
            i
            for i, p in enumerate(points)
            if all(p[j] == 1 for j in range(n) if j not in antichain)
        ]
        restricted = [
            sum(1 << j for j, i in enumerate(free_vertices) if face >> i & 1)
            for face in facets
        ]
        cube, cube_flags = lattice(len(free_vertices), restricted)
        width = len(antichain)
        assert sum(cube) - 1 == 3**width and cube_flags == 2**width * factorial(width)

    for m, k in ((6, 2), (6, 3), (8, 3)):
        vertices = list(combinations(range(m), k))
        facets = [
            support(vertices, lambda p: (i in p) == bit)
            for i in range(m)
            for bit in (0, 1)
        ]
        ranks, flags = lattice(len(vertices), facets)
        assert flags == factorial(m) * comb(m - 2, k - 1)
        measure(f"hypersimplex ({m},{k})", ranks, flags)

    pentagon = [(0, 0), (2, 0), (3, 1), (1, 3), (0, 2)]
    triangle = [(0, 0), (1, 0), (0, 2)]
    image = sorted({(a, b + c, d) for a, b in pentagon for c, d in triangle})
    measure("projected pentagon x triangle", *hull3(image))
    cube = list(product((0, 2), repeat=3))
    mixed = [p for p in cube if p != (0, 0, 0)] + [
        (1, 1, 3),
        (1, 0, 0),
        (0, 1, 0),
        (0, 0, 1),
    ]
    measure("stacked cube then truncated corner", *hull3(mixed))

    # All full-dimensional subsets of the three-cube, without symmetry reduction.
    cube = list(product(range(2), repeat=3))
    planes = orientations(cube)
    counts = set()
    total = 0
    for mask in range(1, 1 << len(cube)):
        if bin(mask).count("1") < 4 or any(mask & on == mask for on, _, _ in planes):
            continue
        facets = {on & mask for on, a, b in planes if not (a & mask and b & mask)}
        index = [i for i in range(len(cube)) if mask >> i & 1]
        relabeled = [
            sum(1 << j for j, i in enumerate(index) if f >> i & 1) for f in facets
        ]
        ranks, flags = lattice(len(index), relabeled)
        assert flags == 4 * ranks[2]
        total += 1
        counts.add((sum(ranks) - 1, flags))
    assert total == 151
    assert counts == {(15, 24), (19, 32), (21, 36), (25, 44), (27, 48)}
    vertices = [p for p in product(range(2), repeat=4) if 1 <= sum(p) <= 3]
    facets = [support(vertices, lambda p: p[i] == b) for i in range(4) for b in (0, 1)]
    facets += [support(vertices, lambda p: sum(p) == j) for j in (1, 3)]
    ranks, flags = lattice(len(vertices), facets)
    assert sum(ranks) - 1 == 93
    measure("four-cube minus two opposite vertices", ranks, flags)
    expected = {
        "Birkhoff B3": [4, 49, 216],
        "Birkhoff B4": [9, 7443, 37656576],
        "degenerate transportation": [4, 115, 564],
        "fence order polytope": [5, 139, 1984],
        "ordinal sum of 3-antichains": [6, 463, 24192],
        "hypersimplex (6,2)": [5, 213, 2880],
        "hypersimplex (6,3)": [5, 303, 4320],
        "hypersimplex (8,3)": [7, 2607, 604800],
        "projected pentagon x triangle": [3, 37, 68],
        "stacked cube then truncated corner": [3, 41, 76],
        "four-cube minus two opposite vertices": [4, 93, 8 * 48 + 2 * 24],
    }
    assert counts_by_type == expected, counts_by_type
    return {
        "families_dimension_faces_flags": counts_by_type,
        "cube_subsets": total,
        "cube_subset_face_flag_counts": sorted(counts),
    }


SECTION_COLUMNS = {
    "coordinate cube": [(1, 0), (0, 1)] + [(0, 0)] * 6,
    "two octahedra": [(1, 0)] * 4 + [(0, 1)] * 4,
    "one imposed balance": [
        (1, 0),
        (0, 1),
        (1, 1),
        (1, 2),
        (2, -1),
        (-1, 3),
        (-3, -1),
        (-1, -5),
    ],
    "two block balances": [
        (1, 0),
        (0, 1),
        (2, 3),
        (-3, -4),
        (2, -1),
        (-1, 3),
        (4, 1),
        (-5, -3),
    ],
    "prism over a bipyramid": [
        (1, 0, 0),
        (-1, 0, 0),
        (0, 1, 0),
        (0, -1, 0),
        (0, 0, 1),
        (0, 0, -1),
        (-1, -1, -1),
        (1, 1, 1),
        (0, 0, 0),
    ],
    "three balanced triples": [
        (1, 0, 0),
        (0, 1, 0),
        (-1, -1, 0),
        (0, 0, 1),
        (1, 1, 1),
        (-1, -1, -2),
        (1, 0, 1),
        (0, 2, -1),
        (-1, -2, 0),
    ],
    "nine root directions": [
        (1, 0, 0),
        (0, 1, 0),
        (0, 0, 1),
        (1, 1, 0),
        (1, -1, 0),
        (1, 0, 1),
        (1, 0, -1),
        (0, 1, 1),
        (0, 1, -1),
    ],
    "two planes with five directions each": [
        (1, 0, -1),
        (2, 0, -1),
        (2, 0, 1),
        (1, 0, 1),
        (0, 1, -1),
        (0, 2, -1),
        (0, 2, 1),
        (0, 1, 1),
        (0, 0, 4),
    ],
    "truncated cube times cube": [(0, 0, 0)] * 3
    + [(7, 0, 0), (0, 7, 0), (0, 0, 7), (-4, 2, -2), (2, -4, -2), (2, 2, 4)],
    "equal transverse coefficients": [
        (1, 0, 0),
        (0, 1, 0),
        (-1, -1, 0),
        (0, 0, 1),
        (1, 0, 1),
        (0, 1, 1),
        (1, 1, 1),
        (-1, 1, 2),
        (2, 1, -1),
    ],
    "unequal transverse coefficients": [
        (1, 0, 0),
        (0, 1, 0),
        (-2, -1, 0),
        (0, 0, 1),
        (1, 0, 1),
        (0, 1, 1),
        (1, 1, 1),
        (-1, 1, 2),
        (2, 1, -1),
    ],
}


def verify():
    expected = [
        [64, 192, 240, 160, 60, 12],
        [36, 144, 240, 204, 88, 16],
        [128, 422, 536, 330, 104, 16],
        [146, 476, 594, 356, 108, 16],
        [36, 146, 240, 200, 88, 18],
        [96, 384, 570, 390, 126, 18],
        [196, 696, 894, 520, 144, 18],
        [94, 344, 488, 336, 116, 18],
        [160, 480, 576, 352, 114, 18],
        [132, 496, 684, 432, 130, 18],
        [186, 634, 806, 476, 136, 18],
    ]
    sections = {}
    assert len(SECTION_COLUMNS) == len(expected)
    for (label, columns), row in zip(SECTION_COLUMNS.items(), expected):
        counts = face_vector(columns)
        assert counts == row + [1], (label, counts)
        assert sum(counts) == face_total_by_vertices(columns)
        sections[label] = {"f": row, "s": sum(counts)}
    # Count the base polygon independently by intersecting each two supporting lines.
    normals = [(2, 0, 4), (0, 2, 4), (2, -2, 4), (4, -2, 7), (-2, 4, 7), (2, 2, 7)]
    lines = [(sign * a, sign * b, c) for a, b, c in normals for sign in (-1, 1)]
    corners = set()
    for (a, b, c), (e, f, g) in combinations(lines, 2):
        den = a * f - b * e
        if not den:
            continue
        u, v = c * f - b * g, a * g - e * c
        if den < 0:
            den, u, v = -den, -u, -v
        if all(i * u + j * v <= h * den for i, j, h in lines):
            common = gcd(gcd(u, v), den)
            corners.add((u // common, v // common, den // common))
    base_faces = 27 * (2 * len(corners) + 1)
    assert sections["truncated cube times cube"]["s"] == 1701 < 3 * base_faces == 2025
    result = examples()
    result.update(
        sections=sections,
        base_faces=base_faces,
        radial=radial_examples(),
        transportation_component_face=transportation_blocks(),
        triangle_products=mixed_product_and_join(),
    )
    return result


if __name__ == "__main__":
    verify()
    print("Polytope families passed.")
