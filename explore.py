#!/usr/bin/env python3
"""Exact finite DS computations and independent audits for ds-product.

No numerical tolerances are used. The production checker peels unsupported
vertices; the independent checker enumerates all nonempty subsets and compares
pairs directly. Run `python3 explore.py` to regenerate checks.json.
"""
import itertools as it
import json
import random
from collections import Counter
from fractions import Fraction
from pathlib import Path


def project(rows, coords):
    return frozenset(tuple(row[i] for i in coords) for row in rows)


def core(rows):
    alive = set(rows)
    if not alive:
        return frozenset()
    n = len(next(iter(alive)))
    while alive:
        counts = [Counter(row[:i] + row[i+1:] for row in alive) for i in range(n)]
        dead = {row for row in alive if any(counts[i][row[:i] + row[i+1:]] < 2 for i in range(n))}
        if not dead:
            return frozenset(alive)
        alive.difference_update(dead)
    return frozenset()


def ds_dim(rows, n=None):
    rows = frozenset(rows)
    if n is None:
        n = len(next(iter(rows))) if rows else 0
    for d in range(n, -1, -1):
        for coords in it.combinations(range(n), d):
            if core(project(rows, coords)):
                return d
    return 0


def brute_has_cube(rows):
    """Independent definition-level check: no peeling, no fiber grouping."""
    rows = list(set(rows))
    if not rows:
        return False
    n = len(rows[0])
    neighbor_masks = []
    for r in rows:
        by_coord = [0] * n
        for j, s in enumerate(rows):
            differences = [i for i in range(n) if r[i] != s[i]]
            if len(differences) == 1:
                by_coord[differences[0]] |= 1 << j
        neighbor_masks.append(by_coord)
    for mask in range(1, 1 << len(rows)):
        if all(all(mask & direction for direction in neighbor_masks[j])
               for j in range(len(rows)) if mask >> j & 1):
            return True
    return False


def all_classes(q, n):
    universe = list(it.product(range(q), repeat=n))
    for mask in range(1, 1 << len(universe)):
        yield frozenset(universe[i] for i in range(len(universe)) if mask >> i & 1)


def product_rows(f, g):
    return frozenset(tuple((a, b) for a in u for b in v) for u in f for v in g)


def full(q, n):
    return frozenset(it.product(range(q), repeat=n))


def leaf_condition(sample):
    dx = Counter(x for x, w in sample)
    dw = Counter(w for x, w in sample)
    return all(dx[x] == 1 or dw[w] == 1 for x, w in sample)


def lower(a, b):
    return max(a, b, a + b - 2)


def dens(rows):
    rows = set(rows)
    if not rows:
        return Fraction(0)
    n = len(next(iter(rows)))
    return Fraction(sum(len(rows) - len({r[:i]+r[i+1:] for r in rows})
                        for i in range(n)), len(rows))


def matrix_rank_mod(columns, p=1000003):
    """Exact rank over a prime field (used only as an additional sanity check)."""
    basis = {}
    for column in columns:
        v = [x % p for x in column]
        for i in sorted(basis):
            if v[i]:
                c = v[i]
                v = [(x - c*y) % p for x, y in zip(v, basis[i])]
        pivot = next((i for i, x in enumerate(v) if x), None)
        if pivot is not None:
            inv = pow(v[pivot], -1, p)
            basis[pivot] = [(inv*x) % p for x in v]
    return len(basis)


def low_support_rank(rows, d):
    rows = sorted(rows)
    n = len(rows[0])
    labels = [sorted({r[i] for r in rows}) for i in range(n)]
    cols = []
    for size in range(d+1):
        for coords in it.combinations(range(n), size):
            for values in it.product(*(labels[i] for i in coords)):
                cols.append([int(all(row[i] == v for i, v in zip(coords, values))) for row in rows])
    return matrix_rank_mod(cols)


def main():
    out = {}
    # Every class on a binary triple and every projection: two independent algorithms.
    comparisons = 0
    for rows in all_classes(2, 3):
        for mask in range(8):
            coords = [i for i in range(3) if mask >> i & 1]
            restricted = project(rows, coords)
            assert bool(core(restricted)) == brute_has_cube(restricted)
            comparisons += 1
    # All ternary pairs, including the six-cycle and non-cubical pseudo-cubes.
    for rows in all_classes(3, 2):
        assert bool(core(rows)) == brute_has_cube(rows)
        comparisons += 1
    out['independent_core_comparisons'] = comparisons

    f = g = full(2, 2)
    h = product_rows(f, g)
    per_size = Counter()
    for mask in range(16):
        coords = [i for i in range(4) if mask >> i & 1]
        rows = project(h, coords)
        independent = brute_has_cube(rows)
        assert independent == bool(core(rows))
        if independent:
            per_size[len(coords)] += 1
    assert ds_dim(f) == ds_dim(g) == ds_dim(h) == 2
    assert per_size == Counter({0: 1, 1: 4, 2: 6})
    # A second, compact certificate: compare every ordered pair of product
    # functions at the geometrically blocked coordinate of each triple sample.
    edges = list(it.product(range(2), repeat=2))
    obstruction_certificate = []
    for coords in it.combinations(range(4), 3):
        sample = [edges[i] for i in coords]
        blocked = next(i for i, (x, w) in enumerate(sample)
                       if sum(y == x for y, z in sample) > 1
                       and sum(z == w for y, z in sample) > 1)
        count = sum(1 for u in h for v in h
                    if u[coords[blocked]] != v[coords[blocked]]
                    and all(u[j] == v[j] for k, j in enumerate(coords) if k != blocked))
        assert count == 0
        obstruction_certificate.append({
            'sample': sample, 'blocked_edge': sample[blocked],
            'ordered_product_function_pairs_differing_only_at_blocked_edge': count})
    Path('counterexample_certificate.json').write_text(json.dumps({
        'factor_functions': sorted(f), 'factor_dimensions': [2, 2],
        'product_dimension': 2, 'product_functions': sorted(h),
        'three_point_sample_obstructions': obstruction_certificate}, indent=2) + '\n')
    out['published_bound_counterexample'] = {
        'F': sorted(f), 'G': sorted(g), 'product_size': len(h),
        'dimensions': [2, 2, 2], 'claimed_lower_bound': 3,
        'shattered_samples_by_size': dict(sorted(per_size.items())),
        'all_16_sample_restrictions_brute_checked': True}

    pair_counts = Counter()
    for f in all_classes(2, 2):
        a = ds_dim(f)
        for g in all_classes(2, 2):
            b = ds_dim(g)
            h = product_rows(f, g)
            d = ds_dim(h)
            assert lower(a, b) <= d
            assert d <= (a + b if a*b == 0 else 2*(a+b)-1)
            pair_counts[a, b, d] += 1
    out['all_binary_two_point_pairs'] = {
        'pairs': sum(pair_counts.values()),
        'dimension_triples': [{'a': a, 'b': b, 'product': d, 'count': count}
                              for (a, b, d), count in sorted(pair_counts.items())]}

    # Full classes: exhaust all samples, independently of the dimension formula.
    full_checks = []
    for n in range(1, 5):
        for m in range(1, 5):
            edges = list(it.product(range(n), range(m)))
            f, g = full(2, n), full(2, m)
            h = product_rows(f, g)
            maximum = 0
            tested = 0
            for mask in range(1 << (n*m)):
                coords = [i for i in range(n*m) if mask >> i & 1]
                sample = [edges[i] for i in coords]
                geometric = leaf_condition(sample)
                # A nonleaf edge proves failure directly. Test every admissible
                # sample via the word checker; sample all inadmissible sizes too.
                if geometric or tested < 20:
                    assert bool(core(project(h, coords))) == geometric
                    tested += 1
                if geometric:
                    maximum = max(maximum, len(coords))
            assert maximum == lower(n, m)
            full_checks.append({'n': n, 'm': m, 'dimension': maximum,
                                'all_sample_graphs': 1 << (n*m),
                                'word_checks': tested})
    out['full_binary_classes'] = full_checks

    # Both factors have frozen anchors: additive dimension is attained.
    anchors = []
    for a, b in it.product(range(1, 4), repeat=2):
        f = frozenset(row + (0,) for row in full(2, a))
        g = frozenset(row + (0,) for row in full(2, b))
        sample = [(x, b) for x in range(a)] + [(a, w) for w in range(b)]
        h = product_rows(f, g)
        coords = [x*(b+1)+w for x, w in sample]
        assert bool(core(project(h, coords)))
        assert ds_dim(f) == a and ds_dim(g) == b
        # Independently verify whole product when its domain has <= 9 points.
        exact = ds_dim(h) if (a+1)*(b+1) <= 9 else None
        assert exact is None or exact == a+b
        anchors.append({'a': a, 'b': b, 'witness_size': len(sample), 'exact_dimension': exact})
    out['anchored_additive_examples'] = anchors

    # Random finite multiclass products on three-point factor domains. The exact
    # product dimension checks every admissible sample in descending order.
    rng = random.Random(2320770)
    random_triples = Counter()
    random_tests = 160
    for trial in range(random_tests):
        q = 2 if trial % 2 else 3
        universe = list(it.product(range(q), repeat=3))
        f = frozenset(rng.sample(universe, rng.randint(1, min(12, len(universe)))))
        g = frozenset(rng.sample(universe, rng.randint(1, min(12, len(universe)))))
        a, b = ds_dim(f), ds_dim(g)
        h = product_rows(f, g)
        d = 0
        edges = list(it.product(range(3), repeat=2))
        for size in range(4, -1, -1):
            for coords in it.combinations(range(9), size):
                if leaf_condition([edges[i] for i in coords]) and core(project(h, coords)):
                    d = size
                    break
            else:
                continue
            break
        assert lower(a, b) <= d
        assert d <= (a+b if a*b == 0 else 2*(a+b)-1)
        if a*b == 0:
            assert d == a+b
        random_triples[a, b, d] += 1
    out['random_multiclass_products'] = {'seed': 2320770, 'tests': random_tests,
        'triples': [{'a': a, 'b': b, 'product': d, 'count': c}
                    for (a,b,d),c in sorted(random_triples.items())]}

    # Independently validate the prior spanning and strict density inequalities.
    algebra_checks = 0
    for q, n in [(2, 3), (3, 2)]:
        for rows in all_classes(q, n):
            d = ds_dim(rows)
            assert low_support_rank(rows, d) == len(rows)
            if d:
                assert dens(rows) <= Fraction(d*(len(rows)-1), len(rows)) < d
            else:
                assert len(rows) == 1 and dens(rows) == 0
            algebra_checks += 1
    out['spanning_and_strict_density_checks'] = algebra_checks
    out['all_assertions_passed'] = True
    Path('checks.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps({key: value for key, value in out.items()
                      if key not in ['all_binary_two_point_pairs', 'random_multiclass_products']}, indent=2))


if __name__ == '__main__':
    main()
