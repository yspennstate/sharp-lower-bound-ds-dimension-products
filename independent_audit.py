#!/usr/bin/env python3
"""Independent hostile DS audit. Standard library only; never imports ds-product.

Run: python3 -u independent_audit.py > independent_audit.txt

An i-neighbor differs at exactly coordinate i. A witness is a finite,
nonempty subset in which EVERY vertex has a neighbor in EVERY direction.
The exact solver builds adjacency by pairwise Hamming comparison, then
solves the subset implications by an asynchronous queue of forced exclusions.
No product incidence lemma or conjectured dimension bound prunes this solver.
For small restrictions a second solver enumerates all vertex subsets and
tests the quantifiers literally, with no adjacency table or exclusions.
"""
import hashlib
import itertools as it
import json
import random
import sys
from collections import Counter, deque
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

SLUG = 'ds_product_independent_audit'
SEED = 20261201770232
STATS = Counter()


def canonical(rows):
    return tuple(sorted(set(rows)))


def restriction(rows, coordinates):
    return canonical(tuple(r[i] for i in coordinates) for r in rows)


def literal_witness(rows, rank=1):
    """The quantifier definition itself; no fiber, graph, or cube assumption."""
    if not rows:
        return False
    n = len(rows[0])
    return all(all(sum(s[i] != r[i] and
                           all(s[j] == r[j] for j in range(n) if j != i)
                           for s in rows) >= rank
                       for i in range(n)) for r in rows)


def literal_subset_oracle(rows, rank=1, census=False):
    """Visit every nonempty candidate if census=True, otherwise stop at a witness."""
    rows = canonical(rows)
    found = False
    for size in range(1, len(rows) + 1):
        for sub in it.combinations(rows, size):
            STATS['literal_candidate_subsets'] += 1
            if literal_witness(sub, rank):
                found = True
                if not census:
                    return True
    return found


@lru_cache(maxsize=50000)
def exact_witness(rows, rank=1):
    """Return greatest feasible vertex subset, or empty tuple.

    If a vertex has fewer than rank currently available i-neighbors, no
    feasible subset of the available vertices can contain it. Removing it
    is forced. At termination all remaining constraints hold. This proves
    both soundness and completeness, independently of any product theorem.
    """
    STATS['exact_restriction_solves'] += 1
    if not rows:
        return ()
    count, width = len(rows), len(rows[0])
    adjacent = [[[] for _ in range(width)] for _ in rows]
    for u in range(count):
        for v in range(u):
            direction = -1
            for i in range(width):
                if rows[u][i] != rows[v][i]:
                    if direction >= 0:
                        direction = -2
                        break
                    direction = i
            if direction >= 0:
                adjacent[u][direction].append(v)
                adjacent[v][direction].append(u)
    degrees = [[len(js) for js in by_direction] for by_direction in adjacent]
    available = [True] * count
    queued = [any(k < rank for k in ds) for ds in degrees]
    queue = deque(u for u in range(count) if queued[u])
    while queue:
        u = queue.popleft()
        available[u] = False
        for i, js in enumerate(adjacent[u]):
            for v in js:
                if available[v]:
                    degrees[v][i] -= 1
                    if degrees[v][i] < rank and not queued[v]:
                        queued[v] = True
                        queue.append(v)
    answer = tuple(r for r, yes in zip(rows, available) if yes)
    if answer:
        assert literal_witness(answer, rank), ('invalid witness', rows, answer)
    return answer


def sample_results(rows, rank=1):
    """Check ALL coordinate subsets, even after dimension is known."""
    rows = canonical(rows)
    assert rows
    width = len(rows[0])
    answer = {}
    for size in range(width + 1):
        for coordinates in it.combinations(range(width), size):
            answer[coordinates] = bool(exact_witness(restriction(rows, coordinates), rank))
            STATS['coordinate_samples_checked'] += 1
    return answer


@lru_cache(maxsize=25000)
def dimension(rows):
    outcomes = sample_results(rows)
    return max(len(c) for c, yes in outcomes.items() if yes)


def full(q, n):
    return tuple(it.product(range(q), repeat=n))


def all_classes(q, n, max_size=None):
    universe = full(q, n)
    for size in range(1, (max_size or len(universe)) + 1):
        yield from it.combinations(universe, size)


def vc_dimension(rows):
    width = len(rows[0])
    return max(size for size in range(width + 1)
               if any(len(restriction(rows, c)) == 2 ** size
                      for c in it.combinations(range(width), size)))


def natarajan_dimension(rows):
    width = len(rows[0])
    for size in range(width, -1, -1):
        for coordinates in it.combinations(range(width), size):
            r = set(restriction(rows, coordinates))
            choices = [tuple(it.combinations(sorted({v[i] for v in r}), 2))
                       for i in range(size)]
            for pairs in it.product(*choices):
                if all(v in r for v in it.product(*pairs)):
                    return size
    return 0


def product_class(f, g):
    """Evaluate actual paired labels on the entire Cartesian domain."""
    edges = tuple(it.product(range(len(f[0])), range(len(g[0]))))
    return canonical(tuple((u[x], v[w]) for x, w in edges) for u in f for v in g), edges


def leaf_property(sample):
    left, right = Counter(x for x, w in sample), Counter(w for x, w in sample)
    return all(left[x] == 1 or right[w] == 1 for x, w in sample)


def envelope(a, b):
    return max(a, b, a + b - 2)


def report(label, data):
    print(label + ': ' + json.dumps(data, sort_keys=True), flush=True)


def compare_oracles():
    counts = {}
    # Thousands of classes with literal exhaustive witness search.
    for q, n, limit in [(2, 3, None), (3, 2, None), (4, 2, 5)]:
        total = 0
        for rows in all_classes(q, n, limit):
            for size in range(n + 1):
                for c in it.combinations(range(n), size):
                    r = restriction(rows, c)
                    assert bool(exact_witness(r)) == literal_subset_oracle(r), (q, rows, c)
                    STATS['oracle_comparisons'] += 1
            total += 1
        counts[str((q, n, limit))] = total
    # Rank is the number of alternatives per direction, not the sample dimension.
    for q in (2, 3, 4):
        for rows in all_classes(q, 1):
            for k in range(1, q + 1):
                assert bool(exact_witness(rows, k)) == literal_subset_oracle(rows, k)
                STATS['rank_oracle_comparisons'] += 1
    report('literal_oracle_classes', counts)


def factor_survey(rng):
    counts = {}
    # Binary quadruples: all classes with <=4 words, plus seeded dense classes.
    binary = set(all_classes(2, 4, 4))
    universe = full(2, 4)
    while len(binary) < 4000:
        binary.add(canonical(rng.sample(universe, rng.randint(1, len(universe)))))
    for rows in sorted(binary):
        d = dimension(rows)
        assert d == vc_dimension(rows) == natarajan_dimension(rows), rows
    counts['binary_4_points'] = len(binary)
    # Complete quaternary two-point space, not just relabeled binary classes.
    quaternary_hist = Counter()
    for rows in all_classes(4, 2):
        d = dimension(rows)
        quaternary_hist[d] += 1
        assert d >= natarajan_dimension(rows)
        assert (d == 0) == (len(rows) == 1)
    counts['quaternary_2_points'] = sum(quaternary_hist.values())
    for q in (3, 4):
        universe = full(q, 3)
        classes = set()
        while len(classes) < 2500:
            classes.add(canonical(rng.sample(universe, rng.randint(1, min(24, len(universe))))))
        hist = Counter()
        for rows in sorted(classes):
            d = dimension(rows)
            hist[d] += 1
            assert d >= natarajan_dimension(rows)
            # Any slice of any actual witness retains all unfixed directions.
            witness = exact_witness(rows)
            if witness:
                for i in range(3):
                    for label in {r[i] for r in witness}:
                        sliced = canonical(r[:i] + r[i+1:] for r in witness if r[i] == label)
                        assert literal_witness(sliced)
                        STATS['witness_slices_checked'] += 1
        counts[str(q) + '_ary_3_points'] = {'classes': len(classes), 'dimensions': dict(hist)}
    six = canonical([(0, 0), (0, 1), (1, 1), (1, 2), (2, 2), (2, 0)])
    eight = canonical([(i, j) for i in range(4) for j in (i, (i+1) % 4)])
    assert dimension(six) == dimension(eight) == 2
    assert natarajan_dimension(six) == natarajan_dimension(eight) == 1
    # A witness strictly inside the class: the added vertex has no first neighbor.
    with_tail = canonical(six + ((0, 3),))
    assert not literal_witness(with_tail) and exact_witness(with_tail) == six
    repeated = restriction(full(4, 2), (0, 0, 1))
    assert not exact_witness(repeated)
    report('factor_survey', counts)
    report('quaternary_complete_dimension_histogram', dict(quaternary_hist))
    report('DS_not_Natarajan_controls', {'six_cycle': [2, 1], 'eight_cycle': [2, 1],
                                         'proper_subset_witness': True, 'repeats_rejected': True})


def counterexample():
    f = full(2, 2)
    h, edges = product_class(f, f)
    outcomes = sample_results(h)
    histogram, witness_census = Counter(), 0
    for c, yes in outcomes.items():
        r = restriction(h, c)
        assert literal_subset_oracle(r, census=True) == yes
        witness_census += (1 << len(r)) - 1
        if yes:
            histogram[len(c)] += 1
        if len(c) == 3:
            sample = [edges[i] for i in c]
            for j, edge in enumerate(sample):
                if not leaf_property(sample):
                    x, w = edge
                    if sum(a == x for a, b in sample) > 1 and sum(b == w for a, b in sample) > 1:
                        pairs = sum(u[j] != v[j] and all(u[k] == v[k] for k in range(3) if k != j)
                                    for u in r for v in r)
                        assert pairs == 0
                        report('blocked_triple', {'sample': sample, 'blocked': edge, 'neighbor_pairs': pairs})
    assert histogram == {0: 1, 1: 4, 2: 6}
    assert dimension(f) == dimension(h) == 2
    report('counterexample', {'factor_dimensions': [2, 2], 'product_dimension': 2,
                              'product_functions': len(h), 'samples': len(outcomes),
                              'all_candidate_witness_subsets_visited': witness_census,
                              'shattered_by_size': dict(histogram)})


def product_survey(rng):
    summaries = {}
    all_binary_pairs = list(it.product(tuple(all_classes(2, 2)), repeat=2))
    for q in (2, 3, 4):
        # Distinct ordered factor pairs. Binary triples and multiclass pairs.
        n = 3 if q == 2 else 2
        universe = full(q, n)
        pairs = set()
        while len(pairs) < 2200:
            f = canonical(rng.sample(universe, rng.randint(1, min(10, len(universe)))))
            g = canonical(rng.sample(universe, rng.randint(1, min(10, len(universe)))))
            pairs.add((f, g))
        if q == 2:
            pairs.update(all_binary_pairs)
        histogram = Counter()
        failed_published, zero_cases, samples = 0, 0, 0
        for f, g in sorted(pairs):
            a, b = dimension(f), dimension(g)
            h, edges = product_class(f, g)
            outcomes = sample_results(h)
            d = max(len(c) for c, yes in outcomes.items() if yes)
            assert d >= envelope(a, b), (q, f, g, a, b, d)
            assert d <= (2*(a+b)-1 if a+b else 0), (q, f, g, a, b, d)
            if not a or not b:
                zero_cases += 1
                assert d == a+b
            failed_published += int(a > 0 and b > 0 and d < a+b-1)
            for c, yes in outcomes.items():
                sample = [edges[i] for i in c]
                # This geometric assertion is checked AFTER the direct DS answer.
                assert not yes or leaf_property(sample)
                if len(f) * len(g) <= 6:
                    assert yes == literal_subset_oracle(restriction(h, c))
                    STATS['product_literal_oracle_comparisons'] += 1
                samples += 1
            histogram[a, b, d] += 1
        summaries[str(q)] = {'distinct_ordered_pairs': len(pairs), 'all_domain_samples': samples,
                             'zero_factor_cases': zero_cases, 'published_bound_violations': failed_published,
                             'dimension_triples': [[*k, v] for k, v in sorted(histogram.items())]}
        report('products_q' + str(q), summaries[str(q)])
    # Further mixed and larger-domain multiclass examples (every 3x3 sample).
    triples = Counter()
    for trial in range(240):
        q, r = ((3, 3), (4, 4), (3, 4), (2, 4))[trial % 4]
        f = canonical(rng.sample(full(q, 3), rng.randint(1, min(14, q**3))))
        g = canonical(rng.sample(full(r, 3), rng.randint(1, min(14, r**3))))
        a, b = dimension(f), dimension(g)
        h, edges = product_class(f, g)
        outcomes = sample_results(h)
        d = max(len(c) for c, yes in outcomes.items() if yes)
        assert envelope(a, b) <= d <= (2*(a+b)-1 if a+b else 0)
        if a*b == 0:
            assert d == a+b
        for c, yes in outcomes.items():
            assert not yes or leaf_property([edges[i] for i in c])
        triples[a, b, d] += 1
    report('mixed_and_larger_multiclass_products', {'pairs': 240, 'samples': 240*512,
                                                    'triples': [[*k, v] for k, v in sorted(triples.items())]})


def full_and_anchored():
    results = []
    cases = [(2, 2, n, m) for n in range(1, 5) for m in range(1, 5) if n*m <= 12]
    cases += [(3, 3, 2, 2), (4, 4, 2, 2), (3, 4, 2, 3), (4, 3, 3, 2)]
    for q, r, n, m in cases:
        h, edges = product_class(full(q, n), full(r, m))
        outcomes = sample_results(h)
        d = max(len(c) for c, yes in outcomes.items() if yes)
        # Again: all answers were computed without the forest assertion/formula.
        for c, yes in outcomes.items():
            assert yes == leaf_property([edges[i] for i in c]), (q, r, n, m, c)
        assert d == envelope(n, m)
        results.append({'q': q, 'r': r, 'n': n, 'm': m, 'dimension': d, 'samples': len(outcomes)})
    report('full_class_exact_checks', results)
    anchors = []
    for a in range(1, 4):
        for b in range(1, 4):
            if (a+1)*(b+1) > 12:
                continue
            f = canonical(u + (0,) for u in full(2, a))
            g = canonical(v + (0,) for v in full(2, b))
            h, edges = product_class(f, g)
            assert dimension(f) == a and dimension(g) == b
            assert dimension(h) == a+b
            anchors.append([a, b, a+b])
    report('anchored_exact_products', anchors)


def rational_rank(columns):
    basis = {}
    for col in columns:
        v = [Fraction(x) for x in col]
        for p, u in sorted(basis.items()):
            if v[p]:
                c = v[p]
                v = [x-c*y for x, y in zip(v, u)]
        p = next((i for i, x in enumerate(v) if x), None)
        if p is not None:
            c = v[p]
            basis[p] = [x/c for x in v]
    return len(basis)


def algebra_checks(rng):
    total = 0
    for q, n in [(2, 3), (3, 2), (4, 2)]:
        classes = list(all_classes(q, n)) if q < 4 else [
            canonical(rng.sample(full(q, n), rng.randint(1, 12))) for _ in range(250)]
        for rows in classes:
            d = dimension(rows)
            columns = []
            for size in range(d+1):
                for c in it.combinations(range(n), size):
                    for value in restriction(rows, c):
                        columns.append([int(tuple(r[i] for i in c) == value) for r in rows])
            assert rational_rank(columns) == len(rows)
            density = sum(Fraction(len(rows) - len(restriction(rows, tuple(j for j in range(n) if j != i))),
                                   len(rows)) for i in range(n))
            assert density <= Fraction(d*(len(rows)-1), len(rows))
            total += 1
    report('exact_rational_support_and_density_checks', total)


def main():
    report('audit_identity', {'slug': SLUG, 'seed': SEED, 'python': sys.version.split()[0],
                               'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                               'OP232_imports': False, 'geometric_pruning': False,
                               'all_product_coordinate_subsets': True})
    rng = random.Random(SEED)
    compare_oracles()
    counterexample()
    factor_survey(rng)
    product_survey(rng)
    full_and_anchored()
    algebra_checks(rng)
    report('counters', dict(STATS))
    report('FINAL', {'all_assertions_passed': True, 'counterexample_survives': True,
                      'lower_envelope_violations': 0, 'upper_bound_violations': 0,
                      'finite_checks_are_not_a_general_proof': True})


if __name__ == '__main__':
    main()
