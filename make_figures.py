#!/usr/bin/env python3
"""Run all three exact DS-dimension verification suites and build three vector PDFs.

Run from any directory: python3 make_figures.py
No raster artists, no synthetic data, all fonts embedded TrueType (PDF fonttype 42).
"""
from pathlib import Path
from itertools import product, combinations
from collections import Counter
import json
import math
import subprocess
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle
import numpy as np

ROOT = Path(__file__).resolve().parent
FIG = ROOT / 'figures'
FIG.mkdir(exist_ok=True)
TEAL = '#177E89'
INK = '#203247'
RED = '#B44635'
GRAY = '#DCE1E6'
MUTED = '#536174'
plt.rcParams.update({
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'font.family': 'DejaVu Sans',
    'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9,
    'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': INK,
    'ytick.color': INK, 'axes.edgecolor': GRAY,
    'savefig.facecolor': 'white', 'hatch.linewidth': .6,
})


def save(fig, name):
    fig.savefig(FIG / name, metadata={
        'Title': name.removesuffix('.pdf'),
        'Author': 'Yitzchak Shmalo',
        'Subject': 'Exact DS product computations; vector paths and embedded fonts',
        'CreationDate': None, 'ModDate': None,
    })
    plt.close(fig)


def exact_core(rows):
    alive = set(rows)
    while alive:
        n = len(next(iter(alive)))
        dead = {r for r in alive if any(not any(
            s[i] != r[i] and all(s[j] == r[j] for j in range(n) if j != i)
            for s in alive) for i in range(n))}
        if not dead:
            return alive
        alive -= dead
    return set()


def parse_independent_records(stdout_text):
    records = {}
    for line in stdout_text.splitlines():
        line = line.strip()
        if not line or ': ' not in line:
            continue
        name, payload = line.split(': ', 1)
        try:
            records[name.strip()] = json.loads(payload)
        except Exception:
            pass
    return records


def grid_figure(checks):
    records = checks['full_binary_classes']
    lookup = {(r['n'], r['m']): r['dimension'] for r in records}
    lower = [[lookup[a, b] for b in range(1, 5)] for a in range(1, 5)]
    prior = [[a + b - 1 for b in range(1, 5)] for a in range(1, 5)]
    gap = [[prior[i][j] - lower[i][j] for j in range(4)] for i in range(4)]
    assert all(lower[a - 1][b - 1] == max(a, b, a + b - 2)
               for a, b in product(range(1, 5), repeat=2))
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8))
    fig.subplots_adjust(left=.065, right=.985, top=.78, bottom=.20, wspace=.28)
    cm = plt.get_cmap('Blues')
    titles = ['A  Exact lower envelope', 'B  Refuted prior expression', 'C  Prior excess']
    formulas = [r'$L(a,b)=\max(a,b,a+b-2)$', r'$a+b-1$', r'$(a+b-1)-L(a,b)$']
    for ax, values, title, formula in zip(axes, [lower, prior, gap], titles, formulas):
        for i, j in product(range(4), repeat=2):
            value = values[i][j]
            color = ('#F5D9D1' if value else '#F0F3F5') if ax is axes[2] else cm(.12 + .76 * (value - 1) / 6)
            ax.add_patch(Rectangle((j + .5, i + .5), 1, 1, facecolor=color,
                                   edgecolor='white', linewidth=1.4))
            ax.text(j + 1, i + 1, str(value), ha='center', va='center', fontsize=12,
                    color='white' if ax is not axes[2] and value >= 5 else INK)
        ax.add_patch(Rectangle((1.5, 1.5), 1, 1, fill=False, edgecolor=RED, linewidth=1.8))
        ax.set(xlim=(.5, 4.5), ylim=(.5, 4.5), xticks=range(1, 5), yticks=range(1, 5),
               xlabel=r'$b=\mathrm{DSdim}(\mathcal{G})$')
        ax.set_aspect('equal')
        ax.tick_params(length=0)
        ax.set_title(title + '\n' + formula, loc='left', pad=9, fontsize=9.5)
        for spine in ax.spines.values():
            spine.set_visible(False)
    axes[0].set_ylabel(r'$a=\mathrm{DSdim}(\mathcal{F})$')
    fig.text(.5, .035, 'Exact attainment by full binary factors.  Red frame: the two-point counterexample.',
             ha='center', fontsize=8.3)
    save(fig, 'fig1_ds_product_lower_envelope.pdf')


def counterexample_figure(certificate, referee):
    factors = [tuple(r) for r in certificate['factor_functions']]
    edges = list(product(range(2), repeat=2))
    rows = [(f, g, tuple((f[x], g[w]) for x, w in edges)) for f, g in product(factors, repeat=2)]
    assert sorted([list(map(list, r)) for f, g, r in rows]) == certificate['product_functions']
    hist = Counter()
    census = 0
    for k in range(5):
        for c in combinations(range(4), k):
            restricted = {tuple(r[i] for i in c) for f, g, r in rows}
            yes = bool(exact_core(restricted))
            census += 2 ** len(restricted) - 1
            hist[k] += int(yes)
    expected = referee['counterexample']
    assert census == expected['all_candidate_witness_subsets_visited'] == 459826
    assert [hist[k] for k in range(5)] == [1, 4, 6, 0, 0]
    fig = plt.figure(figsize=(7.2, 4.85))
    left = fig.add_axes([.025, .13, .46, .76])
    left.set(xlim=(0, 6), ylim=(16.5, -1.25))
    left.axis('off')
    headers = [r'$f$', r'$g$', '(1,1)', '(1,2)', '(2,1)', '(2,2)']
    for j, header in enumerate(headers):
        left.text(j + .5, -.62, header, ha='center', va='center', fontsize=8.5, weight='bold')
    for i, (f, g, r) in enumerate(rows):
        vals = [''.join(map(str, f)), ''.join(map(str, g))] + [''.join(map(str, label)) for label in r]
        for j, value in enumerate(vals):
            color = '#EEF3F6' if j < 2 else ('#F6F8FA' if i % 2 == 0 else 'white')
            left.add_patch(Rectangle((j, i), 1, 1, facecolor=color, edgecolor='white', linewidth=.5))
            left.text(j + .5, i + .5, value, ha='center', va='center', fontsize=8.6,
                      color=TEAL if j < 2 else INK)
    left.set_title('A  All 16 product functions', loc='left', pad=10, weight='bold')
    fig.text(.045, .085, 'Columns are sampled inputs (x,w).', fontsize=8)
    fig.text(.045, .055, 'Each output 01 denotes the atomic pair (0,1).', fontsize=8)

    graph = fig.add_axes([.57, .56, .40, .34])
    graph.axis('off')
    graph.set(xlim=(-.3, 1.3), ylim=(-.36, 1.28))
    graph.set_title('B  A blocked three-point sample', loc='left', pad=9, weight='bold', fontsize=9.5)
    pos = {('x', 0): (0, 1), ('x', 1): (0, 0), ('w', 0): (1, 1), ('w', 1): (1, 0)}
    for x, w in edges:
        a, b = pos['x', x], pos['w', w]
        blocked = (x, w) == (0, 0)
        missing = (x, w) == (1, 1)
        graph.plot([a[0], b[0]], [a[1], b[1]], color=RED if blocked else GRAY if missing else INK,
                   linewidth=2.5 if blocked else 1.3, linestyle='--' if missing else '-', zorder=1)
    for (side, i), (x, y) in pos.items():
        graph.add_patch(Circle((x, y), .065, facecolor='white', edgecolor=INK, linewidth=1.3, zorder=3))
        graph.text(x + (-.16 if side == 'x' else .16), y, f'${side}_{i + 1}$', ha='center', va='center')
    graph.text(.5, 1.13, 'blocked: zero neighbor pairs', color=RED, ha='center', fontsize=8)
    graph.text(.5, -.25, 'Dashed edge omitted; all four triples are blocked.', ha='center', fontsize=7.7)

    ax = fig.add_axes([.595, .17, .365, .255])
    sizes = np.arange(5)
    totals = [math.comb(4, k) for k in sizes]
    yes = [hist[int(k)] for k in sizes]
    ax.bar(sizes - .17, totals, width=.31, color=GRAY, label='All samples')
    ax.bar(sizes + .17, yes, width=.31, color=TEAL, label='DS-shattered')
    for x, n, d in zip(sizes, totals, yes):
        ax.text(x - .17, n + .13, str(n), ha='center', fontsize=8)
        ax.text(x + .17, d + .13, str(d), ha='center', fontsize=8, color=TEAL)
    ax.set(xticks=sizes, ylim=(0, 7.2), yticks=[0, 2, 4, 6], xlabel='Sample size', ylabel='Number of samples')
    ax.set_title('C  Exact shattering census', loc='left', pad=7, fontsize=9.5, weight='bold')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(loc='upper center', bbox_to_anchor=(.5, -.32), ncol=2, fontsize=7.5, frameon=False,
              handlelength=1.1, columnspacing=1)
    fig.text(.5, .012, 'Factor dimensions (2,2); product dimension 2; refuted prior lower bound 3.',
             ha='center', fontsize=9, weight='bold')
    save(fig, 'fig2_binary_counterexample_structure.pdf')


def count_failures(triples):
    return sum(c for a, b, d, c in triples if a > 0 and b > 0 and d < a + b - 1)


def audit_figure(checks, ref):
    author_binary = [[r['a'], r['b'], r['product'], r['count']]
                     for r in checks['all_binary_two_point_pairs']['dimension_triples']]
    author_seeded = [[r['a'], r['b'], r['product'], r['count']]
                     for r in checks['random_multiclass_products']['triples']]
    suites = [
        ('Primary: binary, 2 points', sum(r[3] for r in author_binary), count_failures(author_binary)),
        ('Primary: seeded q=2,3', sum(r[3] for r in author_seeded), count_failures(author_seeded)),
    ]
    for q, name in [(2, 'binary'), (3, 'ternary'), (4, 'quaternary')]:
        record = ref['products_q' + str(q)]
        assert count_failures(record['dimension_triples']) == record['published_bound_violations']
        suites.append((f'Separate: {name}', record['distinct_ordered_pairs'], record['published_bound_violations']))
    mixed = ref['mixed_and_larger_multiclass_products']
    suites.append(('Separate: mixed/larger', mixed['pairs'], count_failures(mixed['triples'])))
    assert sum(ref['products_q' + str(q)]['published_bound_violations'] for q in (2, 3, 4)) == 934
    histogram = ref['quaternary_complete_dimension_histogram']
    assert sum(histogram.values()) == 65535
    ref_cases = sum(ref['products_q' + str(q)]['distinct_ordered_pairs'] for q in (2, 3, 4))
    ref_cases += mixed['pairs'] + len(ref['full_class_exact_checks']) + len(ref['anchored_exact_products'])
    assert ref_cases == 7092
    fig = plt.figure(figsize=(7.2, 4.55))
    ax = fig.add_axes([.32, .53, .65, .34])
    names, counts, violations = zip(*suites)
    y = np.arange(len(suites))
    ax.barh(y, np.array(counts) - np.array(violations), color=TEAL, height=.57)
    ax.barh(y, violations, left=np.array(counts) - np.array(violations), color=RED, height=.57)
    ax.set(yticks=y, yticklabels=names, xlim=(0, 2850), xticks=[0, 1000, 2000],
           xlabel='Product cases (red = violations of the prior bound)')
    ax.invert_yaxis()
    ax.tick_params(axis='y', length=0, labelsize=8.5)
    for i, n, v in zip(y, counts, violations):
        ax.text(n + 38, i, f'{n:,} / {v:,}', va='center', fontsize=8.2)
    ax.spines[['top', 'right', 'left']].set_visible(False)
    fig.text(.025, .935, 'A  Exact product checks', fontsize=10, weight='bold')
    fig.text(.97, .91, 'Cases / prior violations', ha='right', fontsize=8, color=MUTED)

    hist_ax = fig.add_axes([.085, .12, .42, .21])
    dims = [0, 1, 2]
    vals = [histogram[str(d)] for d in dims]
    hist_ax.bar(dims, vals, width=.52, color=[GRAY, '#7DB4BC', TEAL])
    for d, n in zip(dims, vals):
        hist_ax.text(d, n + 1600, f'{n:,}', ha='center', fontsize=8.7)
    hist_ax.set(xticks=dims, xlabel='DS dimension', ylabel='Factor classes', ylim=(0, 62000),
                yticks=[0, 25000, 50000], yticklabels=['0', '25,000', '50,000'])
    hist_ax.spines[['top', 'right']].set_visible(False)
    fig.text(.025, .38, 'B  All quaternary two-point factor classes', fontsize=9.5, weight='bold')

    fig.text(.57, .38, 'C  Separate suite coverage', fontsize=9.5, weight='bold')
    stats = ref['counters']
    lines = [
        f"{stats['coordinate_samples_checked']:,} coordinate-sample checks",
        f"{stats['literal_candidate_subsets']:,} literal candidate checks",
        f"{ref['exact_rational_support_and_density_checks']:,} rational algebra checks",
        '6- and 8-cycle controls: DS 2, Natarajan 1',
        'Zero lower-envelope / upper-bound violations',
    ]
    for k, line in enumerate(lines):
        fig.text(.57, .32 - .049 * k, line, fontsize=8.3,
                 color=TEAL if k == 4 else INK)
    fig.text(.5, .018, 'Finite checks support the proofs.  Suites overlap; these data do not settle the sharp upper envelope.',
             ha='center', fontsize=8.2)
    save(fig, 'fig3_multiclass_referee_audit.pdf')


def main():
    subprocess.run([sys.executable, str(ROOT / 'explore.py')], cwd=ROOT, check=True)
    subprocess.run([sys.executable, str(ROOT / 'audit_product.py')], cwd=ROOT, check=True)
    proc = subprocess.run([sys.executable, str(ROOT / 'independent_audit.py')], cwd=ROOT,
                          capture_output=True, text=True, check=True)
    checks = json.loads((ROOT / 'checks.json').read_text(encoding='utf-8'))
    certificate = json.loads((ROOT / 'counterexample_certificate.json').read_text(encoding='utf-8'))
    ref = parse_independent_records(proc.stdout)
    assert ref['FINAL']['all_assertions_passed']
    grid_figure(checks)
    counterexample_figure(certificate, ref)
    audit_figure(checks, ref)
    print('Created three clean vector PDFs in', FIG)


if __name__ == '__main__':
    main()
