#!/usr/bin/env python3
"""Separate exact audit of the upper-bound argument, including repeated inputs.
Does not import explore.py. All dimensions use subset enumeration.
"""
from itertools import combinations, product
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import json, random


def brute_cube(rows):
    rows = list(set(rows))
    if not rows:
        return False
    n = len(rows[0])
    adj = []
    for r in rows:
        masks = [0]*n
        for j,s in enumerate(rows):
            diff = [i for i in range(n) if r[i] != s[i]]
            if len(diff) == 1:
                masks[diff[0]] |= 1 << j
        adj.append(masks)
    return any(all(all(mask & t for t in adj[j])
                   for j in range(len(rows)) if mask >> j & 1)
               for mask in range(1,1<<len(rows)))


def brute_dim(rows):
    n = len(rows[0]) if rows else 0
    for size in range(n,-1,-1):
        if any(brute_cube([tuple(r[i] for i in coords) for r in rows])
               for coords in combinations(range(n),size)):
            return size
    return 0


def extend_basis(columns, maxrank):
    p = 1000003
    basis, kept = {}, []
    for data in columns:
        column = data[0]
        v = [x % p for x in column]
        for i in sorted(basis):
            if v[i]:
                c = v[i]
                v = [(x-c*y)%p for x,y in zip(v,basis[i])]
        pivot = next((i for i,x in enumerate(v) if x),None)
        if pivot is not None:
            inv=pow(v[pivot],-1,p)
            basis[pivot]=[(x*inv)%p for x in v]
            kept.append(data)
            if len(kept)==maxrank:
                break
    return kept


def cylinder_basis(rows,dim):
    n=len(rows[0])
    cols=[([1]*len(rows),())]
    for size in range(1,dim+1):
        for coords in combinations(range(n),size):
            for values in sorted(set(tuple(r[i] for i in coords) for r in rows)):
                col=[int(tuple(r[i] for i in coords)==values) for r in rows]
                cols.append((col,coords))
    ans=extend_basis(cols,len(rows))
    assert len(ans)==len(rows)
    return ans


def main():
    rng=random.Random(77020261201)
    trials=200
    generators=0
    nonleaf_samples=0
    zero_cases=0
    for trial in range(trials):
        q=2 if trial%2 else 3
        universe=list(product(range(q),repeat=3))
        f=sorted(rng.sample(universe,rng.randint(1,7)))
        g=sorted(rng.sample(universe,rng.randint(1,7)))
        a,b=brute_dim(f),brute_dim(g)
        zero_cases+=int(a*b==0)
        edges=list(product(range(3),repeat=2))
        sample=sorted(rng.sample(edges,rng.randint(1,9)))
        dx=Counter(x for x,w in sample)
        dw=Counter(w for x,w in sample)
        nonleaf_samples+=int(any(dx[x]>1 and dw[w]>1 for x,w in sample))
        # Form factor restrictions on exactly the sampled input projections.
        # Basis functions on unused factor inputs would not be well-defined
        # on the product restriction. The theorem makes this restriction first.
        U=sorted(set(x for x,w in sample))
        V=sorted(set(w for x,w in sample))
        f=sorted(set(tuple(r[x] for x in U) for r in f))
        g=sorted(set(tuple(r[w] for w in V) for r in g))
        fb0,gb0=cylinder_basis(f,a),cylinder_basis(g,b)
        fb=[(col,tuple(U[i] for i in I)) for col,I in fb0]
        gb=[(col,tuple(V[i] for i in J)) for col,J in gb0]
        allpairs=list(product(range(len(f)),range(len(g))))
        chosen=rng.sample(allpairs,rng.randint(1,len(allpairs)))
        # Quotient duplicates when sample does not use every factor input.
        unique={tuple((f[u][U.index(x)],g[v][V.index(w)]) for x,w in sample):(u,v) for u,v in chosen}
        words=list(unique)
        representatives=[unique[r] for r in words]
        N=len(words)
        fibers=[]
        for i in range(len(sample)):
            groups=defaultdict(list)
            for j,r in enumerate(words):
                groups[r[:i]+r[i+1:]].append(j)
            fibers.append(list(groups.values()))
        cols=[]
        for fc,I in fb:
            for gc,J in gb:
                values=[fc[u]*gc[v] for u,v in representatives]
                active=[i for i,groups in enumerate(fibers)
                        if any(len({values[j] for j in js})>1 for js in groups)]
                allowed=[i for i,(x,w) in enumerate(sample)
                         if (x in I and dx[x]==1) or (w in J and dw[w]==1)]
                assert set(active)<=set(allowed)
                assert len(active)<=a+b
                cols.append((values,tuple(active)))
                generators+=1
        basis=extend_basis(cols,N)
        assert len(basis)==N
        assert basis[0][0]==[1]*N and not basis[0][1]
        density=Fraction(sum(N-len(groups) for groups in fibers),N)
        count=sum(len(active) for _,active in basis)
        assert density<=Fraction(count,N)<=Fraction((a+b)*(N-1),N)
        # Explicit per-direction linear dimension comparison.
        for i,groups in enumerate(fibers):
            assert N-len(groups)<=sum(i in active for _,active in basis)
        if all(all(len(js)>=2 for js in groups) for groups in fibers):
            assert Fraction(len(sample),2)<=density
            assert a+b>0 and len(sample)<=2*(a+b)-1

    # Empty domains/classes and zero-dimensional nonempty classes.
    assert brute_dim([])==0
    assert brute_dim([()])==0
    for n in range(1,5):
        assert brute_dim([tuple(0 for _ in range(n))])==0
    # Every binary class on two points against a singleton on a three-point
    # domain (the singleton may have nonconstant fixed labels).
    universe=list(product(range(2),repeat=2))
    singleton=(0,1,2)
    zero_dimensions=[]
    for mask in range(1,16):
        g=[universe[i] for i in range(4) if mask>>i&1]
        rows=[tuple((x,y) for x in singleton for y in r) for r in g]
        original=brute_dim(g)
        actual=brute_dim(rows)
        assert actual==original
        zero_dimensions.append(actual)

    out={'seed':77020261201,'random_tensor_audits':trials,
         'tensor_generators_checked':generators,
         'samples_with_nonleaf_edges':nonleaf_samples,
         'random_zero_factor_cases':zero_cases,
         'explicit_zero_factor_classes':15,
         'explicit_zero_factor_product_dimensions':zero_dimensions,
         'all_assertions_passed':True,
         'method':'Brute-force dimensions; exact prime-field bases; rational densities.'}
    Path('audit_checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    main()
