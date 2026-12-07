"""Stress the finite geometric step that transplants two coloured ancestral chains."""
import math
import random
import sys
from collections import Counter
from itertools import combinations

rng = random.Random(2311507)


def add(a, b, t=1):
    return tuple(x+t*y for x,y in zip(a,b))


def times(a, k):
    return tuple(k*x for x in a)


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def unit(a):
    return times(a, 1/math.hypot(*a))


def near(points, q):
    return min(range(len(points)), key=lambda i: math.dist(q, points[i]))


def reference(d):
    center = (0.5,)*d
    pts = [(.08,)+center[1:], (.92,)+center[1:]]
    par, cols = [None,None], [0,1]
    for _ in range(240 if d==2 else 650):
        q = tuple(rng.random() for _ in range(d))
        j = near(pts,q)
        pts.append(q)
        par.append(j)
        cols.append(cols[j])
    radius = {2:.21, 3:.28, 4:.34}[d]
    inside = {i for i,p in enumerate(pts) if math.dist(p,center)<radius}
    groups = [[i for i in inside if cols[i]==c] for c in (0,1)]
    if not all(groups):
        return
    chosen = [rng.choice(g) for g in groups]
    chains = set()
    gates = []
    for i in chosen:
        while i in inside:
            chains.add(i)
            i = par[i]
        chains.add(i)
        gates.append(i)
    return pts, cols, center, inside, chosen, chains, gates


def receive(d, case):
    if case%3==0:
        # The nearest pair can lie in the same boundary face of arbitrary codimension.
        return [(0.,)*d,(.68,)+(0.,)*(d-1),(1.,)*d], [0,1,1]
    pts = [tuple(rng.random() for _ in range(d)) for _ in range(14)]
    colors = [0,1]+[rng.randrange(2) for _ in pts[2:]]
    return pts, colors


def verify(d, case, data):
    ref, colors, center, inside, chosen, chains, gates = data
    pts, cols = receive(d,case)
    r, ri, bi = min((math.dist(x,y),i,j)
                    for i,x in enumerate(pts) for j,y in enumerate(pts)
                    if cols[i]==0 and cols[j]==1)
    e = unit(add(pts[bi],pts[ri],-1))
    mid = times(add(pts[ri],pts[bi]),.5)
    contraction = r/(100*d)
    def move(q):
        return tuple((1-contraction)*x+contraction*.5 for x in q)
    origin = move(mid)
    supplies = [move(add(mid,e,sign*r/5)) for sign in (-1,1)]
    def place(q, expected=None):
        assert all(0<=x<=1 for x in q)
        c = cols[near(pts,q)]
        if expected is not None and c!=expected:
            raise AssertionError((d,case,len(pts),expected,c))
        pts.append(q)
        cols.append(c)
        return len(pts)-1
    for c,q in enumerate(supplies):
        place(q,c)
    directions = [unit(add(ref[g],center,-1)) for g in gates]
    axis = unit(add(directions[1],directions[0],-1))
    normal = add(axis,e,-1)
    if math.hypot(*normal)>1e-13:
        normal = unit(normal)
        def rotate(q):
            return add(q,normal,-2*dot(q,normal))
    else:
        def rotate(q):
            return q
    kappa = math.dist(*directions)/2
    outer = 10/kappa
    scale = r/(10000*d*outer)
    def transform(q):
        return add(origin,rotate(add(q,center,-1)),scale)
    def walk(start,end,c):
        # Every step below half of the current clearance stays in this colour.
        q = start
        while True:
            clearance = min(math.dist(q,p) for p,b in zip(pts,cols) if b!=c)
            remaining = math.dist(q,end)
            if remaining<.35*clearance:
                place(end,c)
                break
            q=add(q,add(end,q,-1),.34*clearance/remaining)
            place(q,c)
    reproduced = {}
    for i in sorted(chains):
        if i in gates:
            c=gates.index(i)
            far=add(origin,rotate(directions[c]),scale*outer)
            walk(supplies[c],far,c)
            walk(far,transform(ref[i]),c)
        else:
            reproduced[i]=place(transform(ref[i]),colors[i])
    for i in sorted(inside-chains):
        reproduced[i]=place(transform(ref[i]))
    assert [cols[reproduced[i]] for i in chosen]==[0,1]
    return kappa, len(pts)


def main(n):
    counts=Counter()
    narrowest=1.
    largest=0
    for d in (2,3,4):
        for case in range(n):
            data=reference(d)
            if data is None:
                counts[d,'single-colour core']+=1
                continue
            kappa, length=verify(d,case,data)
            counts[d,'tested']+=1
            narrowest=min(narrowest,kappa)
            largest=max(largest,length)
        print(d,dict((k[1],v) for k,v in counts.items() if k[0]==d),flush=True)
    print('smallest half-distance of ray directions',narrowest)
    print('largest receiving history',largest)
    print('All finite ancestral colour and cube containment tests passed.')


if __name__=='__main__':
    main(int(sys.argv[1]))
