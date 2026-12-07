"""Exact rational stress cases for the two exterior gates and receiving histories."""
from fractions import Fraction as F
from math import isqrt


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def scale(k, a):
    return tuple(k * x for x in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def distance2(a, b):
    v = sub(a, b)
    return dot(v, v)


def boundary_distance(x):
    return min(min(x), 1-max(x))


def case(d, diagonal, length, power):
    if diagonal:
        k = isqrt(d)
        assert k * k == d and d % 2 == 0
        axis = (F(1,k),) * d
        perp = (F(1,k),) * (d//2) + (F(-1,k),) * (d//2)
        r = length * k
    else:
        axis = (F(1),) + (F(0),) * (d-1)
        perp = (F(0), F(1)) + (F(0),) * (d-2)
        r = length
    assert dot(axis,axis) == dot(perp,perp) == 1 and dot(axis,perp) == 0
    mid = scale(r/2, axis)
    center = (F(1,2),) * d
    lam = F(1,100*d)

    def inward(x):
        return add(scale(1-lam*r, x), scale(lam*r, center))

    o = inward(mid)
    # The extra two old sites are exactly 0.9r from the opposite original endpoint.
    old = [(scale(frac*r, axis), col) for frac,col in
           [(F(0),0),(F(1,10),0),(F(9,10),1),(F(1),1)]]
    supplies = [inward(scale(frac*r,axis)) for frac in (F(3,10),F(7,10))]
    for col,p in enumerate(supplies):
        assert boundary_distance(p) >= lam*r/2
        desired = min(distance2(p,x) for x,c in old if c == col)
        wrong = min(distance2(p,x) for x,c in old if c != col)
        assert desired <= (F(31,100)*r)**2 and wrong >= (F(59,100)*r)**2
        assert distance2(*supplies) > (F(38,100)*r)**2
        assert desired < min(wrong, distance2(*supplies))

    # Symmetric rational directions with unit length and horizontal projections +/-s.
    t = F(1, 2**power)
    s, c = 2*t/(1+t*t), (1-t*t)/(1+t*t)
    A, M = 1+t, 8/s
    h = lam/(16*M)
    directions = [add(scale(sign*s,axis),scale(c,perp)) for sign in (-1,1)]
    gates = [add(o,scale(r*h*A,u)) for u in directions]
    outer = [add(o,scale(r*h*M,u)) for u in directions]

    for col,u in enumerate(directions):
        assert dot(u,u) == 1
        assert min(boundary_distance(p) for p in (gates[col], outer[col], supplies[col])) >= lam*r*F(7,16)
        assert all(distance2(p,mid) < (F(3,10)*r)**2 for p in (gates[col],outer[col],supplies[col]))
        assert abs(dot(sub(supplies[col],o),axis)) >= M*s*r*h
        assert abs(dot(sub(outer[col],o),axis)) == M*s*r*h
    # Each route is two segments. Convexity bounds the distance to the midpoint
    # and coordinate faces. Signs of the axis projections separate opposite routes.
    clearance = min(F(9,100), 2*h*A*s, h*(A-1), h*(M*s-1), lam*F(7,16))
    assert clearance > 0
    # Each normalized segment has length < 1. With this step count, all step
    # lengths are strictly below the clearance. No floating interpolation is used.
    nsteps = 2*clearance.denominator//clearance.numerator + 1
    assert F(1,nsteps) < clearance

    def inner(x,y):
        assert x*x+y*y < 1
        return add(o, scale(r*h, add(scale(x,axis),scale(y,perp))))

    # The first red child predates the blue gate. Subsequent children exercise
    # both parent types: an outside gate and a retained predecessor inside.
    records = [
        (gates[0],0,None), (inner(F(-1,3), F(3,4)),0,0),
        (gates[1],1,None), (inner(F(1,3), F(3,4)),1,2),
        (inner(F(-1,3), F(11,16)),0,1), (inner(F(1,3), F(11,16)),1,3),
    ]
    least_gap = None
    for i,(p,_,parent) in enumerate(records):
        if parent is None:
            continue
        best = distance2(p,records[parent][0])
        assert best < (r*h*2)**2  # dominates connector clearance of (M*s-1)hr
        others = [x for x,_ in old] + supplies
        others.extend(records[j][0] for j in range(i) if j != parent)
        gap = min(distance2(p,x)-best for x in others) / (r*h)**2
        assert gap > 0
        least_gap = gap if least_gap is None else min(least_gap,gap)
        for gate_id, gate, direction in [(0,gates[0],directions[0]),(2,gates[1],directions[1])]:
            if gate_id >= i:
                continue
            # Linear coefficient in the squared-distance increase along the whole outward ray.
            assert dot(sub(gate,p),direction) >= r*h*(A-1) > 0
    return clearance, least_gap, nsteps


if __name__ == "__main__":
    cases = 0
    min_clearance = min_gap = None
    max_steps = 0
    for d,diagonal in [(2,False),(3,False),(16,False),(64,False),
                       (4,True),(16,True),(64,True)]:
        for length_power in (0,1,8,64,256):
            for angle_power in (2,3,5,8,17,32,64,128):
                clearance,gap,steps = case(d,diagonal,F(1,2**length_power),angle_power)
                cases += 1
                min_clearance = clearance if min_clearance is None else min(clearance,min_clearance)
                min_gap = gap if min_gap is None else min(gap,min_gap)
                max_steps = max(max_steps,steps)
    print(f"cases={cases} inside_parent_decisions={4*cases} supply_decisions={2*cases}")
    print(f"min_clearance_over_r={float(min_clearance):.9g} min_squared_parent_gap_over_hr_squared={float(min_gap):.9g}")
    print(f"max_sufficient_subdivisions_per_segment={max_steps}")
