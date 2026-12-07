"""Exact rational finite templates for the chronology and clearance steps in ZERO_ONE.md."""
from fractions import Fraction as F
from math import lcm

def add(p, q):
    return (p[0]+q[0], p[1]+q[1])

def scale(p, s):
    return (p[0]*s, p[1]*s)

def distance_squared(p, q):
    return (p[0]-q[0])**2 + (p[1]-q[1])**2

def mesh(start, end, clearance):
    # Bisect by a lower bound on clearance at the *destination*. Each route is
    # traversed inwards, so the axial clearance decreases towards that point.
    if distance_squared(start,end) < clearance(end)**2:
        return [end]
    mid = scale(add(start,end),F(1,2))
    return mesh(start,mid,clearance) + mesh(mid,end,clearance)

def make_routes(q, gap, r):
    lam = F(1,200)
    def inward(p):
        return add(scale(p,1-lam*r), (lam*r/2,lam*r/2))
    # Old endpoints are on a cube face with the red endpoint at a corner.
    m = inward((F(0),r/2))
    uy = F(2*q,q*q+1)
    ux = F(q*q-1,q*q+1)
    M = 8/uy
    h = lam/(16*M)
    unit = h*r
    u = [(ux,-uy),(ux,uy)]
    def point(c,dist):
        return add(m,scale(u[c],unit*dist))
    supply = [inward((F(0),r*F(3,10))), inward((F(0),r*F(7,10)))]
    gate_radius = [1+12*gap,1+gap]
    paths = []
    for c in (0,1):
        outer = point(c,M)
        def axial(p):
            return min(r/32, abs(p[1]-m[1])/4)
        def radial(p):
            radius_in_cube = (p[0]-m[0])/ux
            return min(axial(p), (radius_in_cube-unit)/4)
        paths.append(mesh(supply[c],outer,axial) + mesh(outer,point(c,gate_radius[c]),radial))
    inside = [point(1,1-8*gap),point(1,1-gap)]
    old = [((F(0),F(0)),0),((F(0),r),1),((F(0),r/10),0),((F(0),9*r/10),1)]
    return old, supply, paths, inside, unit, m

def check(q, gap, r, late_gate):
    old, supply, paths, targets, unit, centre = make_routes(q,gap,r)
    arrivals = [(supply[c],c) for c in (0,1)]
    arrivals += [(p,0) for p in paths[0]]
    if late_gate:
        arrivals.append((targets[0],0))
    arrivals += [(p,1) for p in paths[1]]
    if not late_gate:
        arrivals.append((targets[0],0))
    arrivals.append((targets[1],1))
    for path in paths:
        if any(distance_squared(p,centre) <= unit**2 for p in path):
            raise AssertionError("route entered protected disk")
    denom = lcm(*(v.denominator for p,_c in old+arrivals for v in p))
    def integer_point(p):
        return tuple(int(v*denom) for v in p)
    history = [(integer_point(p),c) for p,c in old]
    wrong = []
    for p,wanted in arrivals:
        if any(v<=0 or v>=1 for v in p):
            raise AssertionError("new site outside cube interior")
        v = integer_point(p)
        distances = [min(distance_squared(v,w) for w,label in history if label==c) for c in (0,1)]
        if distances[0]==distances[1]:
            raise AssertionError("opposite colours tied")
        observed = int(distances[1]<distances[0])
        if observed!=wanted:
            wrong.append(p)
        history.append((v,observed))
    assert wrong == ([] if late_gate else [targets[0]])
    return len(arrivals),len(wrong)

print("q\tgate_gap\tr\tnew_sites\tchronological_errors\tpremature_gate_errors")
for q in (2,8,32):
    for gap in (F(1,128),F(1,1<<24)):
        for r in (F(1),F(1,1<<22)):
            count,errs = check(q,gap,r,True)
            _,early = check(q,gap,r,False)
            print(q,gap,r,count,errs,early,sep="\t",flush=True)
