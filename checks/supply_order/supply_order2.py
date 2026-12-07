#!/usr/bin/env python3
"""Generalised replay of Prop 3.3 Step 2 (any d >= 2), extending supply_order.py.

Modes (insertion orders):
  LITERAL : each route incl. its supply site planted just before its own gate (order suggested by l.403)
  FIXED   : both supplies first; each remaining route (connector + radial) just before its gate
  EARLY   : both supplies first, then both connectors, then each radial segment just before its gate
Options: perturb=1 draws every planted point uniformly in its target region (waypoint balls of radius eta0*r,
gate balls Phi(W_a) of radius h r eps0, inside boxes of half-width h r * box) instead of at the centre.
O is a Householder reflection with O((ub-ua)/|ub-ua|) = e.
usage: supply_order2.py d mode perturb seed
"""
import numpy as np, sys

def unit(v): return v / np.linalg.norm(v)

def make_template(d):
    # gates at radius 2; inside chains a->V1->XI, b->W1->XJ along the gate directions (radii 0.95, 0.5)
    ua = unit(np.r_[-1.0, 1.0, 0.3 * np.ones(d - 2)])
    ub = unit(np.r_[-1.0, -1.0, -0.2 * np.ones(d - 2)])
    tpos = {'a': 2 * ua, 'b': 2 * ub, 'V1': 0.95 * ua, 'XI': 0.5 * ua, 'W1': 0.95 * ub, 'XJ': 0.5 * ub,
            'Y0': np.zeros(d)}
    return ua, ub, tpos

parent = {'V1': 'a', 'XI': 'V1', 'W1': 'b', 'XJ': 'W1'}
COLOUR = {'a': 'R', 'V1': 'R', 'XI': 'R', 'b': 'B', 'W1': 'B', 'XJ': 'B', 'Y0': None}
ORDERS = [['a', 'b', 'V1', 'W1', 'XI', 'XJ'], ['b', 'a', 'W1', 'V1', 'XJ', 'XI'],
          ['a', 'V1', 'b', 'W1', 'XI', 'XJ'], ['b', 'W1', 'a', 'V1', 'XJ', 'XI']]

def check_template(tpos):
    for order in ORDERS:
        for k, v in enumerate(order):
            if v in parent:
                dp = np.linalg.norm(tpos[v] - tpos[parent[v]])
                for w in order[:k]:
                    if w != parent[v]:
                        assert np.linalg.norm(tpos[v] - tpos[w]) > dp + 0.05, (order, v, w)

def run(d, mode, perturb, seed, R, Bp, extra):
    rng = np.random.default_rng(seed)
    ua, ub, tpos = make_template(d); check_template(tpos)
    rhoK = 1.0
    Dmax = max(np.linalg.norm(tpos[c] - tpos[p]) for c, p in parent.items())
    kappa = np.linalg.norm(ub - ua) / 2
    M = 6.0; lam = 1 / (100 * d); h = 0.9 * lam / (8 * M)
    assert M > 3 and M * kappa > rhoK + Dmax + 1 and h * M < lam / 8
    r = np.linalg.norm(Bp - R); m = (R + Bp) / 2; e = (Bp - R) / r; c = np.full(d, 0.5)
    Hm = lambda x: (1 - lam * r) * x + lam * r * c
    sR, sB, mp = Hm(0.7 * R + 0.3 * Bp), Hm(0.3 * R + 0.7 * Bp), Hm(m)
    w = unit(ub - ua); v = w - e
    O = np.eye(d) - 2 * np.outer(v, v) / (v @ v) if np.linalg.norm(v) > 1e-12 else np.eye(d)
    assert np.allclose(O @ w, e)
    va, vb = O @ ua, O @ ub
    Phi = lambda y: mp + h * r * (O @ y)
    Pa, Pb = mp + h * r * M * va, mp + h * r * M * vb
    c0 = min(0.09, 2 * h * rhoK * kappa, h * (Dmax + 1), h * (2 - rhoK))
    step = c0 * r / 10 * 0.99
    eta0, eps0, box = c0 / 40, 0.02, 0.01
    def seg(p, q, start):
        n = int(np.ceil(np.linalg.norm(q - p) / step)); ts = np.arange(0 if start else 1, n + 1) / n
        return [p + t * (q - p) for t in ts]
    a_conn, b_conn = seg(sR, Pa, True), seg(sB, Pb, True)          # [0] is the supply site
    a_rad, b_rad = seg(Pa, Phi(tpos['a']), False)[:-1], seg(Pb, Phi(tpos['b']), False)[:-1]
    def ball(p, rad):
        if not perturb: return p
        while True:
            q = rng.uniform(-1, 1, d)
            if q @ q <= 1: return p + rad * q
    wp = lambda p: ball(p, eta0 * r)
    plan = []
    if mode == 'LITERAL':
        routes = {'a': a_conn + a_rad, 'b': b_conn + b_rad}
    elif mode == 'FIXED':
        plan += [('supply s_R', wp(sR), 'R'), ('supply s_B', wp(sB), 'B')]
        routes = {'a': a_conn[1:] + a_rad, 'b': b_conn[1:] + b_rad}
    elif mode == 'EARLY':
        plan += [('supply s_R', wp(sR), 'R'), ('supply s_B', wp(sB), 'B')]
        plan += [('a-conn', wp(p), 'R') for p in a_conn[1:]] + [('b-conn', wp(p), 'B') for p in b_conn[1:]]
        routes = {'a': a_rad, 'b': b_rad}
    for name in ORDERS[seed % 4]:
        if name in ('a', 'b'):
            col = 'R' if name == 'a' else 'B'
            plan += [(name + '-route', wp(p), col) for p in routes[name]]
            plan.append(('gate ' + name, ball(Phi(tpos[name]), h * r * eps0), col))
        else:
            p = Phi(tpos[name])
            if perturb: p = p + h * r * box * rng.uniform(-1, 1, d)
            plan.append((name, p, COLOUR[name]))
    py = Phi(tpos['Y0']) + (h * r * box * rng.uniform(-1, 1, d) if perturb else 0)
    plan.append(('Y0', py, None))
    pts = [p for p, _ in extra] + [R, Bp]; cols = [cl for _, cl in extra] + ['R', 'B']
    import struct, subprocess, os
    CODE = {'R': 0, 'B': 1, None: -1}
    for _, p, _w in plan:
        assert np.all(p >= 0) and np.all(p <= 1), 'left the cube'
    buf = bytearray(struct.pack('iii', d, len(pts), len(plan)))
    for p, cl in zip(pts, cols): buf += np.asarray(p, '<f8').tobytes() + struct.pack('b', CODE[cl])
    for _, p, want in plan: buf += np.asarray(p, '<f8').tobytes() + struct.pack('b', CODE[want])
    out = subprocess.run([os.path.join(os.path.dirname(os.path.abspath(__file__)), 'replay')], input=bytes(buf),
                         capture_output=True, check=True).stdout.split()
    nw, first = int(out[0]), int(out[1])
    wrong = [None] * nw
    if nw:
        name, _, want = plan[first]
        wrong[0] = (name, 'B' if want == 'R' else 'R', want, float(out[2]) / r, float(out[3]) / r)
    return len(plan), wrong

def configs(d):
    e1 = np.eye(d)[0]; e2 = np.eye(d)[1]
    mid = np.full(d, 0.5)
    return {
        'closest pair r=0.2': (mid - 0.1 * e1, mid + 0.1 * e1, []),
        'local 0.9r margins': (mid - 0.1 * e1, mid + 0.1 * e1,
                               [(mid - 0.1 * e1 + 0.18 * e2, 'B'), (mid + 0.1 * e1 - 0.18 * e2, 'R')]),
        'corner pair r=0.05': (np.zeros(d), 0.05 * unit(np.ones(d)), []),
    }

if __name__ == '__main__':
    d, mode, perturb, seed = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    for cname, (R, Bp, extra) in configs(d).items():
        npl, wrong = run(d, mode, perturb, seed, R, Bp, extra)
        first = ('first wrong: %s got %s (want %s); wrong-colour site %.4f r, right-colour %.4f r' % wrong[0]) if wrong else ''
        print('d=%d %-7s perturb=%d seed=%d order=%-17s %-20s planted %6d wrong %6d %s' %
              (d, mode, perturb, seed, ','.join(ORDERS[seed % 4]), cname, npl, len(wrong), first), flush=True)
