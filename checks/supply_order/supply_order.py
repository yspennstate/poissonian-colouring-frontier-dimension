#!/usr/bin/env python3
"""Replay of the copying construction of Proposition 3.3 (Step 2), in d=2.

Implements literally: homothety H, supply targets s_R,s_B, orthogonal O, similarity Phi,
outer ray points P_a,P_b, connectors [s_R,P_a],[s_B,P_b], radial segments [P_a,a_copy],[P_b,b_copy],
waypoints with step < c0 r/10, then nearest-predecessor colouring of every planted point.

Two insertion orders are compared:
  LITERAL : each route *including its supply site* is planted just before its own gate
            (main.tex l.403 "placing the a-route waypoints (from s_R through P_a to Phi(W_a)) just before a_copy").
  FIXED   : both supply sites planted first (s_R then s_B), routes (without supplies) just before their gates.
Prints, for each receiving configuration and each reference birth order, the number of wrong colours
and the first wrong decision.
"""
import numpy as np, sys

d = 2
def unit(v): return v / np.linalg.norm(v)
def rot(t): return np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])

# ---- template (reference) in template coordinates, o = 0, rho_K = 1 ----
o = np.zeros(2); rhoK = 1.0
tha, thb = np.deg2rad(135), np.deg2rad(225)
ua_t, ub_t = np.array([np.cos(tha), np.sin(tha)]), np.array([np.cos(thb), np.sin(thb)])
A_t, B_t = 2.0 * ua_t, 2.0 * ub_t                    # gates (outside K)
V1, XI = 0.95 * ua_t, 0.5 * ua_t                       # i-chain inside: a -> V1 -> XI
W1, XJ = 0.95 * ub_t, 0.5 * ub_t                       # j-chain inside: b -> W1 -> XJ
Y0 = np.array([0.0, 0.0])                             # non-chain inside site, planted last
parent = {'V1': 'a', 'XI': 'V1', 'W1': 'b', 'XJ': 'W1'}
tpos = {'a': A_t, 'b': B_t, 'V1': V1, 'XI': XI, 'W1': W1, 'XJ': XJ, 'Y0': Y0}
Dmax = max(np.linalg.norm(tpos[c] - tpos[p]) for c, p in parent.items())
kappa = np.linalg.norm(ub_t - ua_t) / 2
M = 5.0
assert M > max(np.linalg.norm(A_t), np.linalg.norm(B_t)) + 1 and M * kappa > rhoK + Dmax + 1
lam = 1 / (100 * d)
h = 1e-4
assert h * M < lam / 8

ORDERS = {
    'a,b,V1,W1,XI,XJ': ['a', 'b', 'V1', 'W1', 'XI', 'XJ'],
    'b,a,W1,V1,XJ,XI': ['b', 'a', 'W1', 'V1', 'XJ', 'XI'],
    'a,V1,b,W1,XI,XJ': ['a', 'V1', 'b', 'W1', 'XI', 'XJ'],
    'b,W1,a,V1,XJ,XI': ['b', 'W1', 'a', 'V1', 'XJ', 'XI'],
}
COLOUR = {'a': 'R', 'V1': 'R', 'XI': 'R', 'b': 'B', 'W1': 'B', 'XJ': 'B', 'Y0': None}


def check_template():
    # the template must be a valid reference: each chain vertex's nearest earlier template site is its parent,
    # and (paper's requirement) strictly nearer than every earlier site of the other chain
    for oname, order in ORDERS.items():
        for k, v in enumerate(order):
            if v in parent:
                earlier = order[:k]
                dpar = np.linalg.norm(tpos[v] - tpos[parent[v]])
                for w in earlier:
                    if w != parent[v]:
                        assert np.linalg.norm(tpos[v] - tpos[w]) > dpar, (oname, v, w)
check_template()


def build(R, Bp, extra):
    r = np.linalg.norm(Bp - R); m = (R + Bp) / 2; e = (Bp - R) / r
    c = np.full(d, 0.5)
    Hm = lambda x: (1 - lam * r) * x + lam * r * c
    sR, sB, mp = Hm(0.7 * R + 0.3 * Bp), Hm(0.3 * R + 0.7 * Bp), Hm(m)
    # orthogonal O with O((ub-ua)/|ub-ua|) = e  (rotation in d=2)
    w = unit(ub_t - ua_t)
    O = rot(np.arctan2(e[1], e[0]) - np.arctan2(w[1], w[0]))
    va, vb = O @ ua_t, O @ ub_t
    Phi = lambda y: mp + h * r * (O @ (y - o))
    Pa, Pb = mp + h * r * M * va, mp + h * r * M * vb
    acopy, bcopy = Phi(A_t), Phi(B_t)
    # clearances (paper's list) and c0
    old = np.array([p for p, _ in extra] + [R, Bp])
    c_list = [0.09, 2 * h * rhoK * kappa, h * (Dmax + 1), h * (np.linalg.norm(A_t) - rhoK), h * (np.linalg.norm(B_t) - rhoK)]
    c0 = min(c_list); step = c0 * r / 10 * 0.99
    def seg(p, q, include_start):
        n = int(np.ceil(np.linalg.norm(q - p) / step))
        ts = np.arange(0 if include_start else 1, n + 1) / n
        return [p + t * (q - p) for t in ts]
    # a-route: s_R -> P_a -> (towards) a_copy, a_copy itself excluded
    a_conn = seg(sR, Pa, True)          # starts with s_R itself
    a_rad = seg(Pa, acopy, False)[:-1]
    b_conn = seg(sB, Pb, True)
    b_rad = seg(Pb, bcopy, False)[:-1]
    return dict(r=r, sR=sR, sB=sB, a_route=a_conn + a_rad, b_route=b_conn + b_rad,
                Phi=Phi, acopy=acopy, bcopy=bcopy, c0=c0)


def replay(R, Bp, extra, order, mode):
    g = build(R, Bp, extra)
    pts, cols = [p for p, _ in extra] + [R, Bp], [cl for _, cl in extra] + ['R', 'B']
    plan = []   # (name, position, intended colour)
    if mode == 'FIXED':
        plan += [('supply s_R', g['sR'], 'R'), ('supply s_B', g['sB'], 'B')]
        aroute, broute = g['a_route'][1:], g['b_route'][1:]
    else:
        aroute, broute = g['a_route'], g['b_route']
    for name in order:
        if name == 'a':
            plan += [('a-route[%d]%s' % (k, ' (=s_R)' if (k == 0 and mode == 'LITERAL') else ''), p, 'R') for k, p in enumerate(aroute)]
            plan.append(('gate a', g['acopy'], 'R'))
        elif name == 'b':
            plan += [('b-route[%d]%s' % (k, ' (=s_B)' if (k == 0 and mode == 'LITERAL') else ''), p, 'B') for k, p in enumerate(broute)]
            plan.append(('gate b', g['bcopy'], 'B'))
        else:
            plan.append((name, g['Phi'](tpos[name]), COLOUR[name]))
    plan.append(('Y0', g['Phi'](Y0), None))
    P = np.array(pts, dtype=float)
    cap = len(P) + len(plan)
    buf = np.zeros((cap, d)); buf[:len(P)] = P; n = len(P)
    CODE = {'R': 0, 'B': 1}; NAME = 'RB'
    Carr = np.full(cap, -1, dtype=np.int8); Carr[:len(P)] = [CODE[x] for x in cols]
    wrong = []
    for name, p, want in plan:
        dd = np.sum((buf[:n] - p) ** 2, axis=1)
        k = int(np.argmin(dd)); got = NAME[Carr[k]]
        if want is not None and got != want:
            dsame = np.sqrt(dd[Carr[:n] == CODE[want]].min()) / g['r'] if len(wrong) < 1 else float('nan')
            wrong.append((name, got, want, np.sqrt(dd[k]) / g['r'], dsame))
        buf[n] = p; Carr[n] = CODE[got]; n += 1   # point takes the colour it actually inherits
    return len(plan), wrong


if __name__ == '__main__':
    configs = {
        'global (closest pair, r=0.2)': (np.array([0.40, 0.50]), np.array([0.60, 0.50]), []),
        'local 0.9r margins (r=0.2)': (np.array([0.40, 0.50]), np.array([0.60, 0.50]),
                                       [(np.array([0.40, 0.68]), 'B'), (np.array([0.60, 0.32]), 'R')]),
        'boundary pair (r=0.05)': (np.array([0.0, 0.0]), np.array([0.05, 0.0]), []),
    }
    sel = sys.argv[1:] and [list(configs)[int(sys.argv[1])]] or list(configs)
    for cname in sel:
        R, Bp, extra = configs[cname]
        for oname, order in ORDERS.items():
            for mode in ('LITERAL', 'FIXED'):
                npl, wrong = replay(R, Bp, extra, order, mode)
                first = ('first wrong: %s got %s (want %s); nearest wrong-colour site %.4f r, nearest right-colour %.4f r'
                         % wrong[0]) if wrong else ''
                print('%-30s order %-17s %-7s planted %6d  wrong %6d  %s' % (cname, oname, mode, npl, len(wrong), first), flush=True)
