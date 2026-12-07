import glob, math, collections, statistics as st
kmax = {65536: 5, 524288: 6, 4194304: 8}
res = collections.defaultdict(list)
for f in glob.glob('out/*.txt'):
    cfg, N, sd = f.split('/')[-1][:-4].split('_'); N = int(N)
    rows = [tuple(map(int, l.split())) for l in open(f)]
    pts = [(k, math.log2(c)) for k, c in rows if 3 <= k <= kmax[N] and c > 0]
    if len(pts) < 2: continue
    mx = sum(k for k, _ in pts)/len(pts); my = sum(y for _, y in pts)/len(pts)
    sl = sum((k-mx)*(y-my) for k, y in pts)/sum((k-mx)**2 for k, _ in pts)
    res[(cfg, N)].append(sl)
print('cfg      N        runs  mean_slope  sd     se    (k range 3..kmax)')
for key in sorted(res):
    v = res[key]
    sd = st.stdev(v) if len(v) > 1 else float('nan')
    print('%-7s %8d %4d   %.4f   %.4f  %.4f  k<=%d' % (key[0], key[1], len(v), st.mean(v), sd, sd/math.sqrt(len(v)), kmax[key[1]]))
# common-range comparison at largest N: slope over k=5..8 (away from seed scale)
print('-- N=4194304, slope over k=5..8 only')
for cfg in ['far', 'close', 'diag', 'corner']:
    v = []
    for f in glob.glob('out/%s_4194304_*.txt' % cfg):
        rows = [tuple(map(int, l.split())) for l in open(f)]
        pts = [(k, math.log2(c)) for k, c in rows if 5 <= k <= 8 and c > 0]
        if len(pts) < 2: continue
        mx = sum(k for k, _ in pts)/len(pts); my = sum(y for _, y in pts)/len(pts)
        v.append(sum((k-mx)*(y-my) for k, y in pts)/sum((k-mx)**2 for k, _ in pts))
    if len(v) > 1: print('%-7s runs=%d mean=%.4f sd=%.4f se=%.4f' % (cfg, len(v), st.mean(v), st.stdev(v), st.stdev(v)/math.sqrt(len(v))))
