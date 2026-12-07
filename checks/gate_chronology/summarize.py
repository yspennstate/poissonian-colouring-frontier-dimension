"""Pool the saved rows at each cut. Each threshold uses the same set of runs."""
import csv
from pathlib import Path

with Path("stress.tsv").open() as f:
    rows=list(csv.DictReader(f,delimiter="\t"))
cuts=[4,16,64,256,1024,4096,16384,65536]
seeds=sorted({int(row["seed"]) for row in rows})
if not seeds:
    raise SystemExit("no complete trials")
assert seeds==list(range(290000,290000+len(seeds)))
for seed in seeds:
    series=[r for r in rows if int(r["seed"])==seed]
    assert [int(r["cut"]) for r in series]==cuts
    assert all(int(r["layout"])==(seed-290000)%2 for r in series)
    for name in ("core","unsafe","length_ge_quarter","max_length_in_radii"):
        values=[float(r[name]) for r in series]
        assert all(a>=b for a,b in zip(values,values[1:]))
    for row in series:
        bad=int(row["mismatch"])
        unsafe=int(row["unsafe"])
        assert 0<=bad<=unsafe<=int(row["length_ge_quarter"])<=int(row["core"])
        assert int(row["guarded_mismatch"])==0

print("cut\tcore\tunsafe\tmismatch\tguarded_mismatch\tlength_ge_quarter\tmax_length_in_radii")
for cut in cuts:
    group=[r for r in rows if int(r["cut"])==cut]
    totals=[sum(int(r[name]) for r in group) for name in
            ("core","unsafe","mismatch","guarded_mismatch","length_ge_quarter")]
    longest=max(float(r["max_length_in_radii"]) for r in group)
    print(cut,*totals,longest,sep="\t")
