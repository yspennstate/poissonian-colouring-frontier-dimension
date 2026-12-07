"""Average the finite-resolution slopes, keeping the two prefix orders paired."""
import csv
import math
from pathlib import Path
import statistics

data = Path(__file__).resolve().parents[1] / 'data' / 'paired_frontiers.csv'
rows = {}
with data.open() as stream:
    for row in csv.DictReader(stream):
        key = (int(row['trial']), int(row['sites']), int(row['boxes_per_side']))
        assert key not in rows
        rows[key] = {k: int(row[k]) for k in ('original','reversed','all_clans')}
trials = sorted({key[0] for key in rows})
assert len(trials) == 64 and len(rows) == 64*2*4

for n in (65536,1048576):
    slopes={key: [] for key in ('original','reversed','all_clans','paired difference')}
    for trial in trials:
        pair = {}
        for key in ('original','reversed','all_clans'):
            pair[key]=math.log2(rows[trial,n,64][key]/rows[trial,n,16][key])/2
        for key, value in pair.items():
            slopes[key].append(value)
        slopes['paired difference'].append(pair['original']-pair['reversed'])
    print(f'{n} sites, average of log2(count_64/count_16)/2 over {len(trials)} trials.')
    for key, values in slopes.items():
        mean=statistics.mean(values)
        sd=statistics.stdev(values)
        se=sd/math.sqrt(len(values))
        print(f'{key}: mean {mean:.6f}, seed-to-seed SD {sd:.6f}, MC SE {se:.6f}')
