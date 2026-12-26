# A deterministic Hausdorff dimension for the frontier in Poissonian colouring

Zenodo: [doi:10.5281/zenodo.24913203](https://doi.org/10.5281/zenodo.24913203) (all versions).

Yitzchak Shmalo

`main.tex` and [`main.pdf`](main.pdf) are the paper. The other folders hold the numerical checks of Section 6:

- `code/paired_frontiers.cpp`, `code/summarize_pairs.py`, `data/paired_frontiers.csv`, `data/paired_summary.txt`: planar box-count slopes of the two-colour frontier and of the union of cut clans, and the paired comparison with reversed early rain.
- `code/check_transfer.py`, `code/check_gate_edges.py`, `data/transfer_check.txt`, `data/gate_edges.txt`: exact checks of the finite-chain transfer and of the gate edges.
- `checks/four_placements/`: simulation of the four seed placements of Table 1 (`pc.cpp`, compile with `g++ -O2`; the job list, the analysis script and its output `analysis.txt`).
- `checks/gates_locality/`, `checks/gate_chronology/`, `checks/gate_templates/`: exact-arithmetic checks of the two-gate construction, and the shared-rain disk-localization simulations, with their outputs.
- `checks/supply_order/`: a replay of the construction of Proposition 3.3 that plants every point and checks its nearest earlier site, for the insertion order used in the proof (supply sites first) and for other orders.
