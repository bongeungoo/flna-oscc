"""Reproduce the depth-matched cell set of Fig. 2C (4,423 FLNA-high and 4,423 FLNA-low tumor cells).

Rule (Methods 2.2): total counts of the 13,897 tumor cells are divided into 20 quantile bins; within each bin,
all cells of the smaller subgroup are retained and the same number is drawn at random without replacement from
the larger subgroup (NumPy random generator, seed 0). Run from the deposit root:
    python scripts/tables/depth_matching_seed0.py
"""
import numpy as np, pandas as pd
cells = pd.read_csv('single_cell/copy_number/cnv_scores_all_cells.csv', index_col=0)
tum = cells[cells.lineage == 'Tumor']
rng = np.random.default_rng(0)
bins = pd.qcut(tum.total_counts, 20, duplicates='drop')
keep = []
for _, b in tum.groupby(bins, observed=True):
    hi = b.index[b.FLNA_group == 'high'].to_numpy(); lo = b.index[b.FLNA_group == 'low'].to_numpy()
    k = min(len(hi), len(lo))
    keep += list(rng.choice(hi, k, replace=False)) + list(rng.choice(lo, k, replace=False))
ref = pd.read_csv('single_cell/lineage_and_subgroups/Fig2C_matched_cells.csv', index_col=0)
same = set(keep) == set(ref.index)
print('matched cells: %d (high %d, low %d); identical to Fig2C_matched_cells.csv: %s'
      % (len(keep), (tum.loc[keep].FLNA_group == 'high').sum(), (tum.loc[keep].FLNA_group == 'low').sum(), same))
