'''
Quick test of find_loci() on made-up p-values and gene positions (no models or data needed).

usage: python test_find_loci.py
'''

import os
import tempfile
import pandas as pd

from agentp import find_loci
from agentp.Static import Paths

GENES = pd.DataFrame([
    (2, 5000000, 5100000, 'A'),     # long gene containing B: C is within 1 Mb of A's end, not of B's
    (2, 5010000, 5020000, 'B'),
    (2, 6090000, 6095000, 'C'),
    (2, 7095000, 7096000, 'D'),     # exactly 1 Mb after C: same locus
    (2, 8096001, 8097000, 'E'),     # 1 Mb + 1 bp after D: new locus
    (10, 8097000, 8098000, 'F'),    # chromosome 10 sorts after 2, never merged with E
    (2, 5050000, 5060000, 'N'),     # not significant
], columns=['chr', 'start', 'end', 'gene_id']).assign(gene_name=lambda d: 'name' + d['gene_id'])

with tempfile.TemporaryDirectory() as tmp:
    Paths.GENE_POSITIONS = f'{tmp}/pos.csv'
    GENES.to_csv(Paths.GENE_POSITIONS, index=False)

    ## version suffixes, a duplicate, a missing p-value, and a gene without a position (X)
    pvals = pd.Series({'F.1': 1e-9, 'E.2': 1e-9, 'D': 1e-9, 'C': 1e-9, 'B': 1e-9, 'A.10': 1e-9, \
                       'A.11': 0.5, 'N': 0.5, 'X': 1e-9, 'M': float('nan')})
    out = f'{tmp}/loci.csv'
    res = find_loci(pvals, out_file=out)
    assert list(res.index) == ['A', 'B', 'C', 'D', 'E', 'F', 'X'], res
    assert list(res['locus'][:6]) == [1, 1, 1, 1, 2, 3] and pd.isna(res.loc['X', 'locus']), res
    assert res.loc['B', ['locus_start', 'locus_end', 'locus_genes']].tolist() == [5000000, 7096000, 4], res
    assert len(pd.read_csv(out)) == 7 and os.path.getsize(out) > 0

    assert list(find_loci(pvals, max_gap=0)['locus'][:6]) == [1, 1, 2, 3, 4, 5]

    ## Bonferroni uses the number of genes with a p-value: 0.05 / 2 here
    assert list(find_loci(pd.Series({'A': 0.025, 'B': 0.026})).index) == ['A']

    ## no significant genes: empty table with the same columns
    none = find_loci(pd.Series({'A': 0.5, 'B': 0.6}))
    assert len(none) == 0 and list(none.columns) == list(res.columns)

print('find_loci: all checks passed')
