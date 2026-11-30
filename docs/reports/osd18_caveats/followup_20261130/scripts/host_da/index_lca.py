"""Index DNA fragments at the published LCA genus rank and reproduce every source count."""
import gzip
import json
import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path

import pandas as pd

from unclassified_meta import manifest
from unclassified_meta.extract import centrifuge_reads
from unclassified_meta.taxa import RANK_NAMES, Taxonomy
from unclassified_meta.io_utils import staged

root = Path(sys.argv[1]).resolve()
sample = sys.argv[2]
out = Path(sys.argv[3]).resolve() / sample
source = root / 'DNA/taxa_G_lca_ptx'
rec = manifest.verify(source, required=['counts.tsv', 'features.tsv', 'ledger.tsv'])
assert rec['assignment'] == 'lca' and rec['namespace'] == 'cfr_core_nt_20251008'
assert set(rec['dropped_lineages']) == {'metazoa', 'viridiplantae'}
nodes = root.parent / 'osd_taxonomy/cfr_core_nt.nodes.dmp'
assert manifest.sha256(nodes) == rec['nodes_sha256']
tax = Taxonomy(nodes)
assert tax.rank['33208'] and tax.rank['33090']

def read_table(name):
    return pd.read_csv(source / name, sep='\t', comment='#')

ledger = read_table('ledger.tsv').set_index('sample', verify_integrity=True).loc[sample]
assert ledger.min_score == 0 and ledger.min_hitlen == 25
features = read_table('features.tsv').set_index('feature_id', verify_integrity=True)
counts = read_table('counts.tsv').set_index('feature_id', verify_integrity=True)[sample]
nonzero = counts[counts > 0]
expected = dict(zip(features.loc[nonzero.index, 'accession'].astype(str), nonzero.astype(int)))
manifest.begin(out, 'lca-fragment-index')
class_counts = Counter()
report = Path(ledger.source)

@lru_cache(maxsize=250000)
def kept_genus(candidates):
    lca = candidates[0] if len(candidates) == 1 else tax.lca(list(candidates))
    path = tax.path(lca) if lca is not None else ()
    if '33208' in path or '33090' in path:
        return '0'
    return next((t for t in path if tax.rank.get(t) in RANK_NAMES['G']), '0')

total = 0
with staged(out / 'genus_by_pair.tsv.gz') as tmp:
    with gzip.open(tmp, 'wt', compresslevel=1) as dest:
        dest.write('readID\tgenus_taxid\n')
        for rid, status, taxids in centrifuge_reads(report, ledger.min_score, ledger.min_hitlen):
            genus = kept_genus(tuple(sorted(taxids))) if status == 2 else '0'
            dest.write(f'{rid}\t{genus}\n')
            class_counts[genus] += 1
            total += 1
class_counts.pop('0', None)
assert total == ledger.input_fragments and class_counts == expected, (sample, total)
manifest.seal(out, ['genus_by_pair.tsv.gz'], {
    'step': 'lca-fragment-index', 'sample': sample, 'fragments': total,
    'source_report': str(report), 'report_sha256': manifest.sha256(report),
    'source_table_seal': manifest.sha256(source / 'MANIFEST.json'),
    'executed_script_sha256': manifest.sha256(__file__),
    'min_score': int(ledger.min_score), 'min_hitlen': int(ledger.min_hitlen),
})
print(sample, total, sum(class_counts.values()), flush=True)
