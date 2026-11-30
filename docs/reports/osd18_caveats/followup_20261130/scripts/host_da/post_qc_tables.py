"""Apply the common QC exclusion mask to validated LCA fragments, then prepare bacterial DA inputs."""
from pathlib import Path
import pandas as pd
from unclassified_meta import manifest

W = Path('/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18')
RUN = W / 'caveat_followup_da'
BASE = W / 'DNA/taxa_G_lca_ptx'
OLD = W / 'phyto_bact/06_da'
S23 = '3_DNA_P257_H_rep3_S23'
FOCUS = {'Aureobasidium', 'Paramecium', 'Candidatus_Phytoplasma'}

def rd(path, **kwargs):
    return pd.read_csv(path, sep='\t', comment='#', **kwargs)

def write(frame, path):
    frame.to_csv(path, sep='\t', index=False, lineterminator='\n')

m = manifest.verify(BASE, required=['features.tsv','counts.tsv','ledger.tsv'])
features = rd(BASE/'features.tsv').set_index('feature_id', verify_integrity=True)
counts = rd(BASE/'counts.tsv').set_index('feature_id', verify_integrity=True)
ledger = rd(BASE/'ledger.tsv').set_index('sample', verify_integrity=True)
assert m['rank'] == 'G' and m['assignment']=='lca'
assert features.index.equals(counts.index) and set(counts.columns)==set(ledger.index)
bact = features.lineage.str.split(';').map(lambda lineage:'Bacteria' in lineage)
bacterial_before = counts.loc[bact]
rootmeta = rd(W/'meta_DNA.tsv').set_index('sample', verify_integrity=True)
accession = dict(zip(features.accession.astype(str),features.index))
focus = features[features.label.isin(FOCUS)].index
assert len(focus) == len(FOCUS)

# Validate against the exact input snapshots recorded by each published pre-QC fit.
meta_tables = {}
inputs = {str(BASE/'MANIFEST.json'):manifest.sha256(BASE/'MANIFEST.json')}
for variant in ('all','no_S23'):
    d=OLD/('DNA_lca_'+variant)
    prev=manifest.verify(d, required=['metadata.used.tsv','cross_method_concordance.tsv'])
    paths=prev['parameters']
    for filename,h in prev['inputs_sha256'].items():
        assert manifest.sha256(filename)==h,filename
        inputs[filename]=h
    pd.testing.assert_frame_equal(rd(paths['counts']).set_index('feature_id'),bacterial_before)
    meta=rd(d/'metadata.used.tsv').set_index('sample',verify_integrity=True)
    expected = rootmeta.drop(index=S23) if variant=='no_S23' else rootmeta
    pd.testing.assert_frame_equal(meta.sort_index(),expected.sort_index())
    meta_tables[variant] = meta.reset_index()
    inputs[str(d/'MANIFEST.json')]=manifest.sha256(d/'MANIFEST.json')

filtered=counts.copy()
summary=[]
focal_rows=[]
for sample in counts.columns:
    pairdir=RUN/'by_read'/sample
    qcdir=W/'caveat_followup_qc/samples'/sample
    pairrec=manifest.verify(pairdir,required=['genus_by_pair.tsv.gz'])
    qcrec=manifest.verify(qcdir,required=['host_pairs.tsv.gz'])
    for d in (pairdir,qcdir):
        inputs[str(d/'MANIFEST.json')]=manifest.sha256(d/'MANIFEST.json')
    pairs=rd(pairdir/'genus_by_pair.tsv.gz',dtype=str).set_index('readID', verify_integrity=True)
    host=rd(qcdir/'host_pairs.tsv.gz',dtype={'readID':str}).set_index('readID', verify_integrity=True)
    assert len(pairs)==ledger.loc[sample,'input_fragments']==pairrec['fragments']
    assert host.index.isin(pairs.index).all() and host['exclude'].isin([0,1]).all()
    ids=host.index[host['exclude'].eq(1)]
    removed=pairs.loc[ids, 'genus_taxid'].value_counts()
    assert sum(removed)==len(ids)
    removed=removed.drop(index='0',errors='ignore')
    assert removed.index.isin(accession).all()
    removed.index=removed.index.map(accession)
    filtered[sample]=counts[sample].sub(removed.reindex(counts.index,fill_value=0))
    assert (filtered[sample]>=0).all()
    summary.append({'sample':sample,'input_fragments':len(pairs),
                    'strict_host_pairs_excluded':len(ids),'input_after_exclusion':len(pairs)-len(ids),
                    'genus_assigned_before':int(counts[sample].sum()),
                    'genus_assigned_after':int(filtered[sample].sum()),
                    'bacterial_genus_before':int(counts.loc[bact,sample].sum()),
                    'bacterial_genus_after':int(filtered.loc[bact,sample].sum())})
    for fid in focus:
        a=int(counts.at[fid,sample]); b=int(filtered.at[fid,sample])
        focal_rows.append({'sample':sample,'feature_id':fid,'genus':features.at[fid,'label'],
                           'fragments_before':a,'strict_host_pairs_excluded':a-b,'fragments_after':b})
    print('validated',sample,len(ids),flush=True)

out=RUN/'tables'
manifest.begin(out,'host-alignment sensitivity')
bacterial=filtered.loc[bact]
bacterial=bacterial.loc[bacterial.sum(axis=1)>0]
write(bacterial.reset_index(),out/'counts.tsv')
feature_out=features.loc[bacterial.index,['label']].assign(parent_feature='').reset_index()
write(feature_out,out/'features.tsv')
for variant,meta in meta_tables.items():
    write(meta,out/('meta_'+variant+'.tsv'))
write(pd.DataFrame(summary),out/'qc_bacterial_depths.tsv')
write(pd.DataFrame(focal_rows),out/'qc_focus_by_sample.tsv')
manifest.seal(out, ['counts.tsv','features.tsv','meta_all.tsv','meta_no_S23.tsv','qc_bacterial_depths.tsv','qc_focus_by_sample.tsv'],
              {'step':'host-alignment sensitivity', 'input_seals_and_hashes':inputs,
               'executed_script_sha256':manifest.sha256(__file__),'assignment':'lca','min_score':0,'min_hitlen':25,
               'genus_taxonomy':m['namespace'],'excluded_rule':'caveat_followup_qc exclude=1'})
