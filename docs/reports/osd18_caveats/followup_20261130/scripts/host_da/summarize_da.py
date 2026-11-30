"""Compare the published bacterial three-method fits with their host-QC sensitivity fits."""
import pandas as pd
from pathlib import Path
from unclassified_meta import manifest

root=Path('/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18')
run=root/'caveat_followup_da'
methods=('ancombc2','aldex2','linda')
summary=[]
all_rows=[]
inputs={}
def rd(path):
    return pd.read_csv(path,sep='\t',comment='#')
for subset in ('all','no_S23'):
    comparison={}
    params=None
    metadata=None
    for stage,folder in [('before',root/'phyto_bact/06_da'/('DNA_lca_'+subset)),('after',run/('da_'+subset))]:
        rec=manifest.verify(folder,required=['metadata.used.tsv','cross_method_concordance.tsv','fit_status.tsv'])
        assert tuple(rec['methods'])==methods
        inputs[str(folder/'MANIFEST.json')]=manifest.sha256(folder/'MANIFEST.json')
        checked={s:rec['parameters'][s] for s in ['alpha','formula','reference_level','group','unit','prv_cut','prv_cuts',
                                                   'mc_samples','seed','p_adjust','methods','rand_formula']}
        dfmeta=rd(folder/'metadata.used.tsv')
        if stage=='after':
            assert params==checked
            pd.testing.assert_frame_equal(metadata,dfmeta)
        else:
            params,metadata=checked,dfmeta
        status=rd(folder/'fit_status.tsv')
        primary=status[status.kind.eq('primary')].set_index('method',verify_integrity=True)
        assert set(primary.index)==set(methods) and primary.status.eq('ok').all()
        x=rd(folder/'cross_method_concordance.tsv')
        x=x[x.term.eq('conditionmacho')].set_index('feature_id',verify_integrity=True)
        comparison[stage]=x

    a,b=comparison['before'],comparison['after']
    for method in methods:
        frame=a[['label','q_'+method,'effect_'+method]].join(b[['label','q_'+method,'effect_'+method]],how='outer',lsuffix='_before',rsuffix='_after')
        paired=frame.dropna(subset=['label_before','label_after'])
        assert paired.label_before.eq(paired.label_after).all()
        frame['genus']=frame.label_before.fillna(frame.label_after)
        frame=frame.rename(columns={f'{stat}_{method}_{stage}':f'{stat}_{stage}' for stat in ['q','effect'] for stage in ['before','after']})
        frame=frame.drop(columns=['label_before','label_after'])
        frame['subset']=subset
        frame['samples']=len(metadata)
        frame['method']=method
        frame['term']='conditionmacho'
        all_rows.append(frame.reset_index()[['subset','samples','method','term','feature_id','genus',
                                              'effect_before','q_before','effect_after','q_after']])
        both=frame[['q_before','q_after']].notna().all(axis=1)
        before=frame.q_before.lt(.05); after=frame.q_after.lt(.05)
        summary.append(dict(subset=subset,method=method,both_finite_q=int(both.sum()),
                            significant_before=int(before.sum()),significant_after=int(after.sum()),
                            significant_both_same_sign=int((before&after&(frame.effect_before*frame.effect_after>0)).sum()),
                            before_only_among_tested=int((both&before&~after).sum()),
                            after_only_among_tested=int((both&~before&after).sum())))
target=run/'comparison'
manifest.begin(target,'paired-host-QC-DA')
full=pd.concat(all_rows,ignore_index=True)
assert not full.duplicated(['subset','method','feature_id']).any()
rows=full[full.genus.eq('Candidatus_Phytoplasma')]
assert len(rows)==6
for name,frame in [('all_bacterial_genus_da.tsv',full),('phytoplasma_host_qc_da.tsv',rows),('da_significance_counts.tsv',pd.DataFrame(summary))]:
    frame.to_csv(target/name,sep='\t',index=False,na_rep='NA')
manifest.seal(target,['all_bacterial_genus_da.tsv','phytoplasma_host_qc_da.tsv','da_significance_counts.tsv'],
              {'step':'paired host-QC DA','inputs_sha256':inputs,'executed_script_sha256':manifest.sha256(__file__)})
print(rows.to_string(index=False))
