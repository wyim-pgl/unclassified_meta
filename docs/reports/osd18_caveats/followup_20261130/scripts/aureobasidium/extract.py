import csv, gzip, itertools, sys
from pathlib import Path
from unclassified_meta import manifest
from unclassified_meta.io_utils import normalise_read_id

w, out, sample = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
def sheet(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
ix = w/'caveat_followup_da/by_read'/sample
qc = w/'caveat_followup_qc/samples'/sample
rec = manifest.verify(ix, required=['genus_by_pair.tsv.gz'])
manifest.verify(qc, required=['host_pairs.tsv.gz'])
source=w/'DNA/taxa_G_lca_ptx'
manifest.verify(source, required=['counts.tsv'])
assert rec['source_table_seal']==manifest.sha256(source/'MANIFEST.json')
wanted=int(next(r[sample] for r in sheet(source/'counts.tsv') if r['feature_id']=='cfr_core_nt_20251008|5579|G'))
with gzip.open(ix/'genus_by_pair.tsv.gz','rt') as f:
    ids={r['readID'] for r in csv.DictReader(f,delimiter='\t') if r['genus_taxid']=='5579'}
assert len(ids)==wanted
with gzip.open(qc/'host_pairs.tsv.gz','rt') as f:
    hosts={r['readID']:(r['category'],r['exclude']) for r in csv.DictReader(f,delimiter='\t') if r['readID'] in ids}
s=next(r for r in sheet(w/'samples_DNA.tsv') if r['sample']==sample)
manifest.begin(out,'Aureobasidium DNA extraction')
with gzip.open(out/'mates.fa.gz','wt',compresslevel=1) as queries, (out/'fragments.tsv').open('w') as table, gzip.open(s['r1'],'rt') as r1, gzip.open(s['r2'],'rt') as r2:
    table.write("fragment\thost_category\texclude\n")
    seen=set(); total=0
    for b1,b2 in itertools.zip_longest(zip(*[iter(r1)]*4),zip(*[iter(r2)]*4)):
        id1=normalise_read_id(b1[0][1:]); id2=normalise_read_id(b2[0][1:])
        assert id1==id2
        total+=1
        if id1 not in ids: continue
        assert id1 not in seen
        seen.add(id1)
        anon=len(seen)
        category,exclude=hosts.get(id1,('no_listed_alignment','0'))
        table.write(f'{anon}\t{category}\t{exclude}\n')
        for mate,block in enumerate((b1,b2),1):
            queries.write(f'>{anon}_{mate}\n{block[1]}')
    assert total==rec['fragments'] and seen==ids
manifest.seal(out,['mates.fa.gz','fragments.tsv'],{'step':'Aureobasidium DNA extraction','sample':sample,'fragments':wanted,'input_fragments':total,
                 'genus_index_manifest':manifest.sha256(ix/'MANIFEST.json'),'host_manifest':manifest.sha256(qc/'MANIFEST.json')})
