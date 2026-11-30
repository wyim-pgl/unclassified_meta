"""Recover both original mates for every assigned ciliate fragment and check agreement with the sealed genus table."""
import csv, gzip, itertools, os, sys
from pathlib import Path
from unclassified_meta import manifest

w=Path.cwd().parent
with (w/'samples_DNA.tsv').open() as fh:
    sample=list(csv.DictReader(fh,delimiter='\t'))[int(os.environ['SLURM_ARRAY_TASK_ID'])-1]
s=sample['sample']; d=Path('pairs',s); idx=w/'caveat_followup_da/by_read'/s; counts=w/'DNA/taxa_G_lca_ptx'
manifest.begin(d, 'extract-paramecium-pairs')
seal=manifest.verify(idx,required=['genus_by_pair.tsv.gz'])
ref=manifest.verify(counts,required=['counts.tsv'])
assert seal['source_table_seal']==manifest.sha256(counts/'MANIFEST.json')
assert seal['source_report']==sample['classifier_output'] and seal['min_hitlen']==25 and seal['min_score']==0
with (counts/'counts.tsv').open() as fh:
    expected,=[int(r[s]) for r in csv.DictReader(fh,delimiter='\t') if r['feature_id']=='cfr_core_nt_20251008|5884|G']
with gzip.open(idx/'genus_by_pair.tsv.gz','rt') as fh:
    ids={r['readID'] for r in csv.DictReader(fh,delimiter='\t') if r['genus_taxid']=='5884'}
assert len(ids)==expected
def records(fh):
    while line:=fh.readline():
        seq,separator,quals=[fh.readline().rstrip() for _ in range(3)]
        assert line.startswith(b'@') and separator.startswith(b'+') and len(seq)==len(quals)
        yield line.split()[0][1:].decode().removesuffix('/1').removesuffix('/2'), seq.decode()

digests={}
names=set(); n=0
with gzip.open(sample['r1'],'rb') as r1,gzip.open(sample['r2'],'rb') as r2, (d/'mates.fa').open('w') as output, (d/'ids.tsv').open('w') as idout:
    idout.write('pair\treadID\n')
    for i,(a,b) in enumerate(itertools.zip_longest(records(r1),records(r2)),start=1):
        assert a[0]==b[0]
        if a[0] in ids:
            assert a[0] not in names
            names.add(a[0]); name=f"{s}__{len(names):03d}"; idout.write(f"{name}\t{a[0]}\n")
            output.write(f">{name}/1\n{a[1]}\n>{name}/2\n{b[1]}\n")
        n=i
assert names==ids and n==seal['fragments']
for path in [Path(sample['r1']),Path(sample['r2']),idx/'MANIFEST.json',counts/'MANIFEST.json',w/'samples_DNA.tsv',Path(__file__)]:
    digests[str(path)]=manifest.sha256(path)
manifest.seal(d,['mates.fa','ids.tsv'],{'step':'extract-paramecium-pairs','sample':s,'pairs':len(names),'raw_total':n,'inputs_sha256':digests})
print(s, len(names), 'of', n, flush=True)
