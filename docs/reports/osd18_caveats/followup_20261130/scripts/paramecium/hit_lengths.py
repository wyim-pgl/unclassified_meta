"""Recover the classifier's longest accepted match for each of the 297 selected fragments."""
import csv,os
from pathlib import Path
from unclassified_meta import manifest

root=Path.cwd().parent
with (root/'samples_DNA.tsv').open() as f: row=list(csv.DictReader(f,delimiter='\t'))[int(os.environ['SLURM_ARRAY_TASK_ID'])-1]
s=row['sample'];d=Path('pairs',s);src=Path(row['classifier_output'])
seal=manifest.verify(d, required=['ids.tsv'])
with (d/'ids.tsv').open() as f: ids={r['readID'].encode():r['pair'] for r in csv.DictReader(f,delimiter='\t')}
from collections import defaultdict
hits=defaultdict(list)
with src.open('rb') as f:
    assert f.readline().split()[:6]==[b'readID',b'seqID',b'taxID',b'score',b'2ndBestScore',b'hitLength']
    for line in f:
        rid,_,tail=line.partition(b'\t')
        if rid in ids:
            name,taxid,score,second,length,*rest=tail.rstrip(b'\n').split(b'\t')
            if name != b'unclassified' and taxid != b'0' and int(length)>=25 and int(score)>=0:
                hits[ids[rid]].append((int(length),int(score),taxid.decode(),name.decode()))
assert set(hits)==set(ids.values())
out=Path('classifier',s);manifest.begin(out,'paramecium-selection-hit-length')
with (out/'hits.tsv').open('w') as f:
    writer=csv.writer(f,delimiter='\t',lineterminator='\n')
    writer.writerow(['pair','longest_classifier_hit','highest_classifier_score','classifier_taxid_seqid'])
    for k,hs in sorted(hits.items()): writer.writerow([k,max(h[0] for h in hs),max(h[1] for h in hs),'|'.join(sorted({h[2]+':'+h[3] for h in hs}))])
gen=manifest.verify(root/'caveat_followup_da/by_read'/s,required=['genus_by_pair.tsv.gz'])
assert manifest.sha256(src)==gen['report_sha256']
manifest.seal(out,['hits.tsv'],{'step':'paramecium-selection-hit-length','selection':manifest.sha256(d/'MANIFEST.json'),'source_sha256':gen['report_sha256'],'script_sha256':manifest.sha256(__file__)})
