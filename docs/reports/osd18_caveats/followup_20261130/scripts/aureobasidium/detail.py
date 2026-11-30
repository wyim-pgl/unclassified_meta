import csv, gzip, re, subprocess
from collections import Counter, defaultdict
from pathlib import Path
from unclassified_meta import manifest
from unclassified_meta.io_utils import read_fasta
D=Path('/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18/caveat_followup_aureobasidium')
O=D/'details'; manifest.begin(O,'fungal fragment evidence details')
def rows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def save(name, vals):
    with (O/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(vals[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(vals)
refs=rows(D/'reference_input.tsv')
rr=list(D.joinpath('results_by_sample').iterdir())
sam_sums=[]; marker=[]; all_expected=rows(D/'summary/aureobasidium_sample_support.tsv')
manifest.verify(D/'summary'); manifest.verify(D/'refs')
names={}
with (D/'refs/fungi.ITS.fna').open() as f:
    for line in f:
        if line.startswith('>'):
            acc,g,*_=line[1:].split(); names[acc]=g
features=defaultdict(list)
for r in rows(D/'spacer_coordinates.tsv'):
    features[r['accession']].append((r['feature'],int(r['start']),int(r['end'])))
def keep(t):
    _,_,bs,ident,length,qlen,qs,qe,*_=t
    return float(ident)>=95 and abs(int(qe)-int(qs))+1>=max(75,.8*int(qlen))
for s in sorted([p.name for p in rr],key=lambda k:int(k.split('_')[0])):
    old=next(r for r in all_expected if r['sample']==s and r['scope']=='all')
    raw=D/'alignments'/s
    hits=defaultdict(list); anchors={}
    for ref in refs:
        acc,g=ref['accession'],ref['genus']
        with (raw/(acc+'.sam')).open() as f:
            for line in f:
                if line.startswith('@'): continue
                q,flag,c,left,mq,cigar,_,_,_,seq,_,*tags=line.rstrip().split('\t')
                flag=int(flag)
                if flag&(4|256|2048): continue
                tags={tag.split(':',2)[0]:tag.split(':',2)[2] for tag in tags}
                if len(seq)<75 or int(tags['NM'])>0.05*len(seq): continue
                v=int(tags['AS']); hits[q].append((v,g))
                if acc=='GCF_000721785.1' and int(mq)>=20 and int(tags.get('XS',-99999))<v:
                    length=sum(int(n) for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cigar) if op in 'MDN=X')
                    left=int(left)-1
                    anchors[q]=(v,c,left,left+length,bool(flag&16))
    counts=Counter()
    for r in rows(D/'selected'/s/'fragments.tsv'):
        qq=[r['fragment']+'_1',r['fragment']+'_2']
        labels=[]; locations=[]
        for q in qq:
            if not hits[q]:continue
            best=max(v for v,g in hits[q])
            labels.append({g for v,g in hits[q] if v==best})
            if q in anchors and anchors[q][0]==best: locations.append(anchors[q])
        if not labels or any(g!={'Aureobasidium'} for g in labels):continue
        counts['target_only']+=1
        counts['one_end' if len(labels)==1 else 'two_ends']+=1
        if len(locations)==2:
            counts['both_anchored']+=1
            _,ch1,l1,r1,rev1=locations[0]; _,ch2,l2,r2,rev2=locations[1]
            if ch1==ch2 and rev1!=rev2 and (l1<=l2 if not rev1 else l2<=l1) and max(r1,r2)-min(l1,l2)<=1000:
                counts['inward_same_scaffold_1kb']+=1
    assert counts['target_only']==int(old['genome_target_only'])
    sam_sums.append({'sample':s,**{k:counts[k] for k in ['target_only','one_end','two_ends','both_anchored','inward_same_scaffold_1kb']}})
    eligible=defaultdict(list)
    with (raw/'its.tsv').open() as f:
        for line in f:
            parts=line.strip().split('\t')
            if keep(parts): eligible[parts[0]].append(parts)
    chosen={q for q,v in eligible.items() if {names[t[1]] for t in v if float(t[2])==max(float(x[2]) for x in v)}=={'Aureobasidium'}}
    assert len({q.split('_')[0] for q in chosen})==int(old['its_target_only'])
    if not chosen:continue
    tmp=O/(s+'_marker_queries.fa')
    with tmp.open('w') as f:
        for q,seq in read_fasta(D/'selected'/s/'mates.fa.gz'):
            if q in chosen:f.write('>'+q+'\n'+seq+'\n')
    res=subprocess.run(['blastn','-task','megablast','-query',str(tmp),'-db',str(D/'refs/ITS'),'-word_size','22','-dust','yes','-perc_identity','95','-qcov_hsp_perc','80','-max_target_seqs','50000','-max_hsps','1','-outfmt','6 qseqid saccver bitscore pident length qlen qstart qend sstart send'],check=True,capture_output=True,text=True)
    new=defaultdict(list)
    for line in res.stdout.splitlines():
        a=line.split('\t')
        if keep(a):new[a[0]].append(a)
    for q,vals in sorted(new.items()):
        top=max(float(a[2]) for a in vals)
        its=[a for a in vals if float(a[2])==top]
        assert all(names[a[1]]=='Aureobasidium' for a in its)
        covered=[]; features_touched=set()
        for a in its:
            left,right=sorted(map(int,a[8:10])); left-=1
            spacer_bp=0
            for feature,start,end in features[a[1]]:
                overlap=max(0,min(right,end)-max(left,start))
                if overlap:features_touched.add(feature);spacer_bp+=overlap
            covered.append(spacer_bp)
        other=[float(a[2]) for a in vals if names[a[1]]!='Aureobasidium']
        marker.append(dict(sample=s,mate=q.split('_')[1],top_accessions=len(its),best_bits=top,best_other_genus_bits=max(other) if other else '',
                           min_top_identity_pct=min(float(a[3]) for a in its),min_top_query_bases=min(abs(int(a[7])-int(a[6]))+1 for a in its),
                           min_annotated_spacer_bp=min(covered),max_annotated_spacer_bp=max(covered),spacer_features=','.join(sorted(features_touched))))
summary=dict(sample='ALL',**{k:sum(r[k] for r in sam_sums) for k in sam_sums[0] if k!='sample'})
sam_sums.append(summary)
assert sum(int(r['its_target_only']) for r in all_expected if r['sample']!='ALL' and r['scope']=='all')==4
save('aureobasidium_mate_geometry.tsv',sam_sums);save('aureobasidium_its_spacer.tsv',marker)
manifest.seal(O,['aureobasidium_mate_geometry.tsv','aureobasidium_its_spacer.tsv'],{'step':'genus-selected fragment geometry and annotated spacer overlap','script_sha256':manifest.sha256(__file__),'feature_sha256':manifest.sha256(D/'spacer_coordinates.tsv'),'public_genbank_sha256':(D/'public_annotation.sha256').read_text().strip().split()[0],'parent_manifest':manifest.sha256(D/'summary/MANIFEST.json')})
manifest.verify(O)
