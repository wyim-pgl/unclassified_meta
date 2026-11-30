import csv, re, sys
from collections import Counter, defaultdict
from pathlib import Path
from unclassified_meta import manifest

d, sample = Path(sys.argv[1]), sys.argv[2]
ref, raw, dest = d/'refs', d/'alignments'/sample, d/'results_by_sample'/sample
sel = d/'selected'/sample
selection=manifest.verify(sel,required=['fragments.tsv'])
def read(path):
    with path.open() as f: return list(csv.DictReader(f, delimiter='\t'))
def save(path, cols, data):
    with path.open('w') as f:
        w=csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(cols); w.writerows(data)
genomes=read(d/'reference_input.tsv')
ids={x['fragment']:x for x in read(sel/'fragments.tsv')}
assert selection['fragments']==len(ids)
def mate_call(l):
    if not l: return 'no_hit'
    val=max(v for _,v in l)
    labels={g for g,v in l if v==val}
    if 'Aureobasidium' not in labels: return 'other_only'
    return 'target_only' if len(labels)==1 else 'target_other_tie'
def pair_call(a,b):
    s={a,b}-{'no_hit'}
    if not s: return 'no_qualifying_hit'
    if 'target_other_tie' in s: return 'includes_cross_genus_tie'
    if len(s)>1: return 'mates_disagree'
    return 'target_only' if 'target_only' in s else 'other_only'

genome_hits=defaultdict(list); anchor={}
for genome in genomes:
    acc,genus=genome['accession'],genome['genus']
    with (raw/f'{acc}.sam').open() as f:
        for line in f:
            if line.startswith('@'): continue
            q, flag, pos, start, mapq, cigar, _, _, _, seq, _, *tags = line.rstrip().split('\t')
            if int(flag)&(4|256|2048): continue
            opt=dict((s.split(':',2)[0], s.split(':',2)[2]) for s in tags)
            length=len(seq)
            if length<75 or int(opt['NM'])>0.05*length: continue
            score=int(opt['AS'])
            genome_hits[q].append((genus,score))
            if acc=='GCF_000721785.1' and int(mapq)>=20 and int(opt.get('XS',-99999)) < score:
                span=sum(int(n) for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cigar) if op in 'MDN=X')
                left=int(start)-1
                anchor[q]=(score,pos,left,left+span)
marker_names={}
with (ref/'fungi.ITS.fna').open() as f:
    for line in f:
        if line.startswith('>'):
            acc,genus,*_=line[1:].split()
            marker_names[acc]=genus
its_hits=defaultdict(list)
with (raw/'its.tsv').open() as f:
    for line in f:
        q,acc,score,ident,length,qlen,qs,qe=line.rstrip().split('\t')
        aligned=abs(int(qe)-int(qs))+1
        if aligned>=75 and aligned >= .8*int(qlen) and float(ident)>=95:
            its_hits[q].append((marker_names[acc],float(score)))
manifest.begin(dest,'Aureobasidium independent alignments')
groups=Counter(); coords=set()
for fragment,row in ids.items():
    qs=[fragment+'_1',fragment+'_2']
    genome=pair_call(*(mate_call(genome_hits[q]) for q in qs))
    marker=pair_call(*(mate_call(its_hits[q]) for q in qs))
    anchor_eligible=False
    if genome=='target_only':
        for q in qs:
            if q not in anchor: continue
            score,contig,left,right=anchor[q]
            if score==max(v for g,v in genome_hits[q]):
                coords.add((contig,left,right,row["exclude"])); anchor_eligible=True
    groups[genome,marker,row['host_category'],row['exclude'],int(anchor_eligible)]+=1
assert sum(groups.values())==len(ids)
save(dest/'counts.tsv',['sample','genome_call','its_call','host_category','host_exclude','anchored_target_fragment','fragments'],
      [(sample,*g,n) for g,n in sorted(groups.items())])
save(dest/'anchor_intervals.tsv',['reference_sequence','start_zero_based','end_exclusive','host_exclude'],sorted(coords))
manifest.seal(dest,['counts.tsv','anchor_intervals.tsv'],{'sample':sample,'fragments':len(ids),'selected_sha256':manifest.sha256(sel/'MANIFEST.json'),'reference_sha256':manifest.sha256(ref/'MANIFEST.json'),'script_sha256':manifest.sha256(__file__)})
