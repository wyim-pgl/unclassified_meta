"""Summarize independently aligned target pairs and process controls; do not call an organism from short local matches."""
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product
from pathlib import Path
import csv,gzip,json,statistics,sys
from unclassified_meta import manifest

base=Path.cwd();w=base.parent
mode=sys.argv[1]
assert mode in ('masked','unmasked')
resultdir='results' if mode=='masked' else 'unmasked'
out=base/('summary' if mode=='masked' else 'summary_unmasked'); manifest.begin(out,'paramecium-specificity-audit')
groups=['target_post_index','target_older','historical_tetraurelia','other_ciliate','ssu_target','ssu_other','microbe']
targetgroups=set(groups[:3]); decoys={'other_ciliate','ssu_other','microbe'}
allrows={}; input_hashes={}
def seal(d,required):
    rec=manifest.verify(d,required=required)
    input_hashes[str(d/'MANIFEST.json')]=manifest.sha256(d/'MANIFEST.json');return rec

def readtsv(f): return csv.DictReader(f,delimiter='\t')
def write(name,rows):
    fields=list(rows[0])
    with (out/name).open('w') as f:
        wr=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');wr.writeheader();wr.writerows(rows)
@dataclass(frozen=True)
class Hit:
    group:str;subject:str;identity:float; qstart:int;qend:int;sstart:int;send:int;bits:float;qlen:int
    @property
    def n(self): return self.qend-self.qstart+1
    @property
    def cover(self): return self.n/self.qlen
    def supports(self,strict): return ((self.n>=60 and self.identity>=95 and self.cover>=.9) if strict else (self.identity>=90 and self.cover>=.8))
hits=defaultdict(list)
need=set(); query_seqs={}
ref=base/'refs/blast'; reference_record=seal(ref,['controls.fa','subjects.tsv.gz'])
for g in groups:
    d=base/resultdir/g;seal(d,['alignments.tsv'])
    for r in csv.reader((d/'alignments.tsv').open(),delimiter='\t'):
        q,subject,pid,_,qs,qe,ss,se,_,b,qlen=r
        hits[q].append(Hit(g,subject,float(pid),int(qs),int(qe),int(ss),int(se),float(b),int(qlen)))
        need.add(subject)
with gzip.open(ref/'subjects.tsv.gz','rt') as f:
    subjects={r['subject']:(r['accession'],r['source'],r['label']) for r in readtsv(f) if r['subject'] in need}
def accession(h):return subjects.get(h.subject,(h.subject,h.subject.split('__')[0],h.subject))[0]
def sample(d):return d.name
def fasta(path):
    with path.open() as f:
        it=iter(f)
        for title in it:
            assert title.startswith('>')
            yield title.strip()[1:],next(it).strip()
for folder in sorted((base/'pairs').iterdir()):
    rec=seal(folder,['ids.tsv','mates.fa']);s=rec['sample']
    hdir=w/'caveat_followup_qc/samples'/s; q=seal(hdir,['host_pairs.tsv.gz','input.sha256'])
    assert q['classifier_pairs_verified']==rec['raw_total']
    checksum={x.split()[1]:x.split()[0] for x in (hdir/'input.sha256').read_text().splitlines()}
    shared=rec['inputs_sha256'].keys()&checksum.keys()
    assert sum('.fastq.gz' in p for p in shared)==2 and all(rec['inputs_sha256'][p]==checksum[p] for p in shared)
    m={r['readID']:r['pair'] for r in readtsv((folder/'ids.tsv').open())}
    cdir=base/'classifier'/s;seal(cdir,['hits.tsv'])
    classifier={r['pair']:r for r in readtsv((cdir/'hits.tsv').open())}
    assert len(m)==rec['pairs'] and set(m.values())==set(classifier)
    for pair in m.values():
        allrows[pair]={'pair':pair,'sample':s,'host_category':'no_host_alignment','human_tier':'none','plant_tier':'none',**classifier[pair]}
    with gzip.open(hdir/'host_pairs.tsv.gz','rt') as f:
        for r in readtsv(f):
            if r['readID'] in m:
                row=allrows[m[r['readID']]]; row.update(host_category=r['category'],human_tier=r['human'],plant_tier=r['plant'])
    query_seqs.update(fasta(folder/'mates.fa'))
control_seq=dict(fasta(ref/'controls.fa'));query_seqs.update(control_seq)
assert len(allrows)==297 and len(query_seqs)==2*297+20
def cognate(x,y):
    if x.group!=y.group or x.subject!=y.subject: return None
    l,r=sorted((x,y),key=lambda h:h.sstart)
    if not(l.send>=l.sstart and r.send<=r.sstart): return None
    span=r.sstart-l.sstart+1
    if span<max(l.n,r.n)*.8 or span>1000: return None
    lo,hi=max(l.sstart,r.send),min(l.send,r.sstart)
    overlap=max(0,hi-lo+1)
    return 'two_distinct_ends' if min(l.n,r.n)-overlap>=20 else 'overlapping_ends'
def score(q,strict):
    hs=hits[q]
    rivals=[h for h in hs if h.group in decoys]
    rival=max((h.bits for h in rivals),default=0)
    target=[h for h in hs if h.group in targetgroups and h.supports(strict)]
    return target,[h for h in target if h.bits>=rival+10]
mates=[];pairs=[];controls=[]
for pair in sorted({q.rsplit('/',1)[0] for q in query_seqs}):
    ctrl=pair.startswith('ctrl_')
    row={'pair':pair} if ctrl else dict(allrows[pair])
    qs=[pair+'/1',pair+'/2']
    for strict,label in [(True,'strict'),(False,'relaxed')]:
        h1,h2=[score(q,strict) for q in qs]
        row[label+'_target_ends']=sum(bool(x[0]) for x in (h1,h2))
        row[label+'_favored_target_ends']=sum(bool(x[1]) for x in (h1,h2))
        concord=set(filter(None,(cognate(a,b) for a,b in product(h1[1],h2[1]))))
        row[label+'_target_geometry']='two_distinct_ends' if 'two_distinct_ends' in concord else ('overlapping_ends' if concord else 'none')
        row[label+'_competition_ends']=sum(any(h.group in decoys and h.supports(strict) for h in hits[q]) for q in qs)
        row[label+'_ssu_ends']=sum(any(h.group in {'ssu_target','ssu_other'} and h.supports(strict) for h in hits[q]) for q in qs)
    for q in qs:
        hs=hits[q]; mate={'pair':pair,'mate':q[-1],'query_bp':len(query_seqs[q])}
        for g in groups:
            subset=[h for h in hs if h.group==g]
            for h in subset:assert h.qlen==mate['query_bp']
            best=max(subset,key=lambda h:(h.bits,h.cover,h.identity),default=None)
            mate[g+'_bits']=best.bits if best else 'NA';mate[g+'_aligned_query_bp']=best.n if best else 'NA';mate[g+'_coverage_pct']=round(best.cover*100,2) if best else 'NA';mate[g+'_identity_pct']=best.identity if best else 'NA';mate[g+'_accession']=accession(best) if best else 'NA'
        if not ctrl: mates.append(mate)
    if ctrl:
        acc=pair.removeprefix('ctrl_'); rows=[r for r in csv.DictReader((base/'refs/genomes/assemblies.tsv').open(),delimiter='\t') if r['assembly']==acc]; g=rows[0]['group'] if rows else acc
        eligible=[[h for h in hits[q] if h.group==g and h.n==h.qlen and h.identity==100] for q in qs]
        matched=any(cognate(a,b)=='two_distinct_ends' for a,b in product(*eligible))
        row.update(expected_group=g,exact_mates=sum(bool(x) for x in eligible),exact_cognate_positive=int(matched)); controls.append(row)
    else:
        for g in groups:
            any_hits=[h for q in qs for h in hits[q] if h.group==g]
            row[g+'_aligned_ends']=sum(any(h.group==g for h in hits[q]) for q in qs)
            row[g+'_strict_ends']=sum(any(h.group==g and h.supports(True) for h in hits[q]) for q in qs)
            row[g+'_relaxed_ends']=sum(any(h.group==g and h.supports(False) for h in hits[q]) for q in qs)
        pairs.append(row)
samples=[]
for s in sorted({r['sample'] for r in pairs},key=lambda x:int(x.split('_')[0])):
    rr=[r for r in pairs if r['sample']==s]
    samples.append({'sample':s,'original_pairs':len(rr),'target_any_local_hit_pairs':sum(any(r[g+'_aligned_ends'] for g in targetgroups) for r in rr),
                    'strict_target_any_end_pairs':sum(r['strict_target_ends']>0 for r in rr),
                    'relaxed_target_any_end_pairs':sum(r['relaxed_target_ends']>0 for r in rr),
                    'strict_two_discriminating_ends':sum(r['strict_target_geometry']=='two_distinct_ends' for r in rr),
                    'strict_ssu_any_end_pairs':sum(r['strict_ssu_ends']>0 for r in rr),
                    'strict_host_pairs':sum(r['host_category'] in ('human_only_strict','plant_only_strict') for r in rr)})
lens=list(map(lambda r:int(r['longest_classifier_hit']),pairs))
assert len(controls)==10
desc={'masking':mode,'pairs':len(pairs),'mates':len(mates),'range_per_sample':[min(r['original_pairs'] for r in samples),max(r['original_pairs'] for r in samples)],
    'strict':'at least 60 aligned query bases, >=95% identity and >=90% query coverage in a single alignment',
    'relaxed':'>=90% identity and >=80% query coverage in a single alignment; no minimum aligned bases',
    'favored':'at least 10 bits above any reported other-ciliate genomic, non-Paramecium SSU or microbial-panel HSP on that mate',
    'two_distinct_ends':'same contig, inward-facing, span <=1000 bp and >=20 distinct aligned query bases on each end',
    'longest_original_hit_bp':[min(lens),statistics.median(lens),max(lens)],
    'host_categories':dict(Counter(r['host_category'] for r in pairs)),
    'genome_any_fragment':sum(any(r[g+'_aligned_ends'] for g in targetgroups) for r in pairs),
    'genome_any_mate':sum(any(r[g+'_bits']!='NA' for g in targetgroups) for r in mates),
    'strict_target_any_end_pairs':sum(r['strict_target_ends']>0 for r in pairs),
    'strict_target_end_count':sum(r['strict_target_ends'] for r in pairs),
    'strict_target_discriminating_pairs':sum(r['strict_target_geometry']=='two_distinct_ends' and r['human_tier'] not in ('plausible','strict_pair') and r['plant_tier'] not in ('plausible','strict_pair') for r in pairs),
    'relaxed_target_any_end_pairs':sum(r['relaxed_target_ends']>0 for r in pairs),
    'relaxed_pairs':[{k:r[k] for k in ['pair','relaxed_target_ends','relaxed_favored_target_ends','relaxed_target_geometry','host_category']} for r in pairs if r['relaxed_target_ends']],
    'per_group':{g:{c:sum(r[g+'_'+c]>0 for r in pairs) for c in ['aligned_ends','strict_ends','relaxed_ends']} for g in groups},
    'all_group_strict_pairs':sum(any(r[g+'_strict_ends'] for g in groups) for r in pairs),
    'process_control_exact_mates':sum(r['exact_mates'] for r in controls),'process_controls_paired_exact':sum(r['exact_cognate_positive'] for r in controls),'silva_reference_subject_counts':reference_record['subject_counts']}
for name in ('refs/genomes','refs/refseq_tetraurelia'):
    folder=base/name; seal(folder,['assemblies.tsv'])
write('pair_evidence.tsv',pairs);write('mate_evidence.tsv',mates);write('sample_evidence.tsv',samples);write('control_evidence.tsv',controls)
(out/'metrics.json').write_text(json.dumps(desc,indent=2)+'\n')
manifest.seal(out,['pair_evidence.tsv','mate_evidence.tsv','sample_evidence.tsv','control_evidence.tsv','metrics.json'],
    {'step':'paramecium-specificity-audit','source_seals':input_hashes,'script_sha256':manifest.sha256(__file__)})
print(json.dumps(desc,indent=2))
