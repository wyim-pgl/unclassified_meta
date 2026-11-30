import csv, math, shutil
from collections import Counter, defaultdict
from pathlib import Path
from unclassified_meta import manifest
from unclassified_meta.io_utils import read_fasta
W=Path('/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18')
D=W/'caveat_followup_aureobasidium'; out=D/'summary'
manifest.begin(out,'Aureobasidium DNA reference comparison')
def read(path):
    with path.open() as f: return list(csv.DictReader(f,delimiter='\t'))
def save(name,table):
    with (out/name).open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(table[0]),delimiter='\t',lineterminator='\n'); writer.writeheader(); writer.writerows(table)
rs=D/'refs'; refseal=manifest.verify(rs)
specs=read(D/'reference_input.tsv')
refs=[]
for r in specs:
    acc=r['accession']; path=rs/(acc+'.fna')
    compressed=next(rs.glob(acc+'_*genomic.fna.gz'))
    size=[len(seq) for _,seq in read_fasta(path)]
    refs.append(dict(reference=acc,organism=r['species'],sequences=len(size),bases=sum(size),download_url=r['url_base']+compressed.name,
                     input_sha256=manifest.sha256(compressed),fasta_sha256=manifest.sha256(path)))
its=rs/'fungi.ITS.fna'; sizes=[len(seq) for _,seq in read_fasta(its)]
refs.append(dict(reference='RefSeq fungal ITS',organism='all fungi',sequences=len(sizes),bases=sum(sizes),download_url='https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Fungi/fungi.ITS.fna.gz',
                 input_sha256=manifest.sha256(rs/'fungi.ITS.fna.gz'),fasta_sha256=manifest.sha256(its)))
save('aureobasidium_references.tsv',refs)
ov=manifest.verify(D/'overlap',required=['accession_overlap.tsv'])
shutil.copyfile(D/'overlap/accession_overlap.tsv',out/'aureobasidium_index_overlap.tsv')
lengths={c:len(s) for c,s in read_fasta(rs/'GCF_000721785.1.fna')}
def breadth(pos):
    coords=defaultdict(list); windows=set()
    for contig,start,end in pos:
        assert 0<=start<end<=lengths[contig]
        coords[contig].append((start,end))
        windows.update((contig,k) for k in range(start//10000,(end-1)//10000+1))
    bp=0
    for intervals in coords.values():
        boundary=-1
        for start,end in sorted(intervals):
            bp+=max(0,end-max(start,boundary)); boundary=max(boundary,end)
    return dict(anchor_scaffolds_touched=len(coords),anchor_10kb_windows_touched=len(windows),anchor_nonoverlapping_bp=bp,reference_scaffolds=len(lengths),
                reference_10kb_windows=sum(math.ceil(n/10000) for n in lengths.values()),reference_bases=sum(lengths.values()))
meta={r['sample']:r for r in read(W/'meta_DNA.tsv')}
seals={}; splits=[]; breadth_rows=[]; sums=[]; all_intervals=defaultdict(set)
states=['target_only','other_only','includes_cross_genus_tie','mates_disagree','no_qualifying_hit']
for s,lab in sorted(meta.items(),key=lambda i:int(i[0].split('_')[0])):
    directory=D/'results_by_sample'/s
    rec=manifest.verify(directory,required=['counts.tsv','anchor_intervals.tsv'])
    assert rec['sample']==s and rec['reference_sha256']==manifest.sha256(rs/'MANIFEST.json')
    seals[str(directory/'MANIFEST.json')]=manifest.sha256(directory/'MANIFEST.json')
    selection=D/'selected'/s
    seals[str(selection/'MANIFEST.json')]=manifest.sha256(selection/'MANIFEST.json')
    raw=read(directory/'counts.tsv'); coords=read(directory/'anchor_intervals.tsv')
    for r in raw: splits.append({**lab,**r,'host_category':'no_host_alignment' if r['host_category']=='no_listed_alignment' else r['host_category']})
    for scope,exclude_flag in [('all',None),('after_strict_host_exclusion','0')]:
        cat=Counter(); n=0
        for r in raw:
            if exclude_flag is not None and r['host_exclude']!=exclude_flag: continue
            count=int(r['fragments']); n+=count
            cat['genome_'+r['genome_call']]+=count; cat['its_'+r['its_call']]+=count
            if r['genome_call']=='target_only' and r['its_call']=='target_only': cat['both_target_only']+=count
            cat['anchored_target_fragments']+=int(r['anchored_target_fragment'])*count
        if scope=='all': assert n==rec['fragments']
        assert sum(cat['genome_'+k] for k in states)==n and sum(cat['its_'+k] for k in states)==n
        sums.append({**lab,'scope':scope,'input_fragments':n,**{tag+'_'+k:cat[tag+'_'+k] for tag in ('genome','its') for k in states},
                     'both_target_only':cat['both_target_only'],'anchored_target_fragments':cat['anchored_target_fragments']})
        p={(r['reference_sequence'],int(r['start_zero_based']),int(r['end_exclusive'])) for r in coords if exclude_flag is None or r['host_exclude']==exclude_flag}
        all_intervals[scope].update(p)
        breadth_rows.append({**lab,'scope':scope,**breadth(p)})
for scope,p in all_intervals.items():
    breadth_rows.append(dict(sample='ALL',condition='all',plant='all',scope=scope,**breadth(p)))
    sub=[r for r in sums if r['scope']==scope]
    sums.append(dict(sample='ALL',condition='all',plant='all',scope=scope,**{k:sum(r[k] for r in sub) for k in sub[0] if k not in {'sample','condition','plant','scope'}}))
assert next(r for r in sums if r['sample']=='ALL' and r['scope']=='all')['input_fragments']==46249
save('aureobasidium_sample_support.tsv',sums)
save('aureobasidium_anchor_breadth.tsv',breadth_rows)
save('aureobasidium_genome_marker_host_overlap.tsv',splits)
for p in [rs/'MANIFEST.json',D/'overlap/MANIFEST.json',W/'DNA/taxa_G_lca_ptx/MANIFEST.json',W/'meta_DNA.tsv',W/'samples_DNA.tsv',D/'reference_input.tsv',*D.glob('*.py'),*D.glob('*.sbatch')]:
    seals[str(p)]=manifest.sha256(p)
save('aureobasidium_input_sha256.tsv',[dict(path=p,sha256=h) for p,h in sorted(seals.items())])
manifest.seal(out,sorted(p.name for p in out.glob('*.tsv')),{'step':'Aureobasidium targeted cross-reference comparison','sample_count':18,'original_lca_pairs':46249,'index_examples':ov['first_five_index_identifiers']})
manifest.verify(out)
