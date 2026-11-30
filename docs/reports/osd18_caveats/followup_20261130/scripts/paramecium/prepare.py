"""Build separate searchable groups so a hit cap on one group cannot hide another group."""
import csv, gzip, os, subprocess
from contextlib import ExitStack
from pathlib import Path
from unclassified_meta import manifest

base=Path.cwd()
d=base/'refs/blast';manifest.begin(d,'paramecium-reference-groups')
genomes=base/'refs/genomes';r=manifest.verify(genomes,required=['assemblies.tsv'])
ssu=Path('/data/gpfs/assoc/pgl/data/sortmerna_plant_rrna/src/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz')
groups=['target_post_index','target_older','other_ciliate','ssu_target','ssu_other']
def records(path):
    with gzip.open(path,'rt') as fh:
        seq=[];name=None
        for ln in fh:
            if ln.startswith('>'):
                if name is not None: yield name,''.join(seq).upper().replace('U','T')
                name=ln[1:].rstrip();seq=[]
            else: seq.append(ln.strip())
        if name is not None: yield name,''.join(seq).upper().replace('U','T')
def reverse(seq): return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
counts={g:0 for g in groups};controls=set()
with ExitStack() as stack:
    handles={g:stack.enter_context((d/(g+'.fa')).open('w')) for g in groups}
    controls_out=stack.enter_context((d/'controls.fa').open('w'))
    source_map=stack.enter_context(gzip.open(d/'subjects.tsv.gz','wt'))
    source_map.write('subject\tgroup\tsource\taccession\tlabel\n')
    def save(g,source,acc,label,seq,control=None):
        counts[g]+=1; name=f'{g}_{counts[g]}'
        handles[g].write(f'>{name}\n{seq}\n');source_map.write(f'{name}\t{g}\t{source}\t{acc}\t{label}\n')
        if control and control not in controls and len(seq)>650:
            for left in range(200,len(seq)-400,37):
                window=seq[left:left+350]
                if set(window)==set('ACGT') and len({window[i:i+5] for i in range(0,330,3)})>45:
                    controls.add(control)
                    controls_out.write(f'>ctrl_{control}/1\n{window[:100]}\n>ctrl_{control}/2\n{reverse(window[-100:])}\n')
                    break
    for row in csv.DictReader((genomes/'assemblies.tsv').open(),delimiter='\t'):
        for name,seq in records(genomes/row['file']):
            save(row['group'],row['assembly'],name.split()[0],row['organism'],seq,row['assembly'])
    for name,seq in records(ssu):
        acc,lineage=name.split(maxsplit=1);terms=lineage.split(';')
        istarget='Ciliophora' in terms and 'Paramecium' in terms
        control='ssu_target' if istarget else ('ssu_other' if 'Tetrahymena' in terms else None)
        save('ssu_target' if istarget else 'ssu_other','SILVA_138.2_SSURef_NR99',acc,lineage,seq,control)
assert sum(counts[g] for g in ('ssu_target','ssu_other'))==510495 and len(controls)==10, (counts,controls)
print('subject counts',counts,flush=True)
for group in groups:
    subprocess.run(['makeblastdb','-in',str(d/(group+'.fa')),'-dbtype','nucl','-out',str(d/group),'-title',group,'-blastdb_version','4'],check=True)
files=[p.name for p in d.iterdir() if p.is_file() and not p.name.startswith('.') and p.suffix!='.fa']+['controls.fa']
manifest.seal(d,sorted(files),{'step':'paramecium-reference-groups','genomes_seal':manifest.sha256(genomes/'MANIFEST.json'),'ssu_path':str(ssu),'ssu_sha256':manifest.sha256(ssu),'subject_counts':counts,'script_sha256':manifest.sha256(__file__)})
