"""Search historical P. tetraurelia RefSeq assemblies and the existing plant-sample microbial comparison panel."""
import csv, gzip, hashlib, os, shutil, subprocess, sys
from pathlib import Path
from unclassified_meta import manifest

base=Path.cwd();refs=base/'refs'; raw=refs/'refseq_tetraurelia'
if sys.argv[1]=='fetch':
    manifest.begin(raw,'refseq-tetraurelia')
    catalog=refs/'assembly_summary_refseq_protozoa.txt'; downloads=[]
    for r in csv.reader(catalog.open(),delimiter='\t'):
        if not r or r[0] not in {'GCF_000141845.1','GCF_000165425.1'}: continue
        url=r[19].rstrip('/');fn=url.split('/')[-1]+'_genomic.fna.gz'
        checks=raw/(r[0]+'.md5checksums.txt');genome=raw/fn
        for f,dest in [('md5checksums.txt',checks),(fn,genome)]:
            subprocess.run(['curl','-fsSL','--max-time','180','--retry','3',url+'/'+f,'-o',dest],check=True)
        md5,=[ln.split()[0] for ln in checks.read_text().splitlines() if ln.split()[-1]=='./'+fn]
        assert hashlib.file_digest(genome.open('rb'),'md5').hexdigest()==md5
        downloads.append([r[0],r[7],r[14],url+'/'+fn,fn,md5])
    assert len(downloads)==2
    with (raw/'assemblies.tsv').open('w') as f:
        wr=csv.writer(f,delimiter='\t',lineterminator='\n');wr.writerow(['assembly','organism','release_date','url','file','md5']);wr.writerows(downloads)
    manifest.seal(raw,sorted(f.name for f in raw.iterdir() if not f.name.startswith('.')),{'catalog':str(catalog),'catalog_sha256':manifest.sha256(catalog),'script_sha256':manifest.sha256(__file__)})
    raise SystemExit
group=['historical_tetraurelia','microbe'][int(os.environ['SLURM_ARRAY_TASK_ID'])]
d=base/'results'/group;manifest.begin(d,'paramecium-additional-search')
for_db=d/'reference.fa'; inputs={}
if group=='historical_tetraurelia':
    manifest.verify(raw,required=['assemblies.tsv']); inputs[str(raw/'MANIFEST.json')]=manifest.sha256(raw/'MANIFEST.json')
    with for_db.open('wb') as out:
        for row in csv.DictReader((raw/'assemblies.tsv').open(),delimiter='\t'):
            with gzip.open(raw/row['file'],'rb') as fh:
                for line in fh:
                    out.write(b'>'+row['assembly'].encode()+b'__'+line[1:] if line.startswith(b'>') else line)
else:
    source=base.parent/'caveat_followup_qc/refs/microbe'
    manifest.verify(source,required=['reference.fa']);inputs[str(source/'MANIFEST.json')]=manifest.sha256(source/'MANIFEST.json')
    for_db=source/'reference.fa'
subprocess.run(['makeblastdb','-in',for_db,'-out',d/'db','-dbtype','nucl','-blastdb_version','4'],check=True)
seed=base/'results/target_post_index';manifest.verify(seed,required=['queries.fa'])
inputs[str(seed/'MANIFEST.json')]=manifest.sha256(seed/'MANIFEST.json')
cmd=['blastn','-task','blastn','-word_size','15','-dust','yes','-soft_masking','false','-evalue','1e-3','-max_target_seqs','25','-max_hsps','3','-num_threads',os.environ['SLURM_CPUS_PER_TASK'],'-db',str(d/'db'),'-query',str(seed/'queries.fa'),'-out',str(d/'alignments.tsv'),'-outfmt','6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen']
subprocess.run(cmd,check=True)
manifest.seal(d,['alignments.tsv'],{'step':'paramecium-additional-search','inputs_sha256':inputs,'command':cmd,'script_sha256':manifest.sha256(__file__)})
