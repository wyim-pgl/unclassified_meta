"""BLAST original mates and reference-derived process controls against five reference partitions."""
import os, subprocess
from pathlib import Path
from unclassified_meta import manifest

base=Path.cwd();ref=base/'refs/blast'
groups=['target_post_index','target_older','other_ciliate','ssu_target','ssu_other']
g=groups[int(os.environ['SLURM_ARRAY_TASK_ID'])]
manifest.verify(ref,required=[g+'.nin',g+'.nsq','controls.fa'])
d=base/'results'/g;manifest.begin(d,'paramecium-blast')
inputs={};n=0
with (d/'queries.fa').open('wb') as out:
    for folder in sorted((base/'pairs').iterdir()):
        seal=manifest.verify(folder,required=['mates.fa','ids.tsv'])
        n+=seal['pairs'];inputs[str(folder/'MANIFEST.json')]=manifest.sha256(folder/'MANIFEST.json')
        out.write((folder/'mates.fa').read_bytes())
    out.write((ref/'controls.fa').read_bytes())
assert n==297 and len(inputs)==18
cmd=['blastn','-task','blastn','-word_size','15','-dust','yes','-soft_masking','false','-evalue','1e-3','-max_target_seqs','25','-max_hsps','3','-num_threads',os.environ['SLURM_CPUS_PER_TASK'],'-db',str(ref/g),'-query',str(d/'queries.fa'),'-out',str(d/'alignments.tsv'),'-outfmt','6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen']
subprocess.run(cmd,check=True)
manifest.seal(d,['queries.fa','alignments.tsv'],{'step':'paramecium-blast','group':g,'version':subprocess.check_output(['blastn','-version'],text=True).splitlines()[0],'command':cmd,'refs_sha256':manifest.sha256(ref/'MANIFEST.json'),'inputs_sha256':inputs,'script_sha256':manifest.sha256(__file__)})
