"""Verify NCBI checksums for fixed public assemblies; no sample identifiers or sequences are transmitted."""
import csv, hashlib, subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unclassified_meta import manifest

d=Path('refs')
chosen={'target_post_index':['GCA_980648895.1','GCA_982500475.1','GCA_054733055.1'],
        'target_older':['GCA_000715435.1'],
        'other_ciliate':['GCA_000189635.1','GCA_000751175.1','GCA_001273305.2','GCA_061353255.1']}
source=d/'assembly_summary_genbank_protozoa.txt'
rows={r[0]:r for r in csv.reader(source.open(),delimiter='\t') if r and not r[0].startswith('#')}
dst=d/'genomes'; dst.mkdir(exist_ok=True)
manifest.begin(dst,'ciliate-genome-references')
def fetch(item):
    group,acc=item; r=rows[acc]; url=r[19].rstrip('/'); fn=url.split('/')[-1]+'_genomic.fna.gz'; path=dst/fn
    def get(remote_name,local):
        subprocess.run(['curl','--fail','--location','--silent','--show-error','--retry','3','--max-time','420','-o',local,url+'/'+remote_name],check=True)
    checks=dst/(acc+'.md5checksums.txt'); get('md5checksums.txt',checks)
    md5,=[x.split()[0] for x in checks.read_text().splitlines() if x.split()[-1]=='./'+fn]
    get(fn,path)
    assert hashlib.file_digest(path.open('rb'),'md5').hexdigest()==md5
    return [group,acc,r[7],r[14],url+'/'+fn,fn,md5,checks.name]
with ThreadPoolExecutor(3) as pool:
    result=list(pool.map(fetch,[(g,a) for g,ls in chosen.items() for a in ls]))
with (dst/'assemblies.tsv').open('w') as fh:
    wr=csv.writer(fh,delimiter='\t',lineterminator='\n');wr.writerow(['group','assembly','organism','release_date','url','file','md5','md5_source']);wr.writerows(result)
manifest.seal(dst,['assemblies.tsv']+[r[i] for r in result for i in (5,7)],
              {'step':'ciliate-genome-references','catalog_url':'https://ftp.ncbi.nlm.nih.gov/genomes/genbank/protozoa/assembly_summary.txt','catalog_sha256':manifest.sha256(source),'script_sha256':manifest.sha256(__file__)})
print(len(result),'assemblies verified')
