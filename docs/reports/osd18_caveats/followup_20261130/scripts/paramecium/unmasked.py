"""Repeat the same searches without DUST to assess sensitivity in AT-rich ciliate genomes."""
import os,subprocess
from pathlib import Path
from unclassified_meta import manifest

base=Path.cwd()
g=['target_post_index','target_older','historical_tetraurelia','other_ciliate','ssu_target','ssu_other','microbe'][int(os.environ['SLURM_ARRAY_TASK_ID'])]
source=base/'results'/g; rec=manifest.verify(source,required=['alignments.tsv']);cmd=rec['command'].copy()
d=base/'unmasked'/g;manifest.begin(d,'paramecium-unmasked')
cmd[cmd.index('-out')+1]=str(d/'alignments.tsv'); cmd[cmd.index('-dust')+1]='no'
subprocess.run(cmd,check=True)
manifest.seal(d,['alignments.tsv'],{'step':'paramecium-unmasked','command':cmd,'original_search_sha256':manifest.sha256(source/'MANIFEST.json'),'script_sha256':manifest.sha256(__file__)})
