"""Count accession-name overlap only, keeping the original reference index on Pronghorn."""
import collections, csv, re, subprocess, sys
from pathlib import Path
from unclassified_meta import manifest
from unclassified_meta.io_utils import read_fasta

root=Path(sys.argv[1]); out=root/'overlap'; ref=root/'refs'
manifest.verify(ref)
manifest.begin(out,'reference index sequence-name overlap')
specs=list(csv.DictReader((root/'reference_input.tsv').open(), delimiter='\t'))
sets={r['accession']:set(k for k,v in read_fasta(ref/(r['accession']+'.fna'))) for r in specs}
markers=collections.defaultdict(set)
with (ref/'fungi.ITS.fna').open() as f:
    for line in f:
        if line.startswith('>'):
            acc,genus,*_=line[1:].split()
            markers['ITS_all'].add(acc)
            if genus=='Aureobasidium': markers['ITS_Aureobasidium'].add(acc)
sets.update(markers)
base=lambda accession: accession.partition('.')[0]
exact={k:set() for k in sets}; unversioned={k:set() for k in sets}
candidates=collections.defaultdict(list)
for label, seqs in sets.items():
    for seq in seqs:
        candidates[base(seq)].append((label,seq))
p='/data/gpfs/assoc/pgl/Eli'
idx=p+'/OSD/centrifuger/input/index/NCBIcorent/dropbox_download/cfr_core_nt'
proc=subprocess.Popen([p+'/bin/micromamba/envs/centrifuger/bin/centrifuger-inspect','-x',idx,'--conversion-table'],stdout=subprocess.PIPE,text=True)
total=with_accession=0; keys=[]; hits=collections.Counter()
for line in proc.stdout:
    name,tid=line.rstrip().split('\t')
    total+=1
    if len(keys)<5: keys.append(name)
    codes=re.findall(r'(?:[A-Z]{1,6}_?[0-9]{5,15})(?:\.[0-9]+)?',name)
    if codes: with_accession+=1
    for token in codes:
        for label,seq in candidates.get(base(token),[]):
            unversioned[label].add(seq)
            if seq==token:
                exact[label].add(seq)
    if name.lower().startswith('aureobasidium'): hits[name]+=1
if proc.wait(): raise SystemExit('inspect failure')
with (out/'accession_overlap.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['reference','reference_sequences','index_sequence_keys','index_keys_containing_accession_like_token','identical_accessions','same_accession_ignoring_version'])
    for label in sets: w.writerow([label,len(sets[label]),total,with_accession,len(exact[label]),len(unversioned[label])])
manifest.seal(out,['accession_overlap.tsv'],{'index_prefix':idx,'first_five_index_identifiers':keys,'target_named_index_keys':len(hits)})
