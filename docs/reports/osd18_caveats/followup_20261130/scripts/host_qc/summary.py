"""Independently reconcile sealed per-pair evidence with sample and cohort totals."""
import csv
import gzip
import hashlib
import json
import os
from collections import Counter
from pathlib import Path
from unclassified_meta import manifest

q=Path.cwd()
work=q.parent
out=q/"results"
manifest.begin(out,"OSD18 host remapping summaries")
manifest.verify(work/"DNA/taxa_G_lca_ptx",required=["ledger.tsv"])
def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle,delimiter="\t"))
def write(path,records):
    with path.open("w",newline="") as handle:
        table=csv.DictWriter(handle,records[0].keys(),delimiter="\t",lineterminator="\n")
        table.writeheader()
        table.writerows(records)
ledger={r["sample"]:int(r["input_fragments"]) for r in rows(work/"DNA/taxa_G_lca_ptx/ledger.tsv")}
metadata={r["sample"]:r for r in rows(work/"meta_DNA.tsv")}
if len(ledger)!=18 or set(ledger)!=metadata.keys():
    raise ValueError("Expected 18 ledger and metadata sample IDs")
references=[]
seals=[]
for g in ("human","plant","microbe"):
    d=q/"refs"/g
    rec=manifest.verify(d,required=["reference.mmi","reference.fa","reference.fa.fai","input.sha256"])
    with (d/"reference.fa.fai").open() as f:
        lengths={t[0]:int(t[1]) for t in (l.split("\t") for l in f)}
    published_md5=""
    public_source=""
    if g=="human":
        _, src=(d/"input.sha256").read_text().strip().split(maxsplit=1)
        with open(src,"rb") as f:
            published_md5=hashlib.file_digest(f,"md5").hexdigest()
        if published_md5!="1c9dcaddfa41027f17cd8f7a82c7293b":
            raise ValueError("Human hg38.fa.gz differs from UCSC distribution")
        public_source="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/md5sum.txt"
    references.append(dict(reference=g,hg38_source_md5=published_md5,public_checksum_source=public_source,sequences=len(lengths),bases=sum(lengths.values()),
                           fasta_sha256=rec["artifacts"]["reference.fa"],index_sha256=rec["artifacts"]["reference.mmi"],
                           minimap2=rec["minimap2"], source_files=" | ".join((d/"input.sha256").read_text().splitlines())))
    seals.append(d/"MANIFEST.json")
summary=[]
for sample,total in sorted(ledger.items(),key=lambda t:int(t[0].split("_")[0])):
    d=q/"samples"/sample
    rec=manifest.verify(d,required=["host_pairs.tsv.gz","summary.tsv","input.sha256","reference_manifests.sha256"])
    row,=rows(d/"summary.tsv")
    assert sample==row.pop("sample")
    row={k:int(v) for k,v in row.items()}
    assert total==row["input_pairs"]==rec["classifier_pairs_verified"]
    observed=Counter()
    tiers=Counter()
    n=excluded=0
    with gzip.open(d/"host_pairs.tsv.gz","rt") as f:
        for z in csv.DictReader(f,delimiter="\t"):
            c=z["category"]
            assert z["human"]!="none" or z["plant"]!="none"
            h=z["human"] in ("plausible","strict_pair")
            p=z["plant"] in ("plausible","strict_pair")
            m=z["microbe"] in ("plausible","strict_pair")
            unique_h=z["human"]=="strict_pair" and not p and not m
            unique_p=z["plant"]=="strict_pair" and not h and not m
            expected=( "human_plant_shared" if h and p else "host_microbe_shared" if (h or p) and m
                      else "human_only_strict" if unique_h else "plant_only_strict" if unique_p else "equivocal_host" )
            assert c==expected and int(z["exclude"])==int(unique_h or unique_p)
            n+=1
            excluded+=int(z["exclude"])
            observed[c]+=1
            tiers["human_"+z["human"]]+=1
            tiers["plant_"+z["plant"]]+=1
    assert excluded==row["excluded_pairs"] and total-n==row["no_host_alignment"]
    assert total-excluded==row["retained_pairs"]
    assert all(row[c]==v for c,v in observed.items())
    for g in ("human","plant"):
        for t in ("none","weak","plausible","strict_pair"):
            assert row[g+"_"+t]==tiers[g+"_"+t]+(total-n if t=="none" else 0)
    recmd=metadata[sample]
    summary.append(dict(sample=sample,condition=recmd["condition"],plant=recmd["plant"],**row))
    seals.append(d/"MANIFEST.json")
conditions=[
    ("all_18", lambda s:True),("without_S23",lambda s:not s["sample"].endswith("_S23")),
    ("S23",lambda s:s["sample"].endswith("_S23")),
    ("healthy",lambda s:s["condition"]=="healthy"),("macho",lambda s:s["condition"]=="macho")]
pools=[]
for name, choose in conditions:
    selected=[r for r in summary if choose(r)]
    counts={k:sum(r[k] for r in selected) for k in selected[0] if k not in ("sample","condition","plant")}
    pools.append(dict(stratum=name,samples=len(selected),**counts))
assert [s["samples"] for s in pools]==[18,17,1,9,9]
assert pools[0]["input_pairs"]==pools[1]["input_pairs"]+pools[2]["input_pairs"]
assert pools[2]["input_pairs"]==932937
write(out/"dna_host_qc_by_sample.tsv",summary)
write(out/"dna_host_qc_pooled.tsv",pools)
write(out/"dna_host_qc_references.tsv",references)
for path in sorted((q/"scripts").iterdir()):
    if path.is_file() and path.suffix in (".py",".sh",".sbatch"):
        seals.append(path)
with (out/"sources.sha256").open("w") as f:
    for p in seals+[work/"meta_DNA.tsv",work/"DNA/taxa_G_lca_ptx/MANIFEST.json"]:
        print(manifest.sha256(p), p,sep="  ",file=f)
manifest.seal(out,["dna_host_qc_by_sample.tsv","dna_host_qc_pooled.tsv","dna_host_qc_references.tsv","sources.sha256"],
              {"step":"OSD18 host QC reconciliation", "checked_samples":18,
               "checked_classifier_pair_ids":pools[0]["input_pairs"],"job_id":os.environ["SLURM_JOB_ID"],
               "reference_index_job":6334248, "sample_array_job":6334278,
               "mapping":"minimap2 2.28-r1209 -ax sr --secondary=no, independent per reference; primary alignments",
               "strict_rule":"both mates proper-paired on the same reference, MAPQ >=20 each, aligned query >=90% each, alignment identity >=95% each. Exclude only if neither alternative reference has a plausible mate (aligned query >=80%, alignment identity >=90%); preserve weak and shared evidence.",
               "scope":"Reference support within GRCh38 canonical chromosomes, Ococh_noHighGC, and 13 available microbial genomes. Missing species/strain references, sequence divergence, and repetitive loci limit sensitivity and specificity."})
print("Verified all classifier pair IDs and compressed evidence tables.", pools[0]["input_pairs"], pools[2])
