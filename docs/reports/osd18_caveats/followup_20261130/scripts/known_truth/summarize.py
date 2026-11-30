import csv,os
from collections import Counter
from pathlib import Path
from unclassified_meta import manifest
d=Path.cwd()
W=d.parent
out=d/"results"
manifest.begin(out,"synthetic known-truth comparison")
def records(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def write(name,rows):
    with (out/name).open("w",newline="") as f:
        w=csv.DictWriter(f,rows[0].keys(),delimiter="\t",lineterminator="\n")
        w.writeheader();w.writerows(rows)
for directory in ("reads","classifier","index"):
    manifest.verify(d/directory)
assert (d/"index/index.stat").read_bytes()==(d/"classifier/index.stat").read_bytes()
truth=records(d/"reads/truth.tsv")
assert len(truth)==5
acc2tax={"GCA_980648895.1":5888,"GCA_000189635.1":5911,"GCA_965637945.1":4932,"GCA_965637995.1":4896}
species_names={v:next(r["species"] for r in truth if r["assembly"]==k) for k,v in acc2tax.items()}
parents={}
rank={}
tax=d.parent.parent/"osd_taxonomy"
with (tax/"cfr_core_nt.nodes.dmp").open() as f:
    for line in f:
        a,b,c,*_=line.strip().split("\t|\t")
        parents[int(a)]=int(b);rank[int(a)]=c.strip("\t|")
def genus(t):
    while rank[t]!="genus":
        if t==parents[t]:raise ValueError(t)
        t=parents[t]
    return t
wanted_names=dict(species_names)
for z in truth:
    if z["assembly"] in acc2tax:
        wanted_names[genus(acc2tax[z["assembly"]])]=z["genus"]
names={}
with (tax/"cfr_core_nt.names.tsv").open() as f:
    for line in f:
        a,name,kind,*_=line.strip().split("\t|\t")
        if int(a) in wanted_names and kind.strip("\t|")=="scientific name":
            names[int(a)]=name.replace("_"," ")
assert names==wanted_names,(names,wanted_names)
summary=[]; negatives=[]; confusion=[]
for rr in ("G","S"):
    folder=d/("lca_v2_"+rr)
    m=manifest.verify(folder,required=["counts.tsv","features.tsv","ledger.tsv"])
    prior=manifest.verify(d/("lca_"+rr),required=["counts.tsv","ledger.tsv","features.tsv"])
    for artifact in ("counts.tsv","features.tsv","ledger.tsv"):
        assert m["artifacts"][artifact]==prior["artifacts"][artifact]
    assert m["assignment"]=="lca" and m["dropped_lineages"]==["metazoa","viridiplantae"]
    source_manifest=manifest.verify(W/"DNA"/("taxa_"+rr+"_lca_ptx"),required=["ledger.tsv"])
    for key in ("namespace","rank","nodes_sha256","names_sha256","dropped_lineages","assignment"):
        assert m[key]==source_manifest[key]
    features={r["feature_id"]:r for r in records(folder/"features.tsv")}
    counts=records(folder/"counts.tsv")
    led={r["sample"]:r for r in records(folder/"ledger.tsv")}
    for z in truth:
        s=z["sample"];l=led[s]
        assert l["assignment"]=="lca" and int(l["min_hitlen"])==25 and int(l["min_score"])==0
        n=int(l["input_fragments"]); assert n==2000
        known=acc2tax.get(z["assembly"])
        expected=(genus(known) if rr=="G" and known is not None else known)
        obs=Counter()
        for r in counts:
            num=int(r[s])
            if not num:continue
            f=features[r["feature_id"]]
            t=int(f["accession"]);obs[t]+=num
            confusion.append(dict(sample=s,rank=rr,classification=f["label"],taxID=t,pairs=num))
        assert sum(obs.values())==int(l["kept_at_rank"])
        correct=obs[expected] if expected is not None else 0
        wrong=sum(obs.values())-correct
        u,below,drop,up=[int(l[k]) for k in ("unclassified","below_threshold","dropped_lineages","unresolved_above_rank")]
        assert int(l["rounding_residual"])==0 and correct+wrong+u+below+drop+up==n
        summary.append(dict(sample=s,role=z["matrix"],rank=rr,truth_taxID=expected or "",input_pairs=n,
                            correct=correct if expected else "",wrong_rank_calls=wrong if expected else "",
                            any_retained_rank_call=sum(obs.values()),unresolved_above_rank=up,below_threshold=below,
                            unclassified=u,dropped_lineage=drop))
        for target in truth:
            if target["matrix"]=="host_negative":continue
            tid=acc2tax[target["assembly"]];tid=genus(tid) if rr=="G" else tid
            negatives.append(dict(target=target["sample"],rank=rr,taxID=tid,source=s,expected_positive=(s==target["sample"]),
                                  input_pairs=n,called_target=obs[tid]))
specificity=[]
for t in truth:
    if t["matrix"]=="host_negative":continue
    for rr in ("G","S"):
        rrrows=[r for r in negatives if r["rank"]==rr and r["target"]==t["sample"]]
        yes,=[r for r in rrrows if r["expected_positive"]]
        others=[r for r in rrrows if not r["expected_positive"]]
        n=sum(r["input_pairs"] for r in others);fp=sum(r["called_target"] for r in others)
        assert n==8000
        specificity.append(dict(target=t["sample"],rank=rr,target_taxID=yes["taxID"],positive_pairs=2000,
                                correct_target_calls=yes["called_target"],positive_pairs_without_target_call=2000-yes["called_target"],
                                other_source_pairs=n,false_target_calls=fp,other_pairs_without_target_call=n-fp))
write("known_truth_by_source.tsv",summary)
write("known_truth_cross_calls.tsv",confusion)
write("known_truth_specificity.tsv",specificity)
yeast_origins={r["assembly"]:r for r in records(d/"refs/yeasts/yeasts.tsv")}
for z in truth:
    origin=yeast_origins.get(z["assembly"],{})
    z["biosample"]=origin.get("biosample","")
    z["isolation_source"]=origin.get("isolation_source","")
    if z["matrix"]=="host_negative":
        z["reference_overlap"]="local host; release date unverified"
    elif z["release_date"]>"2025-10-08":
        z["reference_overlap"]="assembly released after index; related sequences may be indexed"
    else:
        z["reference_overlap"]="assembly older than index; reference or sequence overlap possible"
write("known_truth_control_references.tsv",truth)
sources=[q/"MANIFEST.json" for q in (d/"reads",d/"classifier",d/"index",d/"lca_v2_G",d/"lca_v2_S",W/"DNA/taxa_G_lca_ptx",W/"DNA/taxa_S_lca_ptx")]
extra=[p for p in sorted((d/"scripts").iterdir()) if p.is_file()]
with (out/"sources.sha256").open("w") as f:
    for p in sources+extra+[W/"v2A.sbatch",W.parent/"em_code_v2/COMMIT",W.parent/"em_code_v2/src/unclassified_meta/taxa.py",d/"refs/yeasts/yeasts.tsv",d/"refs/yeasts/SAMEA118561573.xml",d/"refs/yeasts/SAMEA118561571.xml",d/"index/index.sha256",d/"classifier/classifier_sources.sha256",d/"reads/read_length_check.tsv"]:
        print(manifest.sha256(p),p,sep="  ",file=f)
manifest.seal(out,["known_truth_by_source.tsv","known_truth_cross_calls.tsv","known_truth_specificity.tsv","known_truth_control_references.tsv","sources.sha256"],
              {"step":"synthetic DNA known-truth challenge","reads":10000,"job_id":os.environ["SLURM_JOB_ID"],"preprocessing":"synthetic pairs enter classifier directly; cactus is deliberate host-leakage challenge",
               "observations":"4 single source genomes, 1 host negative, 2000 pairs per source; other-source denominator is 8000 per target. Unresolved includes assignments above rank or outside taxonomy; below-threshold and unclassified separated. Older Tetrahymena reference can overlap index; later assemblies can share sequence with prior references."})
