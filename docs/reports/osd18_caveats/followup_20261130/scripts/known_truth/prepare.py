import collections,csv,gzip,hashlib,itertools,json,os,random,shutil,subprocess,tempfile
from pathlib import Path
from unclassified_meta import manifest
D=Path.cwd()
W=D.parent
refs=D/"refs"
out=D/"reads"
manifest.begin(out,"known-truth synthetic DNA controls")
def rows(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def table(path,entries):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,entries[0],delimiter="\t",lineterminator="\n")
        w.writeheader();w.writerows(entries)
def sequence_lengths(fq):
    counts=collections.Counter()
    with gzip.open(fq,"rb") as f:
        for _ in range(2000):
            assert f.readline().startswith(b"@")
            seq=f.readline().rstrip()
            assert f.readline().startswith(b"+") and len(seq)==len(f.readline().rstrip())
            counts[len(seq)]+=1
    return counts
sheets=rows(W/"samples_DNA.tsv")
assert len(sheets)==18
distributions=[]
combined={m:collections.Counter() for m in ("r1","r2")}
for z in sheets:
    for m,cnt in combined.items():
        c=sequence_lengths(z[m])
        cnt.update(c)
        for length,n in sorted(c.items()):
            distributions.append(dict(sample=z["sample"],mate=m,length=length,pairs=n))
lens=[combined[m].most_common(1)[0][0] for m in ("r1","r2")]
assert all(50<=l<=300 for l in lens)
table(out/"read_length_check.tsv",distributions)
ciliates=W/"caveat_followup_paramecium/refs/genomes"
manifest.verify(ciliates,required=["assemblies.tsv"])
catalog={r["assembly"]:r for r in rows(ciliates/"assemblies.tsv")}
datasets=[]
for label,sp,genus,acc in [("Paramecium_tetraurelia","Paramecium tetraurelia","Paramecium","GCA_980648895.1"),
                           ("Tetrahymena_thermophila","Tetrahymena thermophila","Tetrahymena","GCA_000189635.1")]:
    z=catalog[acc]
    datasets.append(dict(sample=label,species=sp,genus=genus,assembly=acc,release_date=z["release_date"],source=z["url"],
                         md5=z["md5"],input=str(ciliates/z["file"]),matrix="microbe"))
for z in rows(refs/"yeasts/yeasts.tsv"):
    sp=z["organism"]
    datasets.append(dict(sample=sp.replace(" ","_"),species=sp,genus=sp.split()[0],assembly=z["assembly"],release_date=z["release_date"],
                         source=z["url"],md5=z["md5"],input=str(refs/"yeasts"/z["file"]),matrix="microbe"))
plant_path=Path("/data/gpfs/assoc/pgl/Eli/OSD/input/Ococh_noHighGC.fa")
assert manifest.sha256(plant_path)=="e8524c48b3d0848dbc95c197449bce629b6003ad7eccef61e1ef8f708bcf4443"
datasets.append(dict(sample="Ococh_host",species="Opuntia cochenillifera",genus="Opuntia",assembly="OSD18 Ococh_noHighGC",
                 release_date="local reference; public release date unverified",source=str(plant_path),md5="",input=str(plant_path),matrix="host_negative"))
sources=[]
for ix,z in enumerate(datasets):
    src=Path(z["input"])
    if z["md5"]:
        with src.open("rb") as f:assert hashlib.file_digest(f,"md5").hexdigest()==z["md5"]
    z["sha256"]=manifest.sha256(src)
    z["seed"]=17301+ix
    z["pairs"]=2000
    z["read1_bp"],z["read2_bp"]=lens
    z["outer_mean_bp"]=350;z["outer_sd_bp"]=35;z["base_error_rate"]=0.005
    sample=z["sample"]
    with tempfile.TemporaryDirectory() as t:
        tmp=Path(t)
        a=tmp/"r1";b=tmp/"r2"
        cm=["wgsim","-N","3000","-1",str(lens[0]),"-2",str(lens[1]),"-d","350","-s","35",
            "-e","0.005","-r","0","-A","0","-S",str(z["seed"]),str(src),str(a),str(b)]
        with (tmp/"messages").open("w") as f:subprocess.run(cm,check=True,stdout=f,stderr=f)
        def records(h):
            while head:=h.readline():
                seq=h.readline().strip()
                assert h.readline().startswith(b"+")
                qual=h.readline().strip()
                assert len(seq)==len(qual)
                yield head.rstrip().rsplit(b"/",1)[0],seq,qual
        with a.open("rb") as f1,b.open("rb") as f2:
            pairs=list(itertools.zip_longest(records(f1),records(f2)))
        assert len(pairs)>=2000
        pairs=random.Random(z["seed"]+600).sample(pairs,k=2000)
        with (out/(sample+"_1.fq")).open("wb") as fq1,(out/(sample+"_2.fq")).open("wb") as fq2:
            for n,(p1,p2) in enumerate(pairs):
                assert p1[0]==p2[0]
                for mate,p,f,x in [(1,p1,fq1,lens[0]),(2,p2,fq2,lens[1])]:
                    assert len(p[1])==x and set(p[1]) <= set(b"ACGT")
                    rid=f"@synthetic_{sample}_{n+1:05d}/{mate}\n".encode()
                    f.write(rid+p[1]+b"\n+\n"+p[2]+b"\n")
table(out/"truth.tsv",datasets)
with (out/"sheet.tsv").open("w") as f:
    for z in datasets:
        k=z["sample"]
        print(out/(k+"_1.fq"),out/(k+"_2.fq"),".",".",D/"classifier"/(k+".tsv"),sep="\t",file=f)
sources += [ciliates/"MANIFEST.json",refs/"yeasts/yeasts.tsv",W/"samples_DNA.tsv"]
with (out/"sources.sha256").open("w") as f:
    for p in sources:print(manifest.sha256(p),p,sep="  ",file=f)
manifest.seal(out,[p.name for p in sorted(out.iterdir()) if p.is_file() and not p.name.startswith(".")],
              {"step":"simulate known-truth DNA controls","length_rule":"per-mate mode of first 2000 pairs from each of 18 original libraries",
               "wgsim_version":"1.21","description":"wgsim base error 0.5%, no polymorphism, no Ns, 350+/-35 bp outer length, uniform fixed-seed subsample of 2000 generated pairs per reference, unique opaque read IDs; pre-existing sequences may overlap index","job_id":os.environ["SLURM_JOB_ID"]})
