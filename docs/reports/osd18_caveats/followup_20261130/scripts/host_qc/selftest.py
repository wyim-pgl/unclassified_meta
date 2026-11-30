import io
import random
import subprocess
import tempfile
from pathlib import Path
import sys
from merge import decision
from score import tier

assert decision(3, 0, 0) == "human_only_strict"
assert decision(0, 3, 1) == "plant_only_strict"
assert decision(3, 2, 0) == "human_plant_shared"
assert decision(1, 3, 2) == "host_microbe_shared"
assert decision(2, 0, 0) == "equivocal_host"
assert decision(1, 1, 0) == "equivocal_host"
assert decision(0, 0, 3) == "no_host_alignment"
def m(cigar,nm,mapq,proper):
    return tier([b"",b"",b"",b"",str(mapq).encode(),cigar,b"",b"",b"",b"A"*100,b"",b"NM:i:"+str(nm).encode()], proper)
assert m(b"90M10S",4,20,2)==3 and m(b"90M10S",5,20,2)==2
assert m(b"80M20S",8,0,0)==2 and m(b"79M21S",0,60,2)==1
assert m(b"45M5D55M",5,60,2)==3 and m(b"45M5I50M",5,60,2)==3
with tempfile.TemporaryDirectory() as temp:
    p=Path(temp)
    random.seed(80)
    ref="".join(random.choices("ACGT",k=30000))
    (p/"ref.fa").write_text(">target\n"+ref+"\n")
    def rev(s):
        return s.translate(str.maketrans("ACGT","TGCA"))[::-1]
    for mate, seq, ss in [(1,ref[1000:1150],"A"*150),(2,rev(ref[1250:1400]),"T"*150)]:
        (p/f"{mate}.fq").write_text(f"@exact/{mate}\n{seq}\n+\n"+"I"*150+f"\n@unmapped/{mate}\n{ss}\n+\n"+"I"*150+"\n")
    cp=subprocess.run(["minimap2","-ax","sr","--secondary=no",p/"ref.fa",p/"1.fq",p/"2.fq"],capture_output=True,check=True)
    reduced = subprocess.run([sys.executable,Path(__file__).with_name("score.py")],input=cp.stdout,capture_output=True,check=True)
    assert reduced.stdout==b"exact\t3\nunmapped\t0\n",reduced.stdout
print("Reference tier boundaries, policy, and paired-SAM parse verified.")
