"""Pinned Broad comparison and Rust CLI/CSI probe on the artificial fixture."""
import argparse, hashlib, json, subprocess
import pysam
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--workdir",type=Path,required=True)
p.add_argument("--jar",type=Path,required=True)
p.add_argument("--rust",type=Path,required=True)
p.add_argument("--anchor",type=int,default=536871168)
a=p.parse_args()
P,jar,rust=a.workdir.resolve(),a.jar.resolve(),a.rust.resolve()
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1<<20),b""):
            h.update(chunk)
    return h.hexdigest()
assert sha(jar)=="882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365"
java=["java","-Xmx1100m","-jar",str(jar)]
anchor=a.anchor
snp=anchor+1
interval=f"artificialHigh:{anchor-23}-{anchor+22}"
ref=P/"fixture/ref.fa"
out=P/"audit"
out.mkdir(exist_ok=False)
results={"fixture":"synthetic nonorganism contig and aligned reads","long_coordinate":anchor,"snp_coordinate":snp,"reference_sha256":sha(ref),"rust_binary_sha256":sha(rust),"htslib":pysam.__samtools_version__,"runs":{}}
def run(label,cmd):
    q=subprocess.run([str(x) for x in cmd],capture_output=True,text=True)
    (out/(label+".log")).write_text(q.stdout+q.stderr)
    return q
def broad(label,args):
    q=run(label,java+args)
    if q.returncode: raise RuntimeError(label+": "+q.stderr[-2500:])
def rows(p):
    return [l.split("\t") for l in p.read_text().splitlines() if l and not l.startswith("#")]
def exact_csi(stem,plain):
    z=out/(stem+".vcf.gz")
    pysam.tabix_compress(str(plain),str(z))
    q=run(stem+"-index",[rust,"IndexFeatureFile","-I",z,"--rust-index-format","CSI"])
    assert q.returncode==0,q.stderr
    old=rows(plain)
    with pysam.TabixFile(str(z),index=str(z)+".csi") as t:
        checks={}
        for pos in [anchor-1,anchor,snp,snp+1,snp+2,snp+3]:
            expected=[]
            for row in old:
                start=int(row[1]);end=next((int(v[4:]) for v in row[7].split(";") if v.startswith("END=")),start+len(row[3])-1)
                if start<=pos<=end:expected.append("\t".join(row))
            got=list(t.fetch("artificialHigh",pos-1,pos))
            assert got==expected,(stem,pos,expected,got)
            checks[pos]=[int(l.split("\t")[1]) for l in got]
        return checks

for scenario, ploidies in [("first",[6,2,4]),("second",[4,6,2])]:
    case=P/"fixture"/scenario
    hold={"ploidies":ploidies,"roles":["deletion","snp","uncovered" if scenario=="first" else "reference"],"caller":{},"orders":{}}
    results["runs"][scenario]=hold
    for who,p in zip("ABC",ploidies):
        input_=case/(who+".bam")
        p0=case/(who+".csi")
        if not p0.exists():p0.symlink_to(who+".bam.csi")
        dest=out/(scenario+"-"+who+".g.vcf")
        broad(scenario+"-"+who,["HaplotypeCaller","-R",ref,"-I",input_,"-L",interval,"-ploidy",p,"-ERC","GVCF","-O",dest,"-OVI","false"])
        hold["caller"][who]=[(int(l[1]),l[3],l[4]) for l in rows(dest) if l[4]!="<NON_REF>"]
    assert any(x[0]==anchor and len(x[1])==4 for x in hold["caller"]["A"]),hold
    assert any(x[0]==snp and len(x[1])==1 for x in hold["caller"]["B"]),hold
    for order in ["ABC","CBA"]:
        stem=scenario+"-"+order
        g=out/(stem+".g.vcf")
        v=out/(stem+".vcf")
        inputs=[t for who in order for t in ("-V",out/(scenario+"-"+who+".g.vcf"))]
        broad(stem+"-combine",["CombineGVCFs","-R",ref,*inputs,"-O",g,"-OVI","false"])
        broad(stem+"-genotype",["GenotypeGVCFs","-R",ref,"-V",g,"-O",v,"-OVI","false"])
        records=rows(v)
        assert [int(l[1]) for l in records]==[anchor,snp],records
        assert "*" in records[1][4].split(","),records[1]
        hold["orders"][order]={"merged_count":len(rows(g)),"genotyped":records,"merged_csi":exact_csi(stem+"-merged",g),"final_csi":exact_csi(stem+"-final",v)}
    assert hold["orders"]["ABC"]["genotyped"]==hold["orders"]["CBA"]["genotyped"]
    assert rows(out/(scenario+"-ABC.g.vcf"))==rows(out/(scenario+"-CBA.g.vcf"))
r_case=P/"fixture/first"
commands={
"default-caller":["HaplotypeCaller","--rust-experimental","true","-R",ref,"-I",r_case/"A.bam","-L",interval,"-ERC","GVCF","-O",out/"rust-caller.g.vcf","-OVI","false"],
"mixed-caller":["HaplotypeCaller","--rust-experimental","true","-R",ref,"-I",r_case/"A.bam","-L",interval,"-ploidy","6","-ERC","GVCF","-O",out/"rust-mixed.g.vcf","-OVI","false"],
"combine":["CombineGVCFs","--rust-experimental","true","--rust-three-sample","true","-R",ref,"-V",out/"first-A.g.vcf","-V",out/"first-B.g.vcf","-V",out/"first-C.g.vcf","-O",out/"rust-combine.g.vcf","-OVI","false"],
"genotype":["GenotypeGVCFs","--rust-experimental","true","--rust-three-sample","true","-R",ref,"-V",out/"first-ABC.g.vcf","-O",out/"rust-final.vcf","-OVI","false"],
}
results["rust_core"]={}
for name,args in commands.items():
    # Use option spelling supported by installed Rust.
    args=["--create-output-variant-index" if x=="-OVI" else x for x in args]
    q=run("rust-"+name,[rust,*args])
    results["rust_core"][name]={"exit":q.returncode,"message":q.stderr.strip(),"output_exists":Path(args[args.index("-O")+1]).exists()}
results["independent_csi_queries"]=sum(
    len(r["merged_csi"])+len(r["final_csi"])
    for scenario in results["runs"].values()
    for r in scenario["orders"].values()
)
path=out/"results.json"
path.write_text(json.dumps(results,indent=2)+"\n")
print(path)
