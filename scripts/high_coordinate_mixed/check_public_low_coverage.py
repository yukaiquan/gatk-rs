"""One locked artificial low-coverage differential, without relaxing Caller guards."""
import argparse, hashlib, json, os, subprocess, time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for name in ('fixture','binary','jar','output'): p.add_argument('--'+name,type=Path,required=True)
p.add_argument("--expect-rank-rejection", action="store_true")
a=p.parse_args(); f=a.fixture.resolve(); out=a.output.resolve(); binary=a.binary.resolve(); jar=a.jar.resolve()
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
locks=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for name,value in locks['inputs'].items(): assert sha(f/name)==value,name
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
out.mkdir(exist_ok=False); start=time.monotonic()
with pysam.AlignmentFile(str(f/'A.bam'),'rb') as src, pysam.FastaFile(str(f/'ref.fa')) as ref:
    reads=list(src); events=set()
    for r in reads:
        assert r.cigartuples==[(0,r.query_length)] and r.flag in (0,16)
        events.update((r.reference_name,r.reference_start+i,b,q) for i,(b,q) in enumerate(zip(ref.fetch(r.reference_name,r.reference_start,r.reference_end),r.query_sequence)) if b!=q)
    assert len(events)==1
    contig,pos,rb,alt=events.pop(); chosen=[]
    for base in (rb,alt):
        candidates=[r for r in reads if r.query_sequence[pos-r.reference_start]==base]
        # Earliest forward and earliest reverse observation: two reads per allele.
        for flag in (0,16): chosen.append(next(r for r in candidates if r.flag==flag))
    chosen.sort(key=lambda r:r.reference_start)
    with pysam.AlignmentFile(str(out/'low.bam'),'wb',header=src.header) as dst:
        for r in chosen: dst.write(r)
pysam.index(str(out/'low.bam'))
report={'input_sha256':{n:sha(out/n) for n in ('low.bam','low.bam.bai')},'binary_sha256':sha(binary),'support':{'REF':2,'ALT':2},'position':pos+1,'runs':{},'commands':{}}
common=['HaplotypeCaller','-R',str(f/'ref.fa'),'-I',str(out/'low.bam'),'-L',contig+':900-1400','-ERC','GVCF','--create-output-variant-index','false']
for impl,prefix,extra in [('Broad',['java','-Xmx512m','-jar',str(jar)],[]),('Rust',[str(binary)],['--rust-experimental','true'])]:
    target=out/(impl+'.g.vcf');cmd=prefix+common+extra+['-O',str(target)]
    q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if impl=='Rust' else {}))
    (out/(impl+'.log')).write_text(q.stdout+q.stderr);report['commands'][impl]=cmd
    report['runs'][impl]={'status':q.returncode,'output_exists':target.exists(),'error':q.stderr if q.returncode else None}
    if q.returncode==0:
        rows=[x for x in target.read_text().splitlines() if not x.startswith('#')]
        report['runs'][impl]['rows']=rows
        with pysam.VariantFile(str(target)) as v: report['runs'][impl]['htslib_records']=sum(1 for _ in v)
    else: assert not target.exists(),'rejected input published output'
assert report['runs']['Broad']['status']==0
if report['runs']['Rust']['status']==0:
    def norm(rows):
        result=[]
        for row in rows:
            c=row.split('\t');c[7]=';'.join(sorted(c[7].split(';')));result.append(c)
        return result
    x=norm(report['runs']['Rust']['rows']);y=norm(report['runs']['Broad']['rows'])
    report['equal']=x==y
    report['first_difference']=next(({'row':i+1,'Rust':r,'Broad':b} for i,(r,b) in enumerate(zip(x,y)) if r!=b),None)
else: report['equal']=False;report['first_blocker']='Rust Caller rejected before output'
report['seconds']=time.monotonic()-start
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k not in ('runs','commands')}))
print(json.dumps({k:{a:b for a,b in v.items() if a!='rows'} for k,v in report['runs'].items()}))

# Freeze the observed independent oracle and the deliberate no-output boundary.
assert hashlib.sha256(("\n".join(report["runs"]["Broad"]["rows"])+"\n").encode()).hexdigest()=='f10ad398e6f3d4853f2cda1d3f7f68617a98853662d43b670ec8f0b597e7d903'
if a.expect_rank_rejection:
    assert report["runs"]["Rust"]["status"]==2
    assert report["runs"]["Rust"]["error"].strip()=="ERROR: rank sum requires nonempty groups and at least one group >=10"
    assert not report["runs"]["Rust"]["output_exists"]
else:
    assert report["equal"], report.get("first_difference", report.get("first_blocker"))
