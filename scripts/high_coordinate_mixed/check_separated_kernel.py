"""Whole-request development evidence, annotations and continuous blocks; no CLI admission."""
import argparse,ast,hashlib,json,os,re,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','probe','records-probe','binary','jar','shared-bam','shared-reference','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();out=a.output.resolve();out.mkdir(exist_ok=False);started=time.monotonic()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
locks=json.loads((f/'results.json').read_text())['input_sha256']
for n,h in locks.items():assert sha(f/n)==h
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
r={'commands':{},'runs':{},'inputs':locks,'complete':False}
def save():
 r['seconds']=time.monotonic()-started;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(label,cmd,rust=True):
 q=subprocess.run([str(x) for x in cmd],capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}));r['commands'][label]=list(map(str,cmd));r['runs'][label]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None};(out/(label+'.stdout')).write_text(q.stdout);(out/(label+'.stderr')).write_text(q.stderr);save();return q
bam=f/'reads.bam';ref=f/'ref.fa';interval='separatedSynthetic:400-1600'
q=run('Broad',['java','-Xmx512m','-jar',a.jar.resolve(),'HaplotypeCaller','-R',ref,'-I',bam,'-L',interval,'-ERC','GVCF','--create-output-variant-index','false','--assembly-region-out',out/'regions.igv','--debug-assembly','true','--verbosity','DEBUG','-O',out/'Broad.g.vcf'],False);assert q.returncode==0
broadlog=q.stderr
q=run('trace',[a.probe.resolve(),bam,ref,interval]);assert q.returncode==0;trace=q.stdout
q=run('records',[a.records_probe.resolve(),'separated',bam,ref,interval]);assert q.returncode==0
actual=[l for l in q.stdout.splitlines() if not l.startswith('#')];expected=[l for l in (out/'Broad.g.vcf').read_text().splitlines() if not l.startswith('#')]
r['full_rows']={'counts':[len(actual),len(expected)],'equal':actual==expected,'first_difference':next(({'row':i+1,'Rust':x,'Broad':y} for i,(x,y) in enumerate(zip(actual,expected)) if x!=y),None)};save();assert actual==expected and len(actual)==41
(out/'Rust.g.vcf').write_text(q.stdout)
with pysam.VariantFile(str(out/'Rust.g.vcf')) as v:assert len(list(v))==41
active=[tuple(map(int,x)) for x in re.findall(r'Assembling separatedSynthetic:(\d+)-(\d+) with (\d+) reads:.*overlap region = separatedSynthetic:(\d+)-(\d+)',broadlog)]
trim=[tuple(map(int,x)) for x in re.findall(r'Trimmed region to separatedSynthetic:(\d+)-(\d+)',broadlog)]
rust_regions=[tuple(map(int,l.split('\t')[1:5])) for l in trace.splitlines() if l.startswith('REGION\t') and l.endswith('\t1')]
windows=[tuple(map(int,l.split('\t')[2:4])) for l in trace.splitlines() if l.startswith('WINDOW\t')]
assert len(active)==2 and [(a,b,p,z) for a,b,n,p,z in active]==rust_regions and trim==windows
r['regions']={'Broad_active_padded_count':active,'Rust_active_padded':rust_regions,'Broad_trim':trim,'Rust_window':windows}
with pysam.AlignmentFile(str(bam)) as inp:reads=list(inp)
sets=[];r['sites']=[]
for line in trace.splitlines():
 if not line.startswith('SITE\t'):continue
 c=line.split('\t');pos=int(c[1]);names=set(c[8].split(','));sets.append(names)
 selected=[x for x in active if x[0]<=pos<=x[1]];assert len(selected)==1
 lo,hi=selected[0][3:];overlap={read.query_name for read in reads if read.reference_start<hi and read.reference_end>=lo};assert names==overlap and len(names)==selected[0][2]
 row=next(l.split('\t') for l in expected if int(l.split('\t')[1])==pos);v=dict(zip(row[8].split(':'),row[9].split(':')))
 got={'GT':ast.literal_eval(c[4][5:-1]),'GQ':int(c[5]),'AD':ast.literal_eval(c[6][5:-1]),'PL':list(map(int,c[7].split(',')))};want={'GT':list(map(int,v['GT'].split('/'))),'GQ':int(v['GQ']),'AD':list(map(int,v['AD'].split(','))),'PL':list(map(int,v['PL'].split(',')))};assert got==want
 r['sites'].append({'position':pos,'read_count':len(names),'same_padded_membership':True,'actual':got,'expected':want})
assert len(sets)==2 and not sets[0]&sets[1]
r['negative']={}
for label in ('Q38','mixed-quality'):
 bad=out/(label+'.bam')
 with pysam.AlignmentFile(str(bam)) as inp,pysam.AlignmentFile(str(bad),'wb',header=inp.header) as dst:
  for read in inp:
   q=read.query_qualities
   if label=='Q38':q=type(q)('B',[38]*len(q))
   else:q[0]=40
   read.query_qualities=q;dst.write(read)
 q=run(label,[a.records_probe.resolve(),'separated',bad,ref,interval]);assert q.returncode==2 and not q.stdout;r['negative'][label]=q.stderr.strip()
q=run('shared-reads',[a.records_probe.resolve(),'separated',a.shared_bam.resolve(),a.shared_reference.resolve(),'artificialHigh:900-1400']);assert q.returncode==2 and not q.stdout;r['negative']['shared-reads']=q.stderr.strip()
for name,interval in [('whole','400-1600'),('left','400-999')]:
 dest=out/(name+'.public.g.vcf');q=run(name+'-public',[a.binary.resolve(),'HaplotypeCaller','-R',ref,'-I',bam,'-L','separatedSynthetic:'+interval,'-ERC','GVCF','--create-output-variant-index','false','--rust-experimental','true','-O',dest]);assert q.returncode==2 and not dest.exists();r['negative'][name+'-public']=q.stderr.strip()
r['complete']=True;save();print(json.dumps({'full_rows':r['full_rows'],'regions':r['regions'],'negative':r['negative'],'seconds':r['seconds']},indent=2))
