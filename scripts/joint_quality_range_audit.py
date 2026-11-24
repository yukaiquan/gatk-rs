#!/usr/bin/env python3
"""Bounded single-SNP continuous BQ evidence; untouched original full-row oracle."""
import argparse,pathlib,subprocess,json,hashlib,concurrent.futures
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--verify',action='store_true');p.add_argument('--cases',nargs='+');p.add_argument('--workers',type=int,default=3);a=p.parse_args();assert 1<=a.workers<=3;O=a.out.resolve();O.mkdir(parents=True,exist_ok=a.verify);F=a.prepared.resolve();J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==pin
EX=R/'target/debug/examples/rust_joint_dev';SNP=R/'target/debug/examples/isolated_snp_gvcf_dev';IV='chr1:301-750';names=['Z','M','H'];cases=[f'q{q}' for q in range(20,41)]+['within20-30','within25-35','within30-40','between20-40','alt-low','alt-high']+['q17','q18','q19']
if a.cases:
 assert set(a.cases)<=set(cases);cases=a.cases
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def run(cmd,rust=False):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env={'PATH':''} if rust else None,timeout=180)
def java(tool,ref,*args):
 r=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',ref,*args]);assert r.returncode==0,(tool,r.stderr[-1500:])
def diff(x,y):
 for i in range(max(len(x),len(y))):
  if x[i:i+1]!=y[i:i+1]:return {'row':i,'rust':x[i:i+1],'original':y[i:i+1]}
 return None
def task(case):
 d=O/case;d.mkdir(exist_ok=a.verify);ref=F/'n3_c2/ref.fa';bams=[d/(n+'.bam') for n in names];orig=[d/(n+'.original.g.vcf') for n in names];sources=[d/(n+'.rust.g.vcf') for n in names];boundary=case in ['q17','q18','q19']
 if not a.verify:
  genome=''.join(l for l in ref.read_text().splitlines() if not l.startswith('>'))
  for sample,bam in zip(names,bams):
   with pysam.AlignmentFile(str(F/'n3_c2'/(sample+'.bam')),'rb') as src,pysam.AlignmentFile(str(bam),'wb',header=src.header) as dst:
    for index,r in enumerate(src):
     alt=r.query_sequence[499-r.reference_start]!=genome[499]
     if case.startswith('q'):qs=[int(case[1:])]*r.query_length
     elif case.startswith('within'):
      lo,hi=map(int,case[6:].split('-'));qs=[lo+(r.reference_start+j+index)%(hi-lo+1) for j in range(r.query_length)]
     elif case=='between20-40':qs=[20+index%21]*r.query_length
     else:
      low=alt if case=='alt-low' else not alt
      qs=[(20 if low else 30)+(index+j)%11 for j in range(r.query_length)] if sample!='H' else [20+(index+j)%21 for j in range(r.query_length)]
     r.query_qualities=qs;dst.write(r)
   pysam.index(str(bam));java('HaplotypeCaller',ref,'-I',bam,'-L',IV,'-ERC','GVCF','-O',orig[names.index(sample)])
  for key,order in [('forward',[0,1,2]),('reverse',[2,1,0])]:
   m=d/(key+'.original.merge.vcf');java('CombineGVCFs',ref,*[x for i in order for x in ['-V',orig[i]]],'-O',m);java('GenotypeGVCFs',ref,'-V',m,'-O',d/(key+'.original.joint.vcf'))
  result={'case':case,'boundary':boundary,'hashes':{str(x):sha(x) for x in [ref,*bams,*orig,*d.glob('*.original.*vcf')]},'original_gvcfs':[rows(g) for g in orig]}
 else:
  manifest=json.loads((d/'oracle.json').read_text());assert all(sha(pathlib.Path(f))==s for f,s in manifest['hashes'].items()),'oracle changed';checks=[];failed=False
  for i in range(3):
   r=run([SNP,bams[i],ref,IV,sources[i]] if i<2 else [EX,'reference',ref,bams[i],IV,sources[i]],True)
   if boundary:
    match=r.returncode==2 and not sources[i].exists();checks.append({'stage':names[i],'rejected':match,'error':r.stderr});failed|=not match
   else:
    delta=diff(rows(sources[i]),rows(orig[i])) if r.returncode==0 else {'error':r.stderr};checks.append({'stage':names[i],'difference':delta,'rows':rows(sources[i]) if r.returncode==0 else []});failed|=delta is not None
  if not boundary and not failed:
   for key,order in [('forward',[0,1,2]),('reverse',[2,1,0])]:
    for mode in ['merge','joint']:
     out=d/(key+'.rust.'+mode+'.vcf');r=run([EX,mode,ref,out,*[sources[i] for i in order]],True);delta=diff(rows(out),rows(d/(key+'.original.'+mode+'.vcf'))) if r.returncode==0 else {'error':r.stderr};checks.append({'stage':key+'-'+mode,'difference':delta,'rows':rows(out) if r.returncode==0 else []});failed|=delta is not None
  out=d/'direct.vcf';r=run([EX,'bam',ref,out,IV,'--contributors',2,*bams],True)
  if boundary:match=r.returncode==2 and not out.exists();checks.append({'stage':'direct','rejected':match,'error':r.stderr});failed|=not match
  else:delta=diff(rows(out),rows(d/'forward.original.joint.vcf')) if r.returncode==0 else {'error':r.stderr};checks.append({'stage':'direct','difference':delta,'rows':rows(out) if r.returncode==0 else []});failed|=delta is not None
  result={'case':case,'boundary':boundary,'passed':not failed,'checks':checks}
 (d/('verification.json' if a.verify else 'oracle.json')).write_text(json.dumps(result,indent=2)+'\n');print(case,'PASS' if a.verify and result['passed'] else 'DIFFERENCE' if a.verify else 'oracle ready',flush=True);return result
with concurrent.futures.ThreadPoolExecutor(max_workers=a.workers) as pool:reports=list(pool.map(task,cases))
(O/('verification.json' if a.verify else 'oracle.json')).write_text(json.dumps({'jar_sha256':pin,'reports':reports},indent=2)+'\n')
if a.verify and not all(r['passed'] for r in reports):raise SystemExit(1)
