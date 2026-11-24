#!/usr/bin/env python3
"""Same-input single-SNP Q30/Q40 mixture oracle and staged Rust acceptance."""
import argparse,pathlib,subprocess,json,hashlib,concurrent.futures
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--verify',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=a.verify);F=a.prepared.resolve();J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==pin
EX=R/'target/debug/examples/rust_joint_dev';SNP=R/'target/debug/examples/isolated_snp_gvcf_dev';IV='chr1:301-750';names=['Z','M','H'];cases=['within','between','alt-low','alt-high']
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def run(cmd,rust=False):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env={'PATH':''} if rust else None,timeout=180)
def ok(cmd):
 r=run(cmd);assert r.returncode==0,(cmd,r.stderr[-1500:])
def java(tool,ref,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',ref,*args])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def firstdiff(x,y):
 for i in range(max(len(x),len(y))):
  if x[i:i+1]!=y[i:i+1]:return {'row':i,'rust':x[i:i+1],'original':y[i:i+1]}
 return None
reports=[]
for case in cases:
 d=O/case;d.mkdir(exist_ok=a.verify);ref=F/'n3_c2/ref.fa';bams=[d/(n+'.bam') for n in names];orig=[d/(n+'.original.g.vcf') for n in names];sources=[d/(n+'.rust.g.vcf') for n in names]
 if not a.verify:
  genome=''.join(l for l in ref.read_text().splitlines() if not l.startswith('>'))
  for sample,bam in zip(names,bams):
   with pysam.AlignmentFile(str(F/'n3_c2'/(sample+'.bam')),'rb') as src,pysam.AlignmentFile(str(bam),'wb',header=src.header) as dst:
    for index,r in enumerate(src):
     offset=499-r.reference_start;alt=r.query_sequence[offset]!=genome[499]
     if case=='within':q=[30 if (r.reference_start+j)//17%2 else 40 for j in range(r.query_length)]
     elif case=='between':q=[30 if index%2 else 40]*r.query_length
     else:
      low=alt if case=='alt-low' else not alt
      q=[30 if low else 40]*r.query_length if sample!='H' else [30 if (index+j//23)%2 else 40 for j in range(r.query_length)]
     r.query_qualities=q;dst.write(r)
   pysam.index(str(bam))
  with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(lambda i:java('HaplotypeCaller',ref,'-I',bams[i],'-L',IV,'-ERC','GVCF','-O',orig[i]),range(3)))
  for key,order in [('forward',[0,1,2]),('reverse',[2,1,0])]:
   m=d/(key+'.original.merge.vcf');java('CombineGVCFs',ref,*[x for i in order for x in ['-V',orig[i]]],'-O',m);java('GenotypeGVCFs',ref,'-V',m,'-O',d/(key+'.original.joint.vcf'))
  reports.append({'case':case,'original_gvcfs':[rows(g) for g in orig],'hashes':{str(x):sha(x) for x in [ref,*bams,*orig]}});(O/'oracle.json').write_text(json.dumps({'jar_sha256':pin,'reports':reports},indent=2)+'\n');print(case,'oracle complete',flush=True);continue
 checks=[];failed=False
 for i in range(3):
  r=run([SNP,bams[i],ref,IV,sources[i]] if i<2 else [EX,'reference',ref,bams[i],IV,sources[i]],True)
  diff=firstdiff(rows(sources[i]),rows(orig[i])) if r.returncode==0 else {'error':r.stderr}
  checks.append({'stage':names[i],'difference':diff,'rows':rows(sources[i]) if r.returncode==0 else []});failed|=diff is not None
 if not failed:
  for key,order in [('forward',[0,1,2]),('reverse',[2,1,0])]:
   for mode in ['merge','joint']:
    out=d/(key+'.rust.'+mode+'.vcf');r=run([EX,mode,ref,out,*[sources[i] for i in order]],True);diff=firstdiff(rows(out),rows(d/(key+'.original.'+mode+'.vcf'))) if r.returncode==0 else {'error':r.stderr};checks.append({'stage':key+'-'+mode,'difference':diff,'rows':rows(out) if r.returncode==0 else []});failed|=diff is not None
  out=d/'direct.vcf';r=run([EX,'bam',ref,out,IV,'--contributors',2,*bams],True);diff=firstdiff(rows(out),rows(d/'forward.original.joint.vcf')) if r.returncode==0 else {'error':r.stderr};checks.append({'stage':'direct','difference':diff,'rows':rows(out) if r.returncode==0 else []});failed|=diff is not None
 reports.append({'case':case,'passed':not failed,'checks':checks});print(case,'PASS' if not failed else 'DIFFERENCE',flush=True)
(O/('verification.json' if a.verify else 'oracle.json')).write_text(json.dumps({'jar_sha256':pin,'reports':reports},indent=2)+'\n')

if a.verify and not all(r["passed"] for r in reports):raise SystemExit(1)
