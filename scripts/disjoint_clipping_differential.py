#!/usr/bin/env python3
"""Fixed original read-clipping comparisons; independently regenerated after recovery."""
import pathlib,subprocess,json,hashlib,random
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/disjoint-clipping';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(cmd,payload=None):
 p=subprocess.run(list(map(str,cmd)),cwd=R,input=payload,text=True,capture_output=True,timeout=240);assert p.returncode==0,p.stderr;return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/CallerQualityProbe.java',R/'tests/oracles/ReadClippingProbe.java'])
run([R/'scripts/cargo-local','build','--locked','--example','disjoint_clipping'])
java=['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.utils.pairhmm.ReadClippingProbe'];binary=R/'target/debug/examples/disjoint_clipping'
rng=random.Random(470098);checks=[];neg=[]
for op in 'ID':
 n=24 if op=='I' else 22;rows=[]
 for lh,rh in [(0,0),(3,0),(0,5),(3,5)]:
  cigar=(f'{lh}H' if lh else '')+f'10M2{op}12M'+(f'{rh}H' if rh else '')
  bases=''.join(rng.choices('ACGT',k=n));qs=[','.join(str(rng.randint(20,50)) for _ in range(n)) for _ in range(3)]
  rows.append('\t'.join([cigar,'100',bases,*qs,'60','AC'+bases+'GT']))
 for side,a,z in [('left',102,105),('right',115 if op=='I' else 117,119 if op=='I' else 121),('retained',102,119 if op=='I' else 121)]:
  payload='\n'.join(rows)+'\n';aa=run(java+[a,z],payload).splitlines();bb=run([binary,a,z,'indel'],payload).splitlines();assert len(aa)==len(bb)==4
  for original,native,row in zip(aa,bb,rows):
   o=original.split('\t');v=native.split('\t');assert o[:-1]==v[:-1],(row,a,z,o,v)
   checks.append({'operator':op,'side':side,'input_cigar':row.split('\t')[0],'window':[a,z],'start':int(v[0]),'cigar':v[1],'bases_and_all_quality_arrays_exact':True,'both_strands_verified':True})
 for a,z in [(109,115),(110,115),(108,110),(1,99)]:
  p=subprocess.run([str(binary),str(a),str(z),'indel'],input=rows[0]+'\n',text=True,capture_output=True);assert p.returncode and not p.stdout
  o=subprocess.run(list(map(str,java+[a,z])),input=rows[0]+'\n',text=True,capture_output=True)
  neg.append({'operator':op,'window':[a,z],'exit':p.returncode,'reason':p.stderr.strip(),'stdout_empty':True,'original_component_fields':o.stdout.strip().split('\t')[:6] if o.returncode==0 else None,'original_component_exit':o.returncode})
(R/'docs/disjoint-clipping-results.json').write_text(json.dumps({'stage':98,'scope':'component clipping, not variant re-anchoring or complete calling','checks':checks,'negative_checks':neg,'all_fields_exact':True},indent=2)+'\n');print(len(checks),'exact component cases;',len(neg),'explicit refusals')
