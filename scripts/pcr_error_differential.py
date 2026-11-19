#!/usr/bin/env python3
"""Read-oriented repeat units and PCR opening qualities against actual fixed original methods."""
import hashlib,itertools,json,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/pcr-error';W.mkdir(parents=True,exist_ok=True);J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-3000:]}')
 return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/PcrErrorProbe.java'])
b=run([R/'scripts/cargo-local','build','--release','--locked','--example','pcr_error','--message-format=json']);binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable'));java=['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PcrErrorProbe']
rng=random.Random(470087);seqs=[''.join(s) for n in range(1,6) for s in itertools.product('ACGT',repeat=n)]
for unit in ['A','AC','ACG','ACGT','ACGTA','ACGTAC','ACGTACG','ACGTACGA']:
 for count in [1,2,3,5,19,20,21,30]:
  for s in [unit*count,'GTT'+unit*count+'AAC','TTCTTCCCC'+unit*count]:seqs.extend([s,s.translate(str.maketrans('ACGT','TGCA'))[::-1]])
seqs+=[''.join(rng.choice('ACGTN') for _ in range(rng.randrange(1,150))) for _ in range(150)]+['A'*4096,'ACGT'*1024,'TTCTTCCCC']
profiles=[]
for seq in seqs:
 i=[rng.choice([0,1,9,10,20,33,39,40,45,127]) for _ in seq];d=[rng.choice([0,10,40,45,127]) for _ in seq]
 for model in ['NONE','CONSERVATIVE','AGGRESSIVE','HOSTILE']:profiles.append('\t'.join([model,seq,','.join(map(str,i)),','.join(map(str,d))]))
positions=0
for start in range(0,len(profiles),400):
 batch=profiles[start:start+400];payload='\n'.join(batch)+'\n';a=run([binary],payload).splitlines();b=run(java,payload).splitlines();assert len(a)==len(b)==len(batch)
 for p,x,y in zip(batch,a,b):
  assert x==y,(p[:100],x[:200],y[:200]);f=p.split('\t');g=x.split('\t');assert g[1].split(',')[-1]==f[2].split(',')[-1] and g[2].split(',')[-1]==f[3].split(',')[-1];positions+=len(f[1])
invalid=['BAD\tA\t45\t45','CONSERVATIVE\t\t\t','CONSERVATIVE\tAC\t45\t45','CONSERVATIVE\tX\t45\t45','CONSERVATIVE\tA\t128\t45','CONSERVATIVE\ta\t45\t45']
for v in invalid:
 p=proc([binary],profiles[0]+'\n'+v+'\n');assert p.returncode==2 and not p.stdout
summary={'stage':87,'profiles':len(profiles),'repeat_unit_and_count_positions':positions,'models':['NONE','CONSERVATIVE','AGGRESSIVE','HOSTILE'],'exact_original_arrays_and_units':True,'last_base_unchanged':True,'invalid_buffered_cases':len(invalid),'scope':'read-oriented original repeat search unit lengths1..8 capped20, PCR before general quality capping; no reference-based or reverse-complement transformation'}
(R/'docs/pcr-error-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
