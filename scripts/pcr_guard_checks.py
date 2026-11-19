#!/usr/bin/env python3
"""PCR options never widen the strict BAM caller input domain or permit partial output."""
import json,pathlib,random,subprocess
from bam_fixtures import header,record,bgzf,block
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/pcr-guards';W.mkdir(parents=True,exist_ok=True)
b=subprocess.run([R/'scripts/cargo-local','build','--release','--locked','--example','bam_multi_region','--message-format=json'],cwd=R,text=True,capture_output=True,check=True)
binary=next(x['executable'] for x in map(json.loads,b.stdout.splitlines()) if x.get('executable'));rng=random.Random(470084);g=''.join(rng.choice('ACGT') for _ in range(1000));fa=W/'ref.fa';write_reference(fa,[('chr1',g)]);bam=W/'reads.bam'
h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:r\tSM:sample_A\tPL:ILLUMINA\n');rf=g[230:311];alt=list(rf)
for i in [20,25]:alt[i]='ACGT'[('ACGT'.index(alt[i])+1)%4]
alt=''.join(alt);good=h+b''.join(record(name=f'r{i}',pos=230,seq=rf if i<10 else alt,cigar=((81,0),),qual=bytes([40]*81)) for i in range(20))
cases={'indel':bgzf(good+record(seq=rf,pos=230,cigar=((40,0),(1,1),(40,0)))),'paired':bgzf(good+record(seq=rf,pos=230,cigar=((81,0),),flag=1)),'partial_site':bgzf(good+record(seq=g[215:253],pos=215,cigar=((38,0),))),'late_corruption':bgzf(good)+block(b'\1\2')};results=[]
for name,data in cases.items():
 bam.write_bytes(data);before={p.name:p.read_bytes() for p in W.iterdir()}
 for model in ['CONSERVATIVE','AGGRESSIVE','HOSTILE']:
  p=subprocess.run([binary,bam,fa,'15','--multi-snps','--caller-fixed-likelihoods','--pcr-model',model],cwd=R,text=True,capture_output=True,timeout=30);assert p.returncode==2 and not p.stdout,(name,model,p)
  assert before=={q.name:q.read_bytes() for q in W.iterdir()};results.append({'case':name,'model':model,'error':p.stderr.strip()})
(R/'docs/pcr-guard-results.json').write_text(json.dumps({'stage':87,'cases':results,'all_no_stdout_and_input_unchanged':True},indent=2)+'\n');print(len(results),'guards passed')
