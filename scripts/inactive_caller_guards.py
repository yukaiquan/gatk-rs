#!/usr/bin/env python3
"""Guard inactive success against weak variants, corruption, and output collisions."""
import pathlib,subprocess,json,os,random
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/inactive-guards';W.mkdir(parents=True,exist_ok=True)
b=subprocess.check_output([R/'scripts/cargo-local','test','--release','--locked','--test','bounded_caller_api','--no-run','--message-format=json'],cwd=R,text=True)
exe=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bounded_caller_api')
def fixture(name,depth=4,variant=False,active=False):
 d=W/name;d.mkdir(exist_ok=True);rng=random.Random(710701 if active else 470108);length=1600 if active else 200;genome=''.join(rng.choice('ACGT') for _ in range(length));write_reference(d/'ref.fa',[('chr1',genome)])
 h=header(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{length}\n@RG\tID:r\tSM:synthetic108\tPL:ILLUMINA\n',refs=(('chr1',length),));rows=[]
 for a,z in ([(360,650),(380,630)] if active else [(0,200)]):
  for i in range(depth):
   seq=list(genome[a:z]);pos=500 if active else 100
   if (active and i>=depth//2) or (variant and i==depth-1):seq[pos-a-1]='ACGT'[('ACGT'.index(seq[pos-a-1])+1)%4]
   rows.append(record(name=f'r{len(rows)}',pos=a,seq=''.join(seq),cigar=((z-a,0),),qual=bytes([40]*(z-a))))
 raw=bgzf(h+b''.join(rows),53);(d/'reads.bam').write_bytes(raw);return d,raw
def call(d,policy='covered_reference',access='scan',profile='whole',label='result'):
 out=d/(label+'.vcf');trace=d/(label+'.tsv')
 env={k:v for k,v in os.environ.items() if not k.startswith(('GATK_RS_API_','GATK_RS_OWNERSHIP_'))};env.update(PATH='',GATK_RS_API_BAM=str(d/'reads.bam'),GATK_RS_API_FASTA=str(d/'ref.fa'),GATK_RS_API_PROFILE=profile,GATK_RS_API_ACCESS=access,GATK_RS_API_MODEL='NONE',GATK_RS_API_INACTIVE=policy,GATK_RS_API_OUTPUT=str(out),GATK_RS_API_TRACE=str(trace))
 p=subprocess.run([exe,'--ignored','--exact','explicit_config','--nocapture'],env=env,cwd=R,text=True,capture_output=True,timeout=120)
 return p,out,trace
checks=[]
for name in ['weak_variant','depth129','late_crc','corrupt_bai','corrupt_csi','unsupported_profile','output_collision']:
 d,raw=fixture(name,128 if name=='weak_variant' else 129 if name=='depth129' else 4,variant=name=='weak_variant')
 for path in [d/'result.vcf',d/'result.tsv',d/'reads.bam.bai',d/'reads.bam.csi']:path.unlink(missing_ok=True)
 if name=='late_crc':
  raw=bytearray(raw);at=0;blocks=[]
  while at<len(raw):n=int.from_bytes(raw[at+16:at+18],'little')+1;blocks.append((at,n));at+=n
  a,n=blocks[-2];raw[a+n-8]^=1;(d/'reads.bam').write_bytes(raw)
 if name.startswith('corrupt_'):(d/('reads.bam.'+name.split('_')[1])).write_bytes(b'broken')
 if name=='output_collision':(d/'result.vcf').write_bytes(b'preserve existing user output\n')
 before={p.name:p.read_bytes() for p in d.iterdir() if p.is_file()}
 p,out,trace=call(d,access='indexed' if name.startswith('corrupt_') else 'scan',profile='shared_reference' if name=='unsupported_profile' else 'whole')
 assert p.returncode and not trace.exists(),(name,p.stdout)
 assert {p.name:p.read_bytes() for p in d.iterdir() if p.is_file()}==before,name
 assert not any(p.name.startswith('.gatk-rust-output-') for p in d.iterdir())
 checks.append(dict(case=name,refused=True,existing_files_unchanged=True,no_new_output_or_staging=True,reason=p.stderr.split('Err` value: ')[-1].split('\n')[0]))
d,_=fixture('existing_active',depth=12,active=True);outputs=[]
for policy in ['reject','covered_reference']:
 for path in [d/(policy+'.vcf'),d/(policy+'.tsv')]:path.unlink(missing_ok=True)
 p,out,trace=call(d,policy=policy,label=policy);assert p.returncode==0,p.stderr
 outputs.append((out.read_bytes(),trace.read_bytes()))
assert outputs[0]==outputs[1]
(R/'docs/inactive-caller-guards.json').write_text(json.dumps(dict(stage=108,guards=checks,active_call_both_policies_byte_identical=True),indent=2)+'\n')
print('7 guards passed; existing active result identical across policies')
