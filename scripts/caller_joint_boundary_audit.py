#!/usr/bin/env python3
"""Reproduce the missing Rust BAM-to-gVCF boundary; never synthesize producer output."""
import argparse, hashlib, json, pathlib, random, subprocess
from bam_fixtures import header, record, bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);p.add_argument('--reference-span',choices=['edge','padded'],default='padded');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
PIN=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
PY=R/'upstream/csi-oracle-venv/bin/python';CALL=R/'target/debug/examples/bounded_caller_dev';JOINT=R/'target/debug/examples/native_cohort_many_dev';env={'PATH':''}
def run(args,environment=None):return subprocess.run(list(map(str,args)),capture_output=True,text=True,env=environment,timeout=240)
def ok(args,environment=None):
 r=run(args,environment);assert r.returncode==0,(args,r.stderr[-3000:]);return r
commands=[]
def java(tool,*args):
 cmd=['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',O/'ref.fa',*args];r=ok(cmd);commands.append(list(map(str,cmd)));(O/f'oracle-{len(commands)}.log').write_text(r.stderr)
def rows(path):return [l for l in path.read_text().splitlines() if not l.startswith('#')]
def projection(path):
 result=[]
 for line in rows(path):
  f=line.split('\t');v=dict(zip(f[8].split(':'),f[9].split(':')));result.append([f[0],f[1],f[3],f[4],{k:v[k] for k in ['GT','PL','GQ','AD'] if k in v}])
 return result
def snapshot():return {str(p.relative_to(O)):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.rglob('*') if p.is_file()}
guards=[]
def reject(label,args):
 before=snapshot();r=run(args,env);assert r.returncode==2 and snapshot()==before,(label,r.returncode,r.stderr);guards.append({'case':label,'error':r.stderr.strip(),'unchanged':True})
rng=random.Random(710701);genome=''.join(rng.choice('ACGT') for _ in range(1600));write_reference(O/'ref.fa',[('chr1',genome)])
# Native merger validates the producer contig ID; preserve a standard FASTA header.
old=(O/'ref.fa').read_text().splitlines()[0];data=(O/'ref.fa').read_text();(O/'ref.fa').write_text(data.replace(old,'>chr1',1));fai=(O/'ref.fa.fai').read_text().split('\t');fai[2]='6';(O/'ref.fa.fai').write_text('\t'.join(fai))
checks=[];hashes={}
for sample,copies in [('A',6),('B',5),('C',4)]:
 h=header(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:{sample}\tPL:ILLUMINA\n',refs=(('chr1',1600),));reads=[]
 spans=([(300,750)] if a.reference_span=='edge' else [(290,780)]) if sample=='C' else [(360,650),(380,630)]
 for start,end in spans:
  for allele in [0,1]:
   for i in range(copies):
    seq=list(genome[start:end])
    if allele and sample!='C':seq[499-start]='ACGT'[('ACGT'.index(seq[499-start])+1)%4]
    b=bytearray(record(name=f'r{len(reads):03}',pos=start,seq=''.join(seq),cigar=((end-start,0),),qual=bytes([40]*len(seq))));b[13]=40;reads.append(bytes(b))
 bam=O/(sample+'.bam');bam.write_bytes(bgzf(h+b''.join(reads),47));hashes[bam.name]=hashlib.sha256(bam.read_bytes()).hexdigest()
 ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',bam])
 original=O/(sample+'.original.vcf');gvcf=O/(sample+'.g.vcf')
 java('HaplotypeCaller','-I',bam,'-L','chr1:301-750','-O',original)
 java('HaplotypeCaller','-I',bam,'-L','chr1:301-750','-ERC','GVCF','-O',gvcf)
 hashes[gvcf.name]=hashlib.sha256(gvcf.read_bytes()).hexdigest()
 base=[CALL,'--bam',bam,'--reference',O/'ref.fa','--interval','chr1:301-750']
 for access in ['scan','indexed']:
  dest=O/(sample+'.'+access+'.vcf')
  if sample=='C' and a.reference_span=='padded':
   reject('C-padded-'+access,base+['--access',access,'--output',dest]);assert 'quiet interval must contain every retained read completely' in guards[-1]['error'];continue
  ok(base+['--access',access,'--output',dest],env)
  assert projection(dest)==projection(original),(sample,access,projection(dest),projection(original))
  checks.append({'sample':sample,'access':access,'rust_rows':rows(dest),'original_rows':rows(original),'fields_exact':projection(dest)})
 for suffix in ['.g.vcf','.gvcf']:
  reject(sample+suffix,base+['--access','scan','--output',O/(sample+'.rejected'+suffix)])
 reject(sample+'ERC',base+['--access','scan','--output',O/(sample+'.rejected.vcf'),'-ERC','GVCF'])
 if (O/(sample+'.scan.vcf')).exists():reject(sample+'existing',base+['--access','scan','--output',O/(sample+'.scan.vcf')])
 print(sample,'caller checks complete; gVCF remains rejected',flush=True)
source=[O/(s+'.g.vcf') for s in 'ABC'];merged=O/'original.merged.vcf';final=O/'original.joint.vcf'
java('CombineGVCFs',*[x for path in source for x in ['-V',path]],'-O',merged);java('GenotypeGVCFs','-V',merged,'-O',final)
downstream=[]
for order in [source,source[::-1]]:
 key=''.join(x.name[0] for x in order);rm=O/(key+'.rust.merged.vcf');rj=O/(key+'.rust.joint.vcf')
 if a.reference_span=='edge':
  for mode,dest in [('merge-mixed',rm),('joint-mixed',rj)]:
   reject(key+mode+'positive-flat-tail',[JOINT,mode,O/'ref.fa',dest,*order]);assert 'unverified positive-minimum evidence' in guards[-1]['error']
  rj.write_text('existing user output\n')
  downstream.append({'order':key,'blocked':'positive-minimum flat reference block','original_intermediate':rows(merged),'original_final':rows(final)})
 else:
  ok([JOINT,'merge-mixed',O/'ref.fa',rm,*order],env);ok([JOINT,'joint-mixed',O/'ref.fa',rj,*order],env)
  assert rows(rm)==rows(merged) and rows(rj)==rows(final),(key,rows(rj),rows(final))
  downstream.append({'order':key,'intermediate_rows':rows(rm),'final_rows':rows(rj)})
 rust=[O/(s+'.scan.vcf') for s in 'ABC']
 if a.reference_span=='padded':continue # C has no accepted Rust VCF; do not substitute Java output.
 for mode in ['merge-mixed','joint-mixed']:
  reject(key+mode+'ordinary-input', [JOINT,mode,O/'ref.fa',O/(key+mode+'.rejected.vcf'),*(rust if key=='ABC' else rust[::-1])])
  reject(key+mode+'preserve', [JOINT,mode,O/'ref.fa',rj,*rust])
for name,h in hashes.items():assert hashlib.sha256((O/name).read_bytes()).hexdigest()==h
summary={'scope':'three synthetic samples, one same-ALT SNP, A/B heterozygous and C reference; not a Rust gVCF pipeline','reference_span':a.reference_span,'jar_sha256':PIN,'original_commands':commands,'hashes':hashes,'caller_checks':checks,'native_gvcf_rows':{s:rows(O/(s+'.g.vcf')) for s in 'ABC'},'downstream':downstream,'guards':guards,'first_missing_stage':'Rust reference-confidence gVCF emission (NON_REF likelihoods, reference blocks and raw annotations)','pipeline_enabled':False}
(O/'results.json').write_text(json.dumps(summary,indent=2)+'\n');print('PASS',len(checks),'caller comparisons;',len(downstream),'downstream observations;',len(guards),'guards; Rust gVCF unavailable')
