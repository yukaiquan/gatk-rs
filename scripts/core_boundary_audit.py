#!/usr/bin/env python3
"""Clean-build independent developer entry; synthetic fixtures and original oracle only."""
import pathlib,subprocess,tempfile,tarfile,io,os,json,random,hashlib,argparse
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work';PY=R/'upstream/csi-oracle-venv/bin/python';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(args,env=None):return subprocess.run(list(map(str,args)),cwd=R,capture_output=True,text=True,env=env,timeout=240)
def ok(args):
 p=run(args);assert p.returncode==0,p.stderr[-3000:];return p.stdout
def records(p):
 rows=[]
 for line in p.read_text().splitlines():
  if line.startswith('#'):continue
  f=line.split('\t');rows.append([f[0],f[1],f[3],f[4],{k:v for k,v in zip(f[8].split(':'),f[9].split(':')) if k in ['GT','PL','GQ','AD']}])
 return rows
checks=[]
with tempfile.TemporaryDirectory(prefix='quality-boundary-',dir=W) as tmp:
 root=pathlib.Path(tmp);build=root/'candidate';build.mkdir()
 with tarfile.open(fileobj=io.BytesIO(subprocess.check_output(['git','archive','HEAD'],cwd=R))) as tar:tar.extractall(build,filter='data')
 original=subprocess.check_output(['git','show','1c3d4fe4e7814409715e42e1153f27f74d72abb6:src/bounded_caller/mod.rs'],cwd=R,text=True);lo=original.index('fn supported_base_qualities(');hi=original.index('/// Compute only.',lo)
 bypass=original[:lo]+"fn supported_base_qualities(q: &[u8], _: bool) -> bool { q.iter().all(|q| (9..=41).contains(q)) }\n\n"+original[hi:]
 bypass=bypass.replace('    let config = BandPass::default();', '    eprintln!("STAGE_ACTIVITY {:?}", probs.iter().enumerate().filter(|(_,p)| **p>0.0).map(|(i,p)| (i+domain_start as usize,*p)).collect::<Vec<_>>());\n    let config = BandPass::default();')
 bypass=bypass.replace('    let active: Vec<_>', '    eprintln!("STAGE_REGIONS {:?}", regions.iter().map(|r| (r.start,r.end,r.active)).collect::<Vec<_>>());\n    let active: Vec<_>')
 bypass=bypass.replace('        for e in &events {', '        eprintln!("STAGE_CANDIDATES {}", assembly.candidates.len());\n        for e in &events {\n            eprintln!("STAGE_EVENT {} {} {} {}",e.start,e.end,String::from_utf8_lossy(&e.reference),String::from_utf8_lossy(&e.alternate));')
 executables={}
 for threshold in [18]:
  source=bypass.replace('ref_vs_any_likelihoods(&pile[i], 2, 18)',f'ref_vs_any_likelihoods(&pile[i], 2, {threshold})')
  (build/'src/bounded_caller/mod.rs').write_text(source)
  ok([R/'scripts/cargo-local','build','--manifest-path',build/'Cargo.toml','--target-dir',build/f'target{threshold}','--release','--locked','--offline','--example','bounded_caller_dev'])
  executables[threshold]=build/f'target{threshold}/release/examples/bounded_caller_dev'
 ok([R/'scripts/cargo-local','build','--release','--locked','--example','bounded_caller_dev'])
 production=R/'target/release/examples/bounded_caller_dev';env={'PATH':''}
 ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',root,R/'tests/oracles/LowQualityActivityProbe.java'])
 for snp_position in [500,507,508,550]:
  case,bq,mq='mixed','site10',60
  d=root/f'{case}-{snp_position}-{bq}-{mq}';d.mkdir();rng=random.Random(710703 if case=='mixed' else 710701);genome=''.join(rng.choice('ACGT') for _ in range(1600));write_reference(d/'ref.fa',[('chr1',genome)])
  h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:synthetic111\tPL:ILLUMINA\n',refs=(('chr1',1600),));rows=[]
  spans=[(300,750)] if case=='reference' else [(360,650),(380,630)]
  for a,z in spans:
   for allele in [0,1]:
    for j in range(6):
     seq=list(genome[a:z]);cigar=((z-a,0),)
     if allele and case!='reference':
      seq[snp_position-1-a]='ACGT'[('ACGT'.index(seq[snp_position-1-a])+1)%4]
      if case=='mixed':
       base=next(x for x in 'ACGT' if x not in genome[549:551]);seq[550-a:550-a]=[base];cigar=((550-a,0),(1,1),(z-550,0))
     qualities=[40]*len(seq)
     if bq!='baseline':
      q=int(bq[-2:]);center=snp_position-1-a+(5 if bq.startswith('near') else 0)
      positions=range(0,5) if bq.startswith('left') else range(len(seq)-5,len(seq)) if bq.startswith('right') else range(center-2,center+3)
      for pos in positions:qualities[pos]=q
     rows.append(record(name=f'r{len(rows):03}',pos=a,seq=''.join(seq),cigar=cigar,qual=bytes(qualities)))

  rows=[r[:13]+bytes([40+i%21 if mq==50 else mq])+r[14:] for i,r in enumerate(rows)]
  (d/'reads.bam').write_bytes(bgzf(h+b''.join(rows),47))
  ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',d/'reads.bam'])
  oracle=d/'original.vcf';op=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',d/'ref.fa','-I',d/'reads.bam','-L','chr1:301-750','-O',oracle,'--assembly-region-out',d/'regions.igv']);assert op.returncode==0,op.stderr[-1000:]
  args=['--bam',d/'reads.bam','--reference',d/'ref.fa','--interval','chr1:301-750','--access','scan']
  protected=d/'production.vcf';p=run([production,*args,'--output',protected],env);assert p.returncode and not protected.exists()
  versions=[]
  for threshold,exe in executables.items():
   out=d/f'probe{threshold}.vcf';p=run([exe,*args,'--output',out],env)
   versions.append(dict(activity_threshold=threshold,exit=p.returncode,records=records(out) if p.returncode==0 else None,diagnostic=p.stderr.strip()))
  activity=ok(['java','-XX:-UsePerfData','-cp',str(root)+':'+str(J),'org.broadinstitute.hellbender.tools.walkers.haplotypecaller.LowQualityActivityProbe',d/'reads.bam',d/'ref.fa','10']).splitlines()
  checks.append(dict(snp_position=snp_position,case=case,quality_profile=bq,mapq=mq,original_records=records(oracle),original_regions=(d/'regions.igv').read_text(),original_activity_near_site=[line for line in activity if int(line.split('\t')[0]) in list(range(496,504))+list(range(547,554))],production_refused=True,temporary_candidates=versions))
  print(case,bq,mq,snp_position,'observed',flush=True)
 ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',root,R/'tests/oracles/CoreBoundaryWindowProbe.java'])
 trimming=[]
 for pos in [500,507,508]:
  ref=genome[pos-1];alt='ACGT'[('ACGT'.index(ref)+1)%4];anchor=genome[549];ins=next(x for x in 'ACGT' if x not in genome[549:551]);events=f'{pos},{ref},{alt};550,{anchor},{anchor+ins}'
  payload='\t'.join([genome,'508','593','408','693',events])+'\n'
  p=subprocess.run(['java','-XX:-UsePerfData','-cp',str(root)+':'+str(J),'CoreBoundaryWindowProbe'],input=payload,text=True,capture_output=True,check=True)
  trimming.append(dict(snp_position=pos,input_core=[508,593],input_events=events,original_core_and_padded=list(map(int,p.stdout.strip().split('\t')))))
 result=dict(stage=117,candidate_only=True,synthetic_only=True,original_version='4.7.0.0',checks=checks,original_commands=4,original_trimming=trimming)
(R/'docs/core-boundary-calls.json').write_text(json.dumps(result,indent=2)+'\n')
