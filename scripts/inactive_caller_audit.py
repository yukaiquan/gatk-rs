#!/usr/bin/env python3
"""Synthetic inactive-domain observations; no real samples or reference data."""
import pathlib,subprocess,json,random,os,hashlib,sys
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/inactive-caller';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
py=R/'upstream/csi-oracle-venv/bin/python'
def proc(cmd,env=None):return subprocess.run(list(map(str,cmd)),cwd=R,env=env,capture_output=True,text=True,timeout=180)
def ok(cmd):
 p=proc(cmd);assert p.returncode==0,p.stderr[-3000:];return p.stdout
b=ok([R/'scripts/cargo-local','test','--release','--locked','--test','bounded_caller_api','--no-run','--message-format=json']);binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bounded_caller_api')
rng=random.Random(470108);genome=''.join(rng.choice('ACGT') for _ in range(1200))
H=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1200\n@RG\tID:r\tSM:synthetic108\tPL:ILLUMINA\n',refs=(('chr1',1200),))
cases=[('covered_whole',list(range(0,1200,200)),4,None,'whole'),('covered_interval',[300,500],4,'chr1:301-700','quiet'),('uncovered_tail',[300,500],4,None,'whole'),('empty_bam',[],4,None,'whole'),('no_coverage_interval',[100],4,'chr1:701-1000','padded'),('low_depth',list(range(0,1200,200)),1,None,'whole'),('interval_edge_uncovered',[301,500],4,'chr1:301-700','quiet')]
results=[]
for name,starts,n,interval,profile in cases:
 d=W/name;d.mkdir(exist_ok=True);write_reference(d/'ref.fa',[('chr1',genome)])
 rows=[dict(name=f'r{i}_{j}',pos=a,seq=genome[a:a+200],cigar=((200,0),),qual=bytes([40]*200)) for i,a in enumerate(starts) for j in range(n)]
 (d/'reads.bam').write_bytes(bgzf(H+b''.join(record(**r) for r in rows),53))
 for kind in ['bai','csi']:
  for suffix in ['bai','csi']:pathlib.Path(str(d/'reads.bam')+'.'+suffix).unlink(missing_ok=True)
  ok([py,'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index(*((["-c"] if sys.argv[2]=="csi" else [])+[sys.argv[1]]))',d/'reads.bam',kind])
  for model in ['CONSERVATIVE','NONE']:
   original=d/f'original-{kind}-{model}.vcf';original.unlink(missing_ok=True);igv=original.with_suffix('.igv');igv.unlink(missing_ok=True)
   args=[] if model=='CONSERVATIVE' else ['--pair-hmm-implementation','EXACT','--pcr-indel-model','NONE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1']
   oracle=proc(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',d/'ref.fa','-I',d/'reads.bam','-O',original,'--assembly-region-out',igv,*(['-L',interval] if interval else []),*args])
   data=original.read_text().splitlines() if original.exists() else []
   records=[v for v in data if v and not v.startswith('#')];header_line=next((v for v in data if v.startswith('#CHROM')),None)
   assert oracle.returncode==0 and header_line and not records,(name,oracle.stderr[-2000:])
   original_regions=[]
   for line in igv.read_text().splitlines()[2:]:
    _,a,z,feature,state=line.split('\t')
    if feature.startswith('size='):original_regions.append([int(a)+1,int(z),int(float(state)>0)])
   assert not any(r[2] for r in original_regions),(name,original_regions)
   for access in ['scan','indexed']:
    for policy in ['reject','covered_reference']:
     out=d/f'{kind}-{model}-{access}-{policy}.vcf';tr=out.with_suffix('.tsv');out.unlink(missing_ok=True);tr.unlink(missing_ok=True)
     env={k:v for k,v in os.environ.items() if not k.startswith(('GATK_RS_API_','GATK_RS_OWNERSHIP_'))};env.update(PATH='',GATK_RS_API_BAM=str(d/'reads.bam'),GATK_RS_API_FASTA=str(d/'ref.fa'),GATK_RS_API_MODEL=model,GATK_RS_API_PROFILE=profile,GATK_RS_API_ACCESS=access,GATK_RS_API_OUTPUT=str(out),GATK_RS_API_TRACE=str(tr),GATK_RS_API_INACTIVE=policy)
     if interval:env['GATK_RS_API_INTERVALS']=interval
     p=proc([binary,'--ignored','--exact','explicit_config','--nocapture'],env)
     if p.returncode:assert not out.exists() and not tr.exists()
     if '--verify' in sys.argv:
      success=name in ['covered_whole','covered_interval'] and policy=='covered_reference'
      assert (p.returncode==0)==success,(name,policy,p.stderr[-2000:])
      if success:
       lines=out.read_text().splitlines();assert all(v.startswith('#') for v in lines) and next(v for v in lines if v.startswith('#CHROM'))==header_line
       assert not any(v.startswith('REGION\t') and v.endswith('\t1') for v in tr.read_text().splitlines())
       native_regions=[[int(f[1]),int(f[2]),int(f[5])] for f in map(lambda v:v.split('\t'),tr.read_text().splitlines()) if f[0]=='REGION'];assert native_regions==original_regions,(name,native_regions,original_regions)
       ok([py,'-c','import pysam,sys;v=pysam.VariantFile(sys.argv[1]);assert list(v.header.samples)==["synthetic108"] and list(v)==[]',out])
     results.append(dict(case=name,index=kind,model=model,access=access,policy=policy,original_exit=oracle.returncode,original_records=len(records),original_regions=original_regions,original_sample=header_line.split('\t')[-1],rust_exit=p.returncode,rust_header_only=(p.returncode==0 and all(v.startswith('#') for v in out.read_text().splitlines())),no_output_on_failure=p.returncode==0 or (not out.exists() and not tr.exists()),reason=p.stderr.split('Err` value: ')[-1].split('\n')[0] if p.returncode else None))
 print(name,'observed',flush=True)
name='inactive-caller-results.json' if '--verify' in sys.argv else 'inactive-caller-observations.json'
(R/'docs'/name).write_text(json.dumps(dict(stage=108,synthetic_only=True,reference_sha256=hashlib.sha256(genome.encode()).hexdigest(),cases=results),indent=2)+'\n')
print(name,len(results))
