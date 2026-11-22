#!/usr/bin/env python3
"""Independent shared-API acceptance of one quiet contiguous interval union."""
import pathlib,json,subprocess,os,random,hashlib,tempfile,sys
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work';W.mkdir(exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
PY=R/'upstream/csi-oracle-venv/bin/python'
def proc(cmd,env=None):return subprocess.run(list(map(str,cmd)),cwd=R,env=env,capture_output=True,text=True,timeout=180)
def ok(cmd):
 p=proc(cmd);assert p.returncode==0,p.stderr[-3000:];return p.stdout
b=ok([R/'scripts/cargo-local','test','--release','--locked','--test','bounded_caller_api','--no-run','--message-format=json']);exe=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bounded_caller_api')
requests={'single':['chr1:301-750'],'duplicate':['chr1:301-750','chr1:301-750'],'overlap':['chr1:301-560','chr1:500-750'],'reversed_overlap':['chr1:500-750','chr1:301-560'],'adjacent':['chr1:301-550','chr1:551-750']}
negative={'cuts_read':['chr1:401-750'],'active_endpoint':['chr1:500-750'],'disconnected':['chr1:301-550','chr1:600-750'],'zero_start':['chr1:0-750'],'past_end':['chr1:301-1601'],'past_contig':['chr1:1601-1800'],'unknown':['missing:301-750'],'whole_hides_invalid':['chr1','chr1:1601-1800']}
if '--edges' in sys.argv:
 requests={'touch_read_edges':['chr1:361-650']};negative={}
controlled=['--pair-hmm-implementation','EXACT','--pcr-indel-model','NONE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1']
def records(p):
 result=[]
 if not p.exists():return result
 for line in p.read_text().splitlines():
  if not line or line.startswith('#'):continue
  f=line.split('\t');result.append(dict(site=[f[i] for i in [0,1,3,4]],fields={k:v for k,v in zip(f[8].split(':'),f[9].split(':')) if k in ['GT','PL','GQ','AD']}))
 assert len({tuple(r['site']) for r in result})==len(result),'duplicate calls'
 return result
checks=[];guards=[];hashes={};original_count=0
with tempfile.TemporaryDirectory(prefix='interval-acceptance-',dir=W) as temp:
 root=pathlib.Path(temp)
 for case,seed,ins in [('snp',710701,None),('snp_insertion',710703,550)]:
  d=root/case;d.mkdir();rng=random.Random(seed);genome=''.join(rng.choice('ACGT') for _ in range(1600));write_reference(d/'ref.fa',[('chr1',genome)])
  H=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:synthetic109\tPL:ILLUMINA\n',refs=(('chr1',1600),));rows=[]
  for a,z in [(360,650),(380,630)]:
   for allele in [0,1]:
    for j in range(6):
     seq=list(genome[a:z]);cigar=((z-a,0),)
     if allele:
      seq[499-a]='ACGT'[('ACGT'.index(seq[499-a])+1)%4]
      if ins:
       base=next(x for x in 'ACGT' if x not in genome[ins-1:ins+1]);seq[ins-a:ins-a]=[base];cigar=((ins-a,0),(1,1),(z-ins,0))
     rows.append(record(name=f'r{len(rows):03}',pos=a,seq=''.join(seq),cigar=cigar,qual=bytes([40]*len(seq))))
  (d/'reads.bam').write_bytes(bgzf(H+b''.join(rows),47));hashes[case]={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in d.iterdir()};canonical={}
  for kind in ['bai','csi']:
   for suffix in ['bai','csi']:pathlib.Path(str(d/'reads.bam')+'.'+suffix).unlink(missing_ok=True)
   ok([PY,'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index(*((["-c"] if sys.argv[2]=="csi" else [])+[sys.argv[1]]))',d/'reads.bam',kind])
   for model in ['CONSERVATIVE','NONE']:
    for label,ivs in {**requests,**(negative if case=='snp' else {})}.items():
     base=f'{kind}-{model}-{label}';oracle=d/(base+'-original.vcf');igv=d/(base+'.igv')
     args=[] if model=='CONSERVATIVE' else controlled
     original=proc(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',d/'ref.fa','-I',d/'reads.bam','-O',oracle,'--assembly-region-out',igv,*sum((['-L',v] for v in ivs),[]),*args]);original_count+=1
     cores=[]
     if original.returncode==0:
      for line in igv.read_text().splitlines()[2:]:
       _,a,z,feature,state=line.split('\t')
       if feature.startswith('size='):cores.append([int(a)+1,int(z),int(float(state)>0)])
     for access in ['scan','indexed']:
      out=d/(base+'-'+access+'.vcf');trace=out.with_suffix('.tsv')
      env={k:v for k,v in os.environ.items() if not k.startswith(('GATK_RS_API_','GATK_RS_OWNERSHIP_'))};env.update(PATH='',GATK_RS_API_BAM=str(d/'reads.bam'),GATK_RS_API_FASTA=str(d/'ref.fa'),GATK_RS_API_MODEL=model,GATK_RS_API_PROFILE='quiet',GATK_RS_API_ACCESS=access,GATK_RS_API_INTERVALS=';'.join(ivs),GATK_RS_API_INACTIVE='reject',GATK_RS_API_OUTPUT=str(out),GATK_RS_API_TRACE=str(trace))
      p=proc([exe,'--ignored','--exact','explicit_config','--nocapture'],env)
      if label in negative:
       assert p.returncode and not out.exists() and not trace.exists(),(label,p.stdout,p.stderr)
       guards.append(dict(case=label,index=kind,model=model,access=access,requests=ivs,rust_refused=True,no_output=True,reason=p.stderr.split('Err` value: ')[-1].split('\n')[0],original_exit=original.returncode,original_records=records(oracle) if original.returncode==0 else None,original_diagnostic=original.stderr[-1200:] if original.returncode else None))
       continue
      assert original.returncode==0 and p.returncode==0,(case,label,original.stderr[-2000:],p.stderr[-2000:])
      observed=records(out);assert observed==records(oracle),(case,label,observed,records(oracle))
      lines=trace.read_text().splitlines();raw=[v.split('\t') for v in lines]
      assert [int(v[1]) for v in raw if v[0]=='ACTIVITY']==sorted({coordinate for iv in ivs for coordinate in range(int(iv.split(':')[1].split('-')[0]),int(iv.split(':')[1].split('-')[1])+1)}),'not request-domain activity'
      assert [[int(v[1]),int(v[2]),int(v[5])] for v in raw if v[0]=='REGION']==cores
      stable_trace='\n'.join(v for v in lines if not v.startswith('INDEX_AUDIT'))
      value=(out.read_bytes(),stable_trace)
      if model in canonical:assert canonical[model]==value,(case,kind,label,access,'equivalent request changed result')
      else:canonical[model]=value
      checks.append(dict(case=case,index=kind,model=model,access=access,request_form=label,requests=ivs,records=observed,original_regions=cores,fields_exact=True,equivalent_request_bytes_exact=True,request_activity_only=True,duplicate_output_absent=True))
     print(case,kind,model,label,'passed',flush=True)
  for p,h in hashes[case].items():assert hashlib.sha256((d/p).read_bytes()).hexdigest()==h
  assert not list(d.glob('.gatk-rust-output-*'))
result=dict(stage=109,baseline='5fd7e98e8870908453cc0883594b4df17649a79f',synthetic_only=True,original_version='4.7.0.0',original_commands=original_count,checks=checks,guards=guards,input_sha256=hashes,temporary_fixtures_removed=not root.exists(),implementation_expanded=False,CLI_enabled=False)
(R/'docs'/('interval-edge-results.json' if '--edges' in sys.argv else 'interval-acceptance-results.json')).write_text(json.dumps(result,indent=2)+'\n');print('passed',len(checks),'positive',len(guards),'negative',original_count,'original commands')
