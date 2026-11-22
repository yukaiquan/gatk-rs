#!/usr/bin/env python3
"""Fresh synthetic same-input GATK comparisons and milestone-106 byte regressions."""
import pathlib,json,subprocess,os,random,hashlib,tempfile,shutil
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work';W.mkdir(exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
PY=R/'upstream/csi-oracle-venv/bin/python'
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),cwd=R,env=env,capture_output=True,text=True,timeout=240)
def checked(cmd,env=None):
 p=run(cmd,env);assert p.returncode==0,p.stderr[-5000:];return p.stdout
def binary(test):
 s=checked([R/'scripts/cargo-local','test','--release','--locked','--test',test,'--no-run','--message-format=json'])
 return next(x['executable'] for x in map(json.loads,s.splitlines()) if x.get('executable') and x['target']['name']==test)
new=binary('bam_ownership_audit');api=binary('bounded_caller_api');old=W/'milestone106-ownership-audit';assert old.is_file()
flags=['QUIET_INTERVAL','PADDED_READS','DISCONNECTED','SHARED_DOMAINS','SHARED_SNP','SHARED_INDEL','DISJOINT_CLIP','INDEXED','INTERVALS','BAM','FASTA','MODEL','OUTPUT','TRACE']
profiles={'whole':[], 'quiet':['QUIET_INTERVAL'], 'padded':['QUIET_INTERVAL','PADDED_READS'], 'disconnected':['QUIET_INTERVAL','PADDED_READS','DISCONNECTED'], 'shared_reference':['QUIET_INTERVAL','PADDED_READS','DISCONNECTED','SHARED_DOMAINS'], 'shared_snp':['QUIET_INTERVAL','PADDED_READS','DISCONNECTED','SHARED_DOMAINS','SHARED_SNP'], 'shared_indel':['QUIET_INTERVAL','PADDED_READS','DISCONNECTED','SHARED_DOMAINS','SHARED_INDEL']}
controlled=['--pair-hmm-implementation','EXACT','--pcr-indel-model','NONE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1']
def decode(p):
 out=[]
 for line in p.read_text().splitlines():
  if line.startswith('#'):continue
  f=line.split('\t');out.append(dict(site=[f[i] for i in [0,1,3,4]],fields={k:v for k,v in zip(f[8].split(':'),f[9].split(':')) if k in ['GT','PL','GQ','AD']}))
 return out
def native(folder,model,access,profile,label,which):
 out=folder/(label+'.vcf');trace=folder/(label+'.tsv');assert not out.exists() and not trace.exists()
 env={k:v for k,v in os.environ.items() if not k.startswith(('GATK_RS_OWNERSHIP_','GATK_RS_API_'))};env['PATH']=''
 if which=='api':
  env.update({'GATK_RS_OWNERSHIP_'+f:'poisoned-unused' for f in flags})
  env.update(GATK_RS_API_BAM=str(folder/'reads.bam'),GATK_RS_API_FASTA=str(folder/'ref.fa'),GATK_RS_API_MODEL=model,GATK_RS_API_PROFILE=profile,GATK_RS_API_ACCESS=access,GATK_RS_API_OUTPUT=str(out),GATK_RS_API_TRACE=str(trace))
  exe=api;test='explicit_config'
 else:
  env.update(GATK_RS_OWNERSHIP_BAM=str(folder/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(folder/'ref.fa'),GATK_RS_OWNERSHIP_MODEL=model,GATK_RS_OWNERSHIP_DISJOINT_CLIP='1',GATK_RS_OWNERSHIP_OUTPUT=str(out),GATK_RS_OWNERSHIP_TRACE=str(trace))
  for f in profiles[profile]:env['GATK_RS_OWNERSHIP_'+f]='1'
  if access=='indexed':env['GATK_RS_OWNERSHIP_INDEXED']='1'
  exe=old if which=='old' else new;test='audit'
 p=run([exe,'--ignored','--exact',test,'--nocapture'],env)
 if p.returncode:assert not out.exists() and not trace.exists(),label
 return p,out,trace
checks=[];guards=[];profile_checks=[];input_hashes={}
with tempfile.TemporaryDirectory(prefix='shared-caller-api-',dir=W) as temp:
 root=pathlib.Path(temp)
 for case,seed,sites,ins in [('snp',710701,[500],None),('cis_two_snps',710702,[500,550],None),('mixed_insertion',710703,[500],550)]:
  folder=root/case;folder.mkdir();rng=random.Random(seed);genome=''.join(rng.choice('ACGT') for _ in range(1600));write_reference(folder/'ref.fa',[('chr1',genome)])
  rows=[]
  for a,z in [(360,650),(380,630)]:
   for allele in [0,1]:
    for replicate in range(6):
     seq=list(genome[a:z]);cigar=((z-a,0),)
     if allele:
      for pos in sites:seq[pos-a-1]='ACGT'[('ACGT'.index(seq[pos-a-1])+1)%4]
      if ins:
       base=next(x for x in 'ACGT' if x not in genome[ins-1:ins+1]);seq[ins-a:ins-a]=[base];cigar=((ins-a,0),(1,1),(z-ins,0))
     rows.append(dict(name=f'r{len(rows):03}',pos=a,seq=''.join(seq),cigar=cigar,qual=bytes([40]*len(seq))))
  h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:synthetic_107\tPL:ILLUMINA\n',refs=(('chr1',1600),))
  payload=bgzf(h+b''.join(record(**r) for r in rows),47);(folder/'reads.bam').write_bytes(payload)
  input_hashes[case]={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in folder.iterdir()}
  expected={}
  for kind in ['bai','csi']:
   for suffix in ['bai','csi']:pathlib.Path(str(folder/'reads.bam')+'.'+suffix).unlink(missing_ok=True)
   checked([PY,'-c','import pysam,sys; assert pysam.__version__=="0.23.3"; pysam.index(*((["-c"] if sys.argv[2]=="csi" else [])+[sys.argv[1]]))',folder/'reads.bam',kind])
   for mode,model,args in [('default','CONSERVATIVE',[]),('controlled','NONE',controlled)]:
    if kind=='bai':
     oracle=folder/f'original-{mode}.vcf';checked(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',folder/'ref.fa','-I',folder/'reads.bam','-O',oracle,*args]);expected[mode]=decode(oracle)
    for access in (['scan','indexed'] if kind=='bai' else ['indexed']):
     results=[native(folder,model,access,'whole',f'{kind}-{mode}-{access}-{which}',which) for which in ['old','new','api']]
     assert all(p.returncode==0 for p,_,_ in results),[(case,kind,mode,access,p.stderr[-1800:]) for p,_,_ in results]
     assert len({out.read_bytes() for _,out,_ in results})==1 and len({tr.read_bytes() for _,_,tr in results})==1
     observed=decode(results[-1][1]);assert observed==expected[mode],(case,kind,mode,observed,expected[mode])
     checks.append(dict(case=case,index=kind,access=access,model=mode,records=observed,baseline_bytes_exact=True,original_fields_exact=True,poisoned_legacy_environment=True,repeated_call_exact=True,PATH_empty=True))
   if case=='snp' and kind=='bai':
    for profile in profiles:
     results=[native(folder,'NONE','indexed',profile,f'profile-{profile}-{which}',which) for which in ['old','new','api']]
     assert all(p.returncode==0 for p,_,_ in results),(profile,[p.stderr[-1000:] for p,_,_ in results])
     assert len({out.read_bytes() for _,out,_ in results})==1 and len({tr.read_bytes() for _,_,tr in results})==1
     profile_checks.append(dict(profile=profile,baseline_bytes_exact=True))
  if case=='snp':
   for name in ['low_quality','paired','duplicate_name','truncated','no_variant','missing_index']:
    target=root/name;target.mkdir()
    for path in ['ref.fa','ref.fa.fai','ref.dict']:shutil.copyfile(folder/path,target/path)
    changed=[dict(r) for r in rows]
    if name=='low_quality':changed[-1]['qual']=bytes([39]*len(changed[-1]['seq']))
    if name=='paired':changed[-1]['flag']=1
    if name=='duplicate_name':changed[-1]['name']=changed[0]['name']
    if name=='no_variant':
     for r in changed:r['seq']=genome[r['pos']:r['pos']+len(r['seq'])]
    raw=bgzf(h+b''.join(record(**r) for r in changed),47)
    (target/'reads.bam').write_bytes(raw[:-35] if name=='truncated' else raw)
    results=[native(target,'NONE','indexed' if name=='missing_index' else 'scan','whole',which,which) for which in ['old','new','api']]
    assert all(p.returncode for p,_,_ in results),(name,'unexpected success')
    reasons=[p.stderr.split('Err` value: ')[-1].split('\n')[0] for p,_,_ in results]
    assert len(set(reasons))==1,(name,reasons)
    guards.append(dict(case=name,reason=reasons[0],baseline_refusal_exact=True,no_output_or_trace=True))
  for path,expected_hash in input_hashes[case].items():assert hashlib.sha256((folder/path).read_bytes()).hexdigest()==expected_hash
result=dict(stage=107,synthetic_only=True,reference_length=1600,original_version='4.7.0.0',checks=checks,profile_checks=profile_checks,guards=guards,input_sha256=input_hashes,temporary_fixtures_removed=not root.exists(),new_entry_enabled=False)
(R/'docs/shared-caller-api-results.json').write_text(json.dumps(result,indent=2)+'\n')
print('API audit passed',len(checks),'indexed/scan comparisons;',len(profile_checks),'profiles;',len(guards),'refusals')
