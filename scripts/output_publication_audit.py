#!/usr/bin/env python3
"""Exercise actual caller output on fresh local synthetic fixtures, without Java."""
import pathlib,json,subprocess,os,random,tempfile,hashlib,resource,signal
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work';W.mkdir(exist_ok=True)
b=subprocess.check_output([R/'scripts/cargo-local','test','--release','--locked','--test','bam_ownership_audit','--no-run','--message-format=json'],cwd=R,text=True)
binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bam_ownership_audit')
def snapshot(root):
 out={}
 for p in sorted(root.rglob('*')):
  k=str(p.relative_to(root))
  out[k]=('link',os.readlink(p)) if p.is_symlink() else ('dir',) if p.is_dir() else ('file',hashlib.sha256(p.read_bytes()).hexdigest())
 return out
def records(path):
 out=[]
 for line in path.read_text().splitlines():
  if not line.startswith('#'):
   f=line.split('\t');out.append(dict(site=[f[i] for i in [0,1,3,4]],fields=dict(zip(f[8].split(':'),f[9].split(':')))))
 return out
checks=[]
with tempfile.TemporaryDirectory(prefix='output-publication-',dir=W) as tmp:
 root=pathlib.Path(tmp);src=root/'input';src.mkdir();rng=random.Random(470094);genome=''.join(rng.choice('ACGT') for _ in range(1000));ins=next(b for b in 'ACGT' if b not in genome[449:451]);rows=[]
 for a,z in [(375,490),(385,480),(610,726),(620,716)]:
  for allele in range(2):
   for _ in range(5):
    seq=list(genome[a:z]);cigar=((z-a,0),)
    if allele and a<651<=z:seq[650-a]='ACGT'[('ACGT'.index(seq[650-a])+1)%4]
    if allele and a<450<z:seq=seq[:450-a]+[ins]+seq[450-a:];cigar=((450-a,0),(1,1),(z-450,0))
    rows.append(dict(name=f'r{len(rows):03}',pos=a,seq=''.join(seq),cigar=cigar,qual=bytes([40]*len(seq))))
 for i in range(2):
  seq=genome[400:700];cigar=((300,0),)
  if i:seq=seq[:50]+ins+seq[50:];cigar=((50,0),(1,1),(250,0))
  rows.append(dict(name=f'shared{i}',pos=400,seq=seq,cigar=cigar,qual=bytes([40]*len(seq))))
 rows.sort(key=lambda r:(r['pos'],r['name']))
 h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:r\tSM:sample_A\tPL:ILLUMINA\n')
 (src/'reads.bam').write_bytes(bgzf(h+b''.join(record(**r) for r in rows),31));write_reference(src/'ref.fa',[('chr1',genome)])
 hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in src.iterdir()}
 base=dict(os.environ,PATH='',GATK_RS_OWNERSHIP_QUIET_INTERVAL='1',GATK_RS_OWNERSHIP_PADDED_READS='1',GATK_RS_OWNERSHIP_DISCONNECTED='1',GATK_RS_OWNERSHIP_SHARED_DOMAINS='1',GATK_RS_OWNERSHIP_SHARED_INDEL='1',GATK_RS_OWNERSHIP_DISJOINT_CLIP='1',GATK_RS_OWNERSHIP_BAM=str(src/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(src/'ref.fa'),GATK_RS_OWNERSHIP_MODEL='CONSERVATIVE',GATK_RS_OWNERSHIP_INTERVALS='chr1:350-505;chr1:600-751')
 for key in ['GATK_RS_OWNERSHIP_SHARED_SNP','GATK_RS_OWNERSHIP_INDEXED']:base.pop(key,None)
 def run(out,trace,limit=False):
  def limited():
   signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(32,32))
  return subprocess.run([binary,'--ignored','--exact','audit','--nocapture'],cwd=R,env=dict(base,GATK_RS_OWNERSHIP_OUTPUT=str(out),GATK_RS_OWNERSHIP_TRACE=str(trace)),capture_output=True,text=True,timeout=120,preexec_fn=limited if limit else None)
 for name in ['success','vcf_directory','trace_directory','existing_vcf','existing_trace','dangling_symlink','same_path','alias_path','missing_parent','different_parents','actual_write_failure','input_path']:
  d=root/name;d.mkdir();out=d/'calls.vcf';trace=d/'trace.tsv'
  if name=='vcf_directory':out.mkdir()
  if name=='trace_directory':trace.mkdir()
  if name=='existing_vcf':out.write_bytes(b'user-owned VCF sentinel')
  if name=='existing_trace':trace.write_bytes(b'user-owned trace sentinel')
  if name=='dangling_symlink':out.symlink_to('absent-target')
  if name=='same_path':trace=out
  if name=='alias_path':(d/'sub').mkdir();trace=d/'sub/../calls.vcf'
  if name=='missing_parent':out=d/'missing/calls.vcf'
  if name=='different_parents':(d/'sub').mkdir();trace=d/'sub/trace.tsv'
  if name=='input_path':out=src/'reads.bam';trace=src/'trace.tsv'
  before=snapshot(root);p=run(out,trace,name=='actual_write_failure');after=snapshot(root)
  assert not list(root.rglob('.gatk-rust-output-*'))
  if name=='success':
   assert p.returncode==0,p.stderr
   expected=next(v['records'] for v in json.loads(subprocess.check_output(['git','show','120fccbcff1471976e04976b41e364131f3e46d7:docs/shared-indel-results.json'],cwd=R,text=True))['profiles'] if v['case']=='left_insert' and v['index']=='bai' and v['configuration']=='default' and v['interval_mode']=='joint')
   assert records(out)==expected and trace.stat().st_size>0
   checks.append(dict(case=name,success=True,target_fields_unchanged=True,no_staging_artifacts=True))
   saved=snapshot(root);retry=run(out,trace);assert retry.returncode and saved==snapshot(root)
   checks.append(dict(case='retry_existing_pair',refused=True,existing_tree_preserved=True,no_new_artifacts=True))
  else:
   assert p.returncode and before==after,(name,p.stderr,before,after)
   reason=p.stderr.split('Err` value: ')[-1].split('\n')[0].replace(str(root),'<scratch>')
   if name=='actual_write_failure':assert 'FileTooLarge' in reason or 'File too large' in reason or 'code: 27' in reason,reason
   checks.append(dict(case=name,refused=True,existing_tree_preserved=True,no_new_artifacts=True,reason=reason))
 assert hashes=={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in src.iterdir()}
result=dict(stage=106,baseline='b485a324728fb2c10d1e5ecfa922f147172ae4ab',checks=checks,synthetic_input_hashes=hashes,real_write_failure='child-only RLIMIT_FSIZE=32 with SIGXFSZ ignored produces a normal EFBIG write error',temporary_fixture_removed=not pathlib.Path(tmp).exists(),normal_failure_rollback_verified=True,crash_atomic_pair=False,cross_directory_pair_supported=False,public_command_enabled=False)
(R/'docs/output-publication-results.json').write_text(json.dumps(result,indent=2)+'\n');print('13 caller output scenarios passed; original partial-trace witness fixed, no-clobber verified')
