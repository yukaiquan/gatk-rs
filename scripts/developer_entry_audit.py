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
parser=argparse.ArgumentParser();parser.add_argument('--executable',type=pathlib.Path);options=parser.parse_args()
checks=[];guards=[]
with tempfile.TemporaryDirectory(prefix='developer-entry-',dir=W) as tmp:
 root=pathlib.Path(tmp)
 if options.executable:
  exe=options.executable.resolve();assert exe.is_file()
 else:
  build=root/'build';build.mkdir()
  with tarfile.open(fileobj=io.BytesIO(subprocess.check_output(['git','archive','HEAD'],cwd=R))) as tar:tar.extractall(build,filter='data')
  for p in ['src/output_pair.rs','examples/bounded_caller_dev.rs']:(build/p).write_bytes((R/p).read_bytes())
  ok([R/'scripts/cargo-local','build','--manifest-path',build/'Cargo.toml','--target-dir',build/'target','--release','--locked','--offline','--example','bounded_caller_dev'])
  exe=build/'target/release/examples/bounded_caller_dev'
 env={'PATH':'','GATK_RS_API_BAM':'poison','GATK_RS_OWNERSHIP_BAM':'poison'}
 for case in ['snp','mixed','reference']:
  d=root/case;d.mkdir();rng=random.Random(710703 if case=='mixed' else 710701);genome=''.join(rng.choice('ACGT') for _ in range(1600));write_reference(d/'ref.fa',[('chr1',genome)])
  h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:synthetic111\tPL:ILLUMINA\n',refs=(('chr1',1600),));rows=[]
  spans=[(300,750)] if case=='reference' else [(360,650),(380,630)]
  for a,z in spans:
   for allele in [0,1]:
    for j in range(6):
     seq=list(genome[a:z]);cigar=((z-a,0),)
     if allele and case!='reference':
      seq[499-a]='ACGT'[('ACGT'.index(seq[499-a])+1)%4]
      if case=='mixed':
       base=next(x for x in 'ACGT' if x not in genome[549:551]);seq[550-a:550-a]=[base];cigar=((550-a,0),(1,1),(z-550,0))
     rows.append(record(name=f'r{len(rows):03}',pos=a,seq=''.join(seq),cigar=cigar,qual=bytes([40]*len(seq))))
  (d/'reads.bam').write_bytes(bgzf(h+b''.join(rows),47))
  original_hash={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in d.iterdir()}
  canonical=None
  for index in ['bai','csi']:
   for suffix in ['bai','csi']:pathlib.Path(str(d/'reads.bam')+'.'+suffix).unlink(missing_ok=True)
   ok([PY,'-c','import pysam,sys;pysam.index(*((["-c"] if sys.argv[2]=="csi" else [])+[sys.argv[1]]))',d/'reads.bam',index])
   oracle=d/f'{index}-oracle.vcf';ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',d/'ref.fa','-I',d/'reads.bam','-L','chr1:301-750','-O',oracle])
   for access in ['scan','indexed']:
    out=d/f'{index}-{access}.vcf';args=[exe,'--bam',d/'reads.bam','--reference',d/'ref.fa','--interval','chr1:301-750','--access',access,'--output',out]
    p=run(args,env);assert p.returncode==0,(case,p.stderr)
    assert records(out)==records(oracle),(case,records(out),records(oracle))
    if canonical is None:canonical=out.read_bytes()
    else:assert canonical==out.read_bytes()
    ok([PY,'-c','import pysam,sys;v=pysam.VariantFile(sys.argv[1]);list(v)',out])
    checks.append(dict(case=case,index=index,access=access,records=records(out),fields_exact=True,empty_PATH=True))
  for name,digest in original_hash.items():assert hashlib.sha256((d/name).read_bytes()).hexdigest()==digest
 d=root/'snp';base=[exe,'--bam',d/'reads.bam','--reference',d/'ref.fa','--interval','chr1:301-750','--access','scan']
 for name,tail in [('compressed',['--output',d/'bad.vcf.gz']),('gdot',['--output',d/'bad.g.vcf']),('gvcf',['--output',d/'bad.gvcf']),('gdotgz',['--output',d/'bad.g.vcf.gz']),('unknownformat',['--output',d/'bad.bcf']),('erc',['-ERC','GVCF']),('unknown',['--foo','bar']),('duplicate',['--access','scan']),('missing',['--output']),('disconnected',['--interval','chr1:301-550;chr1:600-750']),('existing',['--output',d/'bai-scan.vcf'])]:
  out=d/'rejected.vcf';args=base+['--output',out]+tail
  if name in ['compressed','gdot','gvcf','gdotgz','unknownformat','existing']:args=base+tail
  if name=='disconnected':args=[exe,'--bam',d/'reads.bam','--reference',d/'ref.fa','--access','scan','--output',out]+tail
  before={p.name:p.read_bytes() for p in d.iterdir() if p.is_file()};p=run(args,env);assert p.returncode==2 and not out.exists(),(name,p.stderr)
  after={p.name:p.read_bytes() for p in d.iterdir() if p.is_file()};assert before==after
  guards.append(dict(case=name,exit=p.returncode,reason=p.stderr.strip(),unchanged=True))
 for name,interval in [('active_endpoint','chr1:500-750'),('past_end','chr1:301-1601'),('empty','chr1:1000-1200')]:
  out=d/'rejected.vcf';args=[exe,'--bam',d/'reads.bam','--reference',d/'ref.fa','--interval',interval,'--access','scan','--output',out];p=run(args,env);assert p.returncode==2 and not out.exists();guards.append(dict(case=name,exit=p.returncode,reason=p.stderr.strip(),no_output=True))
 for name in ['corrupt_bam','missing_fai','missing_index','missing_parent','directory','dangling_symlink']:
  out=d/'rejected.vcf';bam=d/'reads.bam';fai=d/'ref.fa.fai';index=pathlib.Path(str(bam)+'.csi');restore=None
  if name=='corrupt_bam':restore=(bam,bam.read_bytes());bam.write_bytes(b'invalid')
  if name=='missing_fai':restore=(fai,fai.read_bytes());fai.unlink()
  if name=='missing_index':restore=(index,index.read_bytes());index.unlink()
  if name=='missing_parent':out=d/'absent/rejected.vcf'
  if name=='directory':out.mkdir()
  if name=='dangling_symlink':out.symlink_to('absent-target')
  p=run([exe,'--bam',bam,'--reference',d/'ref.fa','--interval','chr1:301-750','--access','indexed','--output',out],env)
  assert p.returncode==2,(name,p.stderr)
  if name=='directory':assert out.is_dir();out.rmdir()
  elif name=='dangling_symlink':assert out.is_symlink();out.unlink()
  else:assert not out.exists()
  if restore:restore[0].write_bytes(restore[1])
  guards.append(dict(case=name,exit=p.returncode,reason=p.stderr.strip(),no_new_output=True))
 assert not list(root.rglob('.gatk-rust-output-*'))
 result=dict(stage=111,clean_locked_offline_build=options.executable is None,externally_built_executable=options.executable is not None,independent_runtime_empty_environment=True,checks=checks,guards=guards,original_commands=6,original_version='4.7.0.0',public_CLI_registered=False)
(R/'docs/developer-entry-results.json').write_text(json.dumps(result,indent=2)+'\n');print('Developer entry passed',len(checks),len(guards))
