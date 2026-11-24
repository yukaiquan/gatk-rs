#!/usr/bin/env python3
"""Native BAM reference-only entry vs fresh original calls; full-file ALT rejection."""
import pathlib,subprocess,json,argparse,hashlib
from bam_fixtures import header,record,bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';manifest=json.loads((F/'results.json').read_text());assert hashlib.sha256(J.read_bytes()).hexdigest()==manifest['jar_sha256'];EX=R/'target/debug/examples/reference_only_bam_dev';PY=R/'upstream/csi-oracle-venv/bin/python'
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env=env,timeout=180)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-2000:]);return r
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def snap():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.rglob('*') if p.is_file()}
reports=[];guards=[]
def reject(label,cmd):
 before=snap();r=run(cmd,{'PATH':''});assert r.returncode==2 and not r.stdout and snap()==before,(label,r.stderr);guards.append({'case':label,'error':r.stderr.strip(),'unchanged':True})
for c in manifest['cases']:
 d=F/c['case'];out=O/c['case'];out.mkdir();start,end=c['interval']
 for name,digest in c['input_hashes'].items():assert hashlib.sha256((d/name).read_bytes()).hexdigest()==digest
 for mode,original in [('bp','BP_RESOLUTION'),('blocks','GVCF')]:
  oracle=out/(original+'.vcf');r=ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',d/'ref.fa','-I',d/'reads.bam','-L',f'chr1:{start}-{end}','-ERC',original,'-O',oracle]);(out/(original+'.log')).write_text(r.stderr)
  dest=out/(mode+'.vcf');cmd=[EX,mode,d/'reads.bam',d/'ref.fa','chr1',start,end,dest];ok(cmd,{'PATH':''});assert rows(dest)==rows(oracle),(c['case'],mode)
  ok([PY,'-c','import pysam,sys; list(pysam.VariantFile(sys.argv[1]))',dest]);reject(c['case']+mode+'existing',cmd)
  reports.append({'case':c['case'],'mode':mode,'rows':rows(dest),'input_hashes':c['input_hashes']})
 print(c['case'],'both modes complete rows exact',flush=True)
base=F/'tail8'
gdest=O/'reference-only.g.vcf';ok([EX,'blocks',base/'reads.bam',base/'ref.fa','chr1',301,750,gdest],{'PATH':''});assert rows(gdest)==rows(O/'tail8'/'blocks.vcf')
reject('bp-gvcf-suffix',[EX,'bp',base/'reads.bam',base/'ref.fa','chr1',301,750,O/'bad.g.vcf'])
ref=(base/'ref.txt').read_text().strip();h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:REF\tPL:ILLUMINA\n',refs=(('chr1',1600),))
for name in ['snp','late_snp','reverse','low_mapq','paired','indel','depth51','low_bq','corrupt_tail']:
 reads=[]
 for i in range(51 if name=='depth51' else 8):
  seq=list(ref[300:750]);cigar=((450,0),);qual=40;flag=0
  if (name=='snp' and i>=4) or (name=='late_snp' and i==7):seq[199]=next(x for x in 'ACGT' if x!=seq[199])
  if name=='indel':seq.insert(200,'A');cigar=((200,0),(1,1),(250,0))
  if name=='reverse':flag=16
  if name=='paired':flag=1
  if name=='low_bq':qual=19
  b=bytearray(record(name=f'r{i:04}',pos=300,seq=''.join(seq),cigar=cigar,flag=flag,qual=bytes([qual]*len(seq))))
  if name=='low_mapq':b[13]=39
  reads.append(bytes(b))
 path=O/(name+'.bam');path.write_bytes(bgzf(h+b''.join(reads),47)+(b'broken' if name=='corrupt_tail' else b''))
 for mode in ['bp','blocks']:
  cmd=[EX,mode,path,base/'ref.fa','chr1',301,750,O/(name+mode+'.vcf')];reject(name+mode,cmd)
  old=O/(name+mode+'old.vcf');old.write_text('preserve user output\n');reject(name+mode+'preserve',cmd[:-1]+[old])
 if name=='snp':
  # An actual original variant call proves this counterexample contains ALT evidence.
  ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',path]);oracle=O/'snp-original.vcf';ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',base/'ref.fa','-I',path,'-L','chr1:301-750','-O',oracle]);assert any(l.split('\t')[1]=='500' for l in rows(oracle));variant_rows=rows(oracle)
  gvcf=O/'snp-original.g.vcf';ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',base/'ref.fa','-I',path,'-L','chr1:301-750','-ERC','GVCF','-O',gvcf]);variant_gvcf_rows=[l for l in rows(gvcf) if l.split('\t')[4]!='<NON_REF>']
  reject('ALT-outside-request',[EX,'blocks',path,base/'ref.fa','chr1',301,450,O/'outside.vcf'])
for mode in ['bp','blocks']:
 for suffix in ['.idx','.tbi','.csi']:
  dest=O/(mode+suffix+'.vcf');pathlib.Path(str(dest)+suffix).write_text('keep');reject(mode+suffix,[EX,mode,base/'reads.bam',base/'ref.fa','chr1',301,750,dest])
 reject(mode+'missing-parent',[EX,mode,base/'reads.bam',base/'ref.fa','chr1',301,750,O/'absent'/'out.vcf'])
 reject(mode+'compression',[EX,mode,base/'reads.bam',base/'ref.fa','chr1',301,750,O/'bad.vcf.gz'])
 reject(mode+'bounds',[EX,mode,base/'reads.bam',base/'ref.fa','chr1',301,1601,O/'bad.vcf'])
(O/'results.json').write_text(json.dumps({'jar_sha256':manifest['jar_sha256'],'comparisons':reports,'guards':guards,'original_snp_witness':variant_rows,'original_snp_gvcf_witness':variant_gvcf_rows,'scope':'native full-scan reference-only development entry; no variant gVCF'},indent=2)+'\n');print('PASS',len(reports),'complete comparisons',len(guards),'guards')
