#!/usr/bin/env python3
"""Synthetic CSI full-scan workflow oracle, no production datasets."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,resource,signal,struct,subprocess
import pysam
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True)
E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx256m','-jar',str(jar)]
assert pysam.__version__=='0.23.3'
def run(args,java=False,limit=None):
 def limited():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(limit,limit))
 return subprocess.run((J if java else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=180,env=None if java else {'PATH':''},preexec_fn=limited if limit else None)
def ok(args,java=False):
 q=run(args,java);assert q.returncode==0,q.stderr;return q
stream=['--rust-stream-output','true'];fmt=['--rust-index-format','CSI'];flags=['-OVI','false','--add-output-vcf-command-line','false'];gp=['--genotype-filter-expression','DP < 10','--genotype-filter-name','LowDP','--genotype-filter-expression','GQ < 20','--genotype-filter-name','LowGQ'];nc=['--set-filtered-gt-to-nocall','true']
def wf(src,dest,filter=False):return ['RustVcfWorkflow','-V',src,'-O',dest,'--sample','A','--sample','C','--show-filtered','--include-id',*stream,*fmt,*([*gp,*nc] if filter else [])]
base=(R/'tests/work/genotype-arrays-verified/workflow.vcf').read_text().splitlines();header='\n'.join(l for l in base if l.startswith('#')).replace('##contig=<ID=chr1,length=100>','##contig=<ID=oatA,length=1600000000>\n##contig=<ID=oatB,length=1600000000>')+'\n';templates=[l.split('\t') for l in base if not l.startswith('#')]
positions=[2**29-1,2**29,2**29+1,800000000,1500000000];rows=[];lowrows=[]
for c in ['oatA','oatB']:
 for i,pos in enumerate(positions):
  r=templates[i%len(templates)].copy();r[0]=c;r[1]=str(pos);r[2]='id'+str(i);rows.append('\t'.join(r));r[1]=str(i+1);lowrows.append('\t'.join(r))
def save(name,rs):
 s=O/(name+'.vcf');s.write_text(header+'\n'.join(rs)+'\n');z=O/(name+'.vcf.gz');z.write_bytes(bgzf(s.read_bytes(),113));return s,z
low,lz=save('low',lowrows);long,hz=save('long',rows)
pysam.tabix_index(str(lz),preset='vcf');pysam.tabix_index(str(hz),preset='vcf',csi=True,min_shift=14)
fields=sum((['-F',f] for f in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF','ID']),[])+sum((['-GF',f] for f in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA','--show-filtered']
def move(text,table=False):
 lines=[]
 for l in text.splitlines():
  if l and not l.startswith('#') and not (table and l.startswith('CHROM')):
   f=l.split('\t');f[1]=str(positions[int(f[1])-1]);l='\t'.join(f)
  lines.append(l)
 return '\n'.join(lines)+'\n'
reports=[]
for filtered in [False,True]:
 src=lz
 if filtered:
  src=O/'original-filter.vcf.gz';ok(['VariantFiltration','-V',lz,'-O',src,*gp,*flags],True);ok(['IndexFeatureFile','-I',src],True)
 original=O/f'original-{filtered}.vcf.gz';ok(['SelectVariants','-V',src,'-O',original,'-sn','A','-sn','C',*flags,* (nc if filtered else [])],True);ok(['IndexFeatureFile','-I',original],True);ok(['ValidateVariants','-V',original,'-Xtype','REF','-Xtype','IDS'],True);tsv=O/f'original-{filtered}.tsv';ok(['VariantsToTable','-V',original,'-O',tsv,*fields],True)
 vtext=gzip.open(original,'rt').read();ttext=tsv.read_text()
 for name,source,expectedv,expectedt in [('low',lz,vtext,ttext),('long-plain',long,move(vtext),move(ttext,True)),('long-hts',hz,move(vtext),move(ttext,True))]:
  dest=O/f'{name}-{filtered}';ok(wf(source,dest,filtered));assert {f.name for f in dest.iterdir()}=={'selected.vcf.gz','selected.vcf.gz.csi','alleles.tsv','run.txt'}
  actual=gzip.open(dest/'selected.vcf.gz','rt').read();assert actual==expectedv,(name,filtered,'vcf');assert (dest/'alleles.tsv').read_text()==expectedt,(name,filtered,'tsv')
  with pysam.TabixFile(str(dest/'selected.vcf.gz'),index=str(dest/'selected.vcf.gz.csi')) as t:
   for c in ['oatA','oatB']:
    for pos in (positions if name!='low' else range(1,6)):
     expected=[l for l in actual.splitlines() if not l.startswith('#') and (f:=l.split('\t'))[0]==c and int(f[1])==pos]
     assert list(t.fetch(c,pos-1,pos))==expected
    assert list(t.fetch(c,100,200))==[]
  reports.append({'case':name,'filtered':filtered,'vcf_sha256':hashlib.sha256(actual.encode()).hexdigest(),'tsv_sha256':hashlib.sha256(expectedt.encode()).hexdigest()})
# Feed native sidecar/output back into bounded direct commands and workflow.
native=O/'long-hts-False/selected.vcf.gz';direct=O/'direct.tsv';ok(['VariantsToTable','-V',native,'-O',direct,*fields,*stream]);assert direct.read_text()==move((O/'original-False.tsv').read_text(),True)
ok(['ValidateVariants','-V',native,'-Xtype','REF','-Xtype','IDS',*stream]);dest=O/'native-input';ok(['RustVcfWorkflow','-V',native,'-O',dest,'--sample','C',*stream,*fmt]);assert (dest/'selected.vcf.gz.csi').exists()
# Interval selection uses input coordinates and full scan; all-empty output remains valid.
for name,region,count in [('boundary',f'oatA:{2**29}-{2**29+1}',2),('empty','oatB:100-200',0)]:
 dest=O/name;ok([*wf(hz,dest),'--interval',region]);assert len([l for l in gzip.open(dest/'selected.vcf.gz','rt') if not l.startswith('#')])==count
# Both sidecars, incorrect index schema/magic and malformed late source never publish.
raw=gzip.open(str(hz)+'.csi','rb').read();guards=[]
mutations={'wrong-magic':b'TBI\1'+raw[4:],'truncated':raw[:-15],'geometry':raw[:4]+struct.pack('<I',31)+raw[8:],'aux':raw[:16]+struct.pack('<I',1)+raw[20:],'bad-crc':None}
for name,data in mutations.items():
 src=O/(name+'.vcf.gz');src.write_bytes(hz.read_bytes());idx=pathlib.Path(str(src)+'.csi');idx.write_bytes(bgzf(data) if data is not None else pathlib.Path(str(hz)+'.csi').read_bytes()[:-8]+b'XXXXXXXX');dest=O/(name+'-out');q=run(wf(src,dest));assert q.returncode and not dest.exists();guards.append(name)
amb=O/'ambiguous.vcf.gz';amb.write_bytes(hz.read_bytes());pathlib.Path(str(amb)+'.csi').write_bytes(pathlib.Path(str(hz)+'.csi').read_bytes());pathlib.Path(str(amb)+'.tbi').write_bytes(pathlib.Path(str(lz)+'.tbi').read_bytes());dest=O/'ambiguous-out';q=run(wf(amb,dest));assert q.returncode and 'ambiguous' in q.stderr and not dest.exists()
bad=O/'late.vcf.gz';bad.write_bytes(bgzf((header+'\n'.join(rows)+'\noatB\tbad\t.\tA\tC\t30\tPASS\t.\n').encode()));pathlib.Path(str(bad)+'.csi').write_bytes(pathlib.Path(str(hz)+'.csi').read_bytes());dest=O/'late-out';q=run(wf(bad,dest));assert q.returncode and not dest.exists()
corrupt=O/'source-crc.vcf.gz';data=bytearray(hz.read_bytes());data[-8]^=1;corrupt.write_bytes(data);pathlib.Path(str(corrupt)+'.csi').write_bytes(pathlib.Path(str(hz)+'.csi').read_bytes());dest=O/'source-crc-out';q=run(wf(corrupt,dest));assert q.returncode and not dest.exists()
# A well-formed stale CSI is deliberately not an association proof: scans use data.
stale=O/'stale.vcf.gz';stale.write_bytes(hz.read_bytes());pathlib.Path(str(stale)+'.csi').write_bytes(pathlib.Path(str(O/'long-hts-False/selected.vcf.gz.csi')).read_bytes());dest=O/'stale-out';ok(wf(stale,dest));assert gzip.open(dest/'selected.vcf.gz','rt').read()==move(gzip.open(O/'original-False.vcf.gz','rt').read())
# Final TSV exceeds file-size limit while compressed intermediates fit.
wide=[]
for i in range(60):
 r=templates[0].copy();r[0]='oatA';r[1]=str(800000000+i);r[2]='x'*60000;wide.append('\t'.join(r))
_,wz=save('wide',wide);pysam.tabix_index(str(wz),preset='vcf',csi=True,min_shift=14);dest=O/'late-write';q=run(wf(wz,dest),limit=512*1024);assert q.returncode and 'VariantsToTable' in q.stderr and not dest.exists()
race=O/'race'
with concurrent.futures.ThreadPoolExecutor(2) as pool:rs=list(pool.map(lambda _:run(wf(hz,race)),range(2)))
assert sorted(x.returncode==0 for x in rs)==[False,True];saved={f.name:f.read_bytes() for f in race.iterdir()};q=run(wf(hz,race));assert q.returncode and saved=={f.name:f.read_bytes() for f in race.iterdir()}
# Ordinary-coordinate sidecar ambiguity: explicit stream refuses, legacy TBI ignores CSI.
dual=O/'low-dual.vcf.gz';dual.write_bytes(lz.read_bytes());pathlib.Path(str(dual)+'.tbi').write_bytes(pathlib.Path(str(lz)+'.tbi').read_bytes());pysam.tabix_index(str(dual),preset='vcf',csi=True,min_shift=14)
dest=O/'low-dual-stream';q=run(wf(dual,dest));assert q.returncode and 'ambiguous' in q.stderr and not dest.exists()
dest=O/'low-dual-default';ok(['RustVcfWorkflow','-V',dual,'-O',dest,'--sample','A','--sample','C','--show-filtered','--include-id']);assert gzip.open(dest/'selected.vcf.gz','rt').read()==gzip.open(O/'original-False.vcf.gz','rt').read()
# Default mode remains TBI and the CSI workflow flag requires explicit streaming.
default=O/'default';ok(['RustVcfWorkflow','-V',lz,'-O',default,'--sample','A','--sample','C','--show-filtered','--include-id']);assert (default/'selected.vcf.gz.tbi').exists() and not (default/'selected.vcf.gz.csi').exists();assert gzip.open(default/'selected.vcf.gz','rt').read()==gzip.open(O/'original-False.vcf.gz','rt').read()
q=run(['RustVcfWorkflow','-V',lz,'-O',O/'no-stream','--sample','A',*fmt]);assert q.returncode and not (O/'no-stream').exists()
assert not list(O.glob('.gatk-*'))
(O/'results.json').write_text(json.dumps({'cases':reports,'query_count':72,'native_csi_reinput':True,'interval_counts':[2,0],'guards':guards,'ambiguous_rejected':True,'ordinary_dual_sidecars_stream_rejected_default_TBI_preserved':True,'late_bad_record_clean':True,'terminal_source_crc_clean':True,'stale_index_not_association_checked':True,'late_table_write_failure_clean':True,'concurrent_one_winner':True,'existing_preserved':True,'default_TBI_preserved':True,'source':'abstract synthetic final VCF; long expected outputs from independently specified coordinate mapping of complete low-coordinate GATK oracle'},indent=2)+'\n');print('PASS complete CSI workflow, original low-coordinate oracle, long expected outputs and protections')
