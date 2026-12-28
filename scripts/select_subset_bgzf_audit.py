#!/usr/bin/env python3
"""Actual compressed sample-subset pipeline; Java is only an independent oracle."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,shutil,subprocess
from bam_fixtures import bgzf
from lifted_limit import same_as_gatk
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
E=R/'target/debug/gatkrs';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
java=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J)];flags=['-OVI','false','--add-output-vcf-command-line','false']
def rust(args):return subprocess.run([str(E),*args],env={'PATH':''},capture_output=True,text=True,timeout=120)
def original(args):return subprocess.run([*java,*args],capture_output=True,text=True,timeout=120)
def checked(p):assert p.returncode==0,p.stderr
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AF','A','Float'),('AN','1','Integer'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('FT','1','String'),('GQ','1','Integer'),('PL','G','Integer')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
rows=[]
for i in range(900):
 ag,bg,ft=[('0/1','0/2','LowGQ'),('0|2','0/0','PASS'),('./.','0/.','LowDP'),('0/0','0/0','PASS'),('1/2','0/2','PASS')][i%5]
 rows.append(f'chr1\t{i+1}\tr{i}\tA\tC,G\t30\tPASS\tAC=1,4;AF=0.167,0.667;AN=6;DP=99\tGT:AD:DP:FT:GQ:PL\t{ag}:3,5,7:17:{ft}:73:60,40,20,30,10,0\t{bg}:3,5,7:5:PASS:40:60,40,20,30,10,0\t0/0:3,5,7:20:PASS:20:60,40,20,30,10,0')
body=h+'\n'.join(rows)+'\n';plain=O/'source.vcf';plain.write_text(body);compressed=O/'source.vcf.gz';compressed.write_bytes(bgzf(body.encode(),113));checked(rust(['IndexFeatureFile','-I',str(compressed)]))
# The original consumes the native TBI, and Rust also consumes an original-produced TBI.
oracle_indexed=O/'original-index.vcf.gz';shutil.copyfile(compressed,oracle_indexed);checked(original(['IndexFeatureFile','-I',str(oracle_indexed)]))
def decoded(p):return gzip.decompress(p.read_bytes()).decode() if p.name.endswith('.gz') else p.read_text()
def comparable(p):
 lines=decoded(p).splitlines();return sorted(x for x in lines if x.startswith('##')),[x for x in lines if not x.startswith('##')]
def blocks(p):
 data=p.read_bytes();at=0;n=0
 while at<len(data):
  assert data[at:at+4]==bytes([31,139,8,4]) and data[at+12:at+16]==b'BC\x02\x00'
  at+=int.from_bytes(data[at+16:at+18],'little')+1;n+=1
 assert at==len(data);return n
profiles=[('A',['-sn','A']),('AB',['-sn','A','-sn','B']),('convert',['-sn','A','-sn','B','--set-filtered-gt-to-nocall']),('combined',['-sn','A','-sn','B','--set-filtered-gt-to-nocall','--remove-unused-alternates','--keep-original-ac','--keep-original-dp'])]
def job(item):
 name,args,source,ext=item;label=name+'-'+source.stem.replace('.','-')+'-'+('bgzf' if ext.endswith('gz') else 'plain');dest=O/(label+'.rust'+ext);oracle=O/(label+'.java'+ext)
 q=original(['SelectVariants','-V',str(source),'-O',str(oracle),*flags,*args]);checked(q)
 q=rust(['SelectVariants','-V',str(source),'-O',str(dest),*flags,*args]);checked(q)
 expected=comparable(oracle);actual=comparable(dest);assert expected==actual,label
 record=dict(case=label,args=args,input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),rows=len(actual[1])-1,header=actual[0],column_header=actual[1][0],data_sha256=hashlib.sha256(('\n'.join(actual[1][1:])+'\n').encode()).hexdigest(),witness_rows=actual[1][1:6],full_header_and_rows_equal=True)
 if ext.endswith('gz'):
  record['bgzf_blocks']=blocks(dest);assert record['bgzf_blocks']>2
  checked(rust(['IndexFeatureFile','-I',str(dest)]))
  # Both readers validate the emitted BGZF + native TBI without recompression.
  count=O/(label+'.count');checked(rust(['CountVariants','-V',str(dest),'-O',str(count)]));assert count.read_text()=='900'
  oracle_count=O/(label+'.java-count');checked(original(['CountVariants','-V',str(dest),'-O',str(oracle_count)]));assert oracle_count.read_text()=='900'
  record['native_index_and_both_count_readers']=True
 return record
jobs=[(name,args,source,ext) for name,args in profiles for source in (plain,compressed) for ext in ('.vcf','.vcf.gz')]+[('original-index',profiles[-1][1],oracle_indexed,'.vcf.gz')]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:cases=list(pool.map(job,jobs))
report=dict(jar_sha256=sha,source_rows=900,input_bgzf_blocks=blocks(compressed),cases=cases)
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(cases),'full comparisons',flush=True)
# Strict failure checks are Rust safeguards, not claims of identical Java error timing.
guards=[]
def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.is_file()}
def reject(name,source,args=None,sidecar=None):
 for existing in (False,True):
  dest=O/(name+str(existing)+'.out.vcf.gz')
  if existing:dest.write_bytes(b'previous')
  if sidecar:pathlib.Path(str(dest)+sidecar).write_bytes(b'old-index')
  before=snapshot();q=rust(['SelectVariants','-V',str(source),'-O',str(dest),*flags,*(profiles[-1][1] if args is None else args)])
  if q.returncode==0:same_as_gatk(J,q.args,dest)
  else:assert snapshot()==before,(name,q.stderr)
  guards.append(dict(case=name,existing=existing,exit=q.returncode,error=q.stderr.strip()))
for name in ['missing-index','broken-index','late-crc','late-bad-row','ordinary-gzip']:
 src=O/(name+'.vcf.gz');src.write_bytes(compressed.read_bytes())
 if name!='missing-index':shutil.copyfile(str(compressed)+'.tbi',str(src)+'.tbi')
 if name=='broken-index':pathlib.Path(str(src)+'.tbi').write_bytes(b'broken')
 if name=='late-crc':
  b=bytearray(src.read_bytes());at=0;offsets=[]
  while at<len(b):offsets.append(at);at+=int.from_bytes(b[at+16:at+18],'little')+1
  end=offsets[-1];b[end-8]^=1;src.write_bytes(b)
 if name=='late-bad-row':src.write_bytes(bgzf((body+rows[-1].rsplit('\t',1)[0]+'\t0/9:3,5,7:20:PASS:20:60,40,20,30,10,0\n').encode(),113))
 if name=='ordinary-gzip':src.write_bytes(gzip.compress(body.encode(),mtime=0))
 reject(name,src)
 if name=='late-bad-row':reject('hidden-late-bad-row',src,profiles[-1][1]+['-select-type','INDEL'])
for suffix in ['.tbi','.csi','.idx']:reject('existing'+suffix,compressed,sidecar=suffix)
reject('interval-padding-unsupported',compressed,profiles[-1][1]+['-L','chr1:1-10','-ip','1'])
before=snapshot();q=rust(['SelectVariants','-V',str(compressed),'-O',str(compressed),*flags,*profiles[-1][1]]);assert q.returncode!=0 and snapshot()==before;guards.append(dict(case='same-input-output',exit=q.returncode))
assert not list(O.glob('.gatk-rust-vcf-*.tmp'))
report['guards']=guards;report['index_limit']='TBI structure validated; sequential full scan does not certify index/data association or seek offsets.'
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(guards),'failure guards',flush=True)
