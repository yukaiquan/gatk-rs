#!/usr/bin/env python3
"""Physical transport of approved cohorts; frozen row oracles, no Java/caller/BAM."""
import argparse,gzip,hashlib,json,resource,signal,subprocess,shutil
from pathlib import Path
import pysam
from bam_fixtures import bgzf
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=R/'target/debug/gatkrs';F=R/'tests/work/cohort-native';V=R/'tests/work/cohort-native-final';oracle=json.loads((V/'verification.json').read_text());checks=[];guards=[];queries=[];hashes={}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def text(p):return gzip.decompress(p.read_bytes()).decode() if str(p).endswith('.gz') else p.read_text()
def rows(p):return [l for l in text(p).splitlines() if not l.startswith('#')]
def run(c,pre=None):return subprocess.run(list(map(str,c)),capture_output=True,text=True,timeout=30,env={'PATH':''},preexec_fn=pre)
def ext(fmt):return '.csi' if fmt=='CSI' else '.tbi'
def opts(fmt):return ['--rust-index-format','CSI'] if fmt=='CSI' else []
def merge(ref,paths,out,n,fmt):return [B,'CombineGVCFs','--rust-experimental','true','--rust-cohort-size',str(n),'-R',ref,*[x for p in paths for x in ['-V',p]],'-O',out,'--create-output-variant-index','false']+opts(fmt)
def genotype(ref,src,out,n,fmt):return [B,'GenotypeGVCFs','--rust-experimental','true','--rust-cohort-size',str(n),'-R',ref,'-V',src,'-O',out,'--create-output-variant-index','false']+opts(fmt)
def query(path,fmt):
 rs=rows(path)
 def span(l):
  f=l.split('\t');s=int(f[1]);end=next((int(t[4:]) for t in f[7].split(';') if t.startswith('END=')),s+len(f[3])-1);return s,end
 starts=[span(l) for l in rs];windows=[(starts[0][0],starts[-1][1]),(starts[0][0],starts[0][0]),(451,451),(starts[-1][1],starts[-1][1]),(900,910)]
 with pysam.TabixFile(str(path),index=str(path)+ext(fmt)) as t:
  for s,e in windows:
   got=list(t.fetch('chr1',s-1,e));expected=[l for l in rs if span(l)[0]<=e and span(l)[1]>=s];assert got==expected,(path,fmt,s,e);queries.append({'file':str(path.relative_to(O)),'index':ext(fmt),'region':[s,e],'hits':len(got)})
def pack(src,dst,fmt):
 raw=src.read_bytes();dst.write_bytes(bgzf(raw,700));assert gzip.decompress(dst.read_bytes())==raw
 pysam.tabix_index(str(dst),preset='vcf',csi=fmt=='CSI',force=False);query(dst,fmt);return dst
def index_native(path,fmt):
 assert not any(Path(str(path)+s).exists() for s in ['.tbi','.csi','.idx'])
 q=run([B,'IndexFeatureFile','-I',path]+opts(fmt));assert q.returncode==0,q.stderr;query(path,fmt)
for case in oracle['cases']:
 name=case['case'];d=F/name;n=len(case['samples']);ref=d/'ref.fa'
 for file in ['ref.fa']+[s+'.g.vcf' for s in case['samples']]:
  assert sha(d/file)==case['hashes'][file];hashes[str(d/file)]=sha(d/file)
 for fmt in ['TBI','CSI']:
  folder=O/(name+'-'+fmt);folder.mkdir();sources={s:pack(d/(s+'.g.vcf'),folder/(s+'.g.vcf.gz'),fmt) for s in case['samples']}
  for c in case['results'][:2]:
   order=c['order'];sub=folder/order;sub.mkdir();m=sub/'merged.g.vcf.gz';q=run(merge(ref,[sources[s] for s in order],m,n,fmt));assert q.returncode==0,q.stderr;assert rows(m)==c['intermediate_rows'];index_native(m,fmt)
   original=V/name/(order+'.original.g.vcf');assert rows(original)==c['intermediate_rows'];hashes[str(original)]=sha(original);om=pack(original,sub/'original.g.vcf.gz',fmt)
   results=[]
   for producer,src in [('rust',m),('original',om)]:
    out=sub/(producer+'.vcf.gz');q=run(genotype(ref,src,out,n,fmt));assert q.returncode==0,q.stderr;assert rows(out)==c['final_rows'];index_native(out,fmt);results.append({'producer':producer,'output_sha256':sha(out),'rows':len(rows(out))})
    before=out.read_bytes();q=run(genotype(ref,src,out,n,fmt));assert q.returncode!=0 and out.read_bytes()==before;guards.append(name+fmt+order+producer+'-overwrite')
   before=m.read_bytes();q=run(merge(ref,[sources[s] for s in order],m,n,fmt));assert q.returncode!=0 and m.read_bytes()==before;guards.append(name+fmt+order+'-overwrite')
   checks.append({'case':name,'order':order,'format':fmt,'merged_rows':len(rows(m)),'merged_sha256':sha(m),'finals':results})
# Late-file corruption and ambiguity tested in both selected index modes and commands.
ref=F/'five_dual/ref.fa'
for fmt in ['TBI','CSI']:
 folder=O/('five_dual-'+fmt);sources=[folder/(s+'.g.vcf.gz') for s in 'ABCDE'];m=folder/'ABCDE/merged.g.vcf.gz'
 for role,valid in [('merge',sources[-1]),('genotype',folder/'ABCDE/original.g.vcf.gz')]:
  for bad in ['ambiguous','missing_index','bad_index','late_crc','missing_eof','plain_gzip','existing_output','write_failure']:
   d=O/(fmt+'-'+role+'-'+bad);d.mkdir();src=d/'input.g.vcf.gz';shutil.copyfile(valid,src);idx=Path(str(src)+ext(fmt));shutil.copyfile(str(valid)+ext(fmt),idx)
   if bad=='ambiguous':Path(str(src)+('.tbi' if fmt=='CSI' else '.csi')).write_bytes(b'conflict')
   elif bad=='missing_index':idx.unlink()
   elif bad=='bad_index':idx.write_bytes(b'broken')
   elif bad=='missing_eof':src.write_bytes(src.read_bytes()[:-28])
   elif bad=='plain_gzip':src.write_bytes(gzip.compress(gzip.decompress(src.read_bytes())))
   elif bad=='late_crc':
    data=bytearray(src.read_bytes());pos=0;blocks=[]
    while pos<len(data):
     size=int.from_bytes(data[pos+16:pos+18],'little')+1;blocks.append((pos,size));pos+=size
    assert len(blocks)>=3, 'late CRC requires a valid prefix block';last,size=blocks[-2];data[last+size-8]^=1;src.write_bytes(data)
   out=d/('new.g.vcf.gz' if role=='merge' else 'new.vcf.gz')
   if bad=='existing_output':out.write_bytes(b'keep')
   c=merge(ref,sources[:-1]+[src],out,5,fmt) if role=='merge' else genotype(ref,src,out,5,fmt)
   def limit():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(128,128))
   before={p.name:p.read_bytes() for p in d.iterdir()};q=run(c,limit if bad=='write_failure' else None);assert q.returncode!=0 and before=={p.name:p.read_bytes() for p in d.iterdir()},(fmt,role,bad,q.stderr);guards.append({'format':fmt,'role':role,'case':bad,'error':q.stderr.strip()})
  out=O/(fmt+'-'+role+'-race'+('.g.vcf.gz' if role=='merge' else '.vcf.gz'));c=merge(ref,sources,out,5,fmt) if role=='merge' else genotype(ref,m,out,5,fmt);jobs=[subprocess.Popen(list(map(str,c)),stdout=subprocess.PIPE,stderr=subprocess.PIPE,env={'PATH':''}) for _ in range(2)]
  for q in jobs:q.communicate(timeout=30)
  assert sorted(q.returncode for q in jobs)==[0,2];expected=next(x for x in oracle['cases'] if x['case']=='five_dual')['results'][0];assert rows(out)==expected['intermediate_rows' if role=='merge' else 'final_rows'];guards.append(fmt+role+'-race')
assert hashes=={p:sha(Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps({'checks':checks,'guards':guards,'queries':queries,'input_hashes':hashes,'pysam':pysam.__version__,'oracle_sha256':sha(V/'verification.json'),'physical_compression_only':True,'index_policy':'structural validation and full scan, no source-index seeking/freshness proof','new_Java_BAM_caller':False},indent=2)+'\n');print('PASS',len(checks),'merges;',sum(len(c['finals']) for c in checks),'finals;',len(queries),'HTSlib queries;',len(guards),'guards')
