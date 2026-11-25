#!/usr/bin/env python3
"""Installed 4/5-sample single-SNP bundle chains; frozen native inputs only."""
import argparse,gzip,hashlib,json,pathlib,subprocess,resource,signal
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--bin',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();B=a.bin.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
F=R/'tests/work/cohort-native';V=R/'tests/work/cohort-native-final';oracle=json.loads((V/'verification.json').read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();rows=lambda t:[l for l in t.splitlines() if not l.startswith('#')];checks=[];guards=[];queries=[];hashes={}
def run(c,pre=None):return subprocess.run(list(map(str,c)),cwd='/tmp',env={'PATH':''},capture_output=True,text=True,preexec_fn=pre,timeout=30)
def merge(ref,inputs,out,n,transport='plain',bundle=True):return [B,'CombineGVCFs','--rust-experimental','true','--rust-cohort-size',str(n),'-R',ref,*sum([['-V',s] for s in inputs],[]),'-O',out]+(['--rust-index-format','CSI'] if transport=='CSI' else [])+(['--rust-output-bundle','CSI'] if bundle else ['--create-output-variant-index','false'])
def final(ref,src,out,n):return [B,'GenotypeGVCFs','--rust-experimental','true','--rust-cohort-size',str(n),'--rust-index-format','CSI','--rust-output-bundle','CSI','-R',ref,'-V',src,'-O',out]
def nostage():assert not list(O.rglob('.gatk-workflow-stage-*'))
def query(path,index,expected,site):
 chrom=expected[0].split('\t')[0]
 with pysam.TabixFile(str(path),index=str(index)) as t:
  for start,end in [(0,100000),(site-1,site),(99999,100000)]:
   want=[]
   for line in expected:
    f=line.split('\t');lo=int(f[1])-1;hi=next((int(x[4:]) for x in f[7].split(';') if x.startswith('END=')),lo+len(f[3]))
    if lo<end and hi>start:want.append(line)
   actual=list(t.fetch(chrom,start,end));assert actual==want,(path,start,actual,want)
   queries.append(dict(path=str(path),index=str(index),start=start,end=end,rows=actual))
def verify(out,name,expected,site):
 assert sorted(x.name for x in out.iterdir())==[name,name+'.csi'];path=out/name
 assert rows(gzip.decompress(path.read_bytes()).decode())==expected
 query(path,pathlib.Path(str(path)+'.csi'),expected,site);nostage();return path
jobs=[]
for case in oracle['cases']:
 d=F/case['case'];ref=d/'ref.fa';n=len(case['samples']);assert n in [4,5]
 for name in ['ref.fa']+[s+'.g.vcf' for s in case['samples']]:assert sha(d/name)==case['hashes'][name];hashes[str(d/name)]=sha(d/name)
 selected=[(case['results'][0],'plain'),(case['results'][1],'CSI')]
 if case['case'].endswith('single'):selected.append((case['results'][0],'TBI'))
 for c,transport in selected:
  key=case['case']+'-'+c['order']+'-'+transport;job=O/key;job.mkdir();inputs=[];site=int(c['final_rows'][0].split('\t')[1])
  for sample in c['order']:
   source=d/(sample+'.g.vcf');inp=source
   if transport!='plain':
    inp=job/(sample+'.g.vcf.gz');pysam.tabix_compress(str(source),str(inp));assert gzip.decompress(inp.read_bytes())==source.read_bytes()
    q=run([B,'IndexFeatureFile','-I',inp]+(['--rust-index-format','CSI'] if transport=='CSI' else []));assert q.returncode==0,q.stderr
    query(inp,pathlib.Path(str(inp)+('.csi' if transport=='CSI' else '.tbi')),rows(source.read_text()),site)
   inputs.append(inp)
  out=job/'merged';q=run(merge(ref,inputs,out,n,transport));assert q.returncode==0,q.stderr;merged=verify(out,'merged.g.vcf.gz',c['intermediate_rows'],site)
  dest=job/'final';q=run(final(ref,merged,dest,n));assert q.returncode==0,q.stderr;verify(dest,'final.vcf.gz',c['final_rows'],site)
  for command,target in [(merge(ref,inputs,out,n,transport),out),(final(ref,merged,dest,n),dest)]:
   before={x.name:sha(x) for x in target.iterdir()};q=run(command);assert q.returncode!=0 and before=={x.name:sha(x) for x in target.iterdir()};guards.append('existing-'+str(target));nostage()
  if transport=='plain':
   plain=job/'default.g.vcf';q=run(merge(ref,inputs,plain,n,bundle=False));assert q.returncode==0 and rows(plain.read_text())==c['intermediate_rows'];assert all(not pathlib.Path(str(plain)+x).exists() for x in ['.idx','.tbi','.csi'])
  checks.append(dict(case=case['case'],order=c['order'],input_transport=transport,merged_rows=c['intermediate_rows'],final_rows=c['final_rows']))
  jobs.append((ref,inputs,n,transport,merged,c,site))
ref,inputs,n,transport,merged,c,site=jobs[0]
def reject(label,command,out):
 q=run(command);assert q.returncode!=0 and not out.exists(),(label,q.stderr);nostage();guards.append(dict(case=label,error=q.stderr.strip()))
for label,extra in [('index-false',['--create-output-variant-index','false']),('index-true',['--create-output-variant-index','true']),('region',['--rust-region-input','true']),('rust-pair',['--rust-input-mode','rust-pair']),('three',['--rust-three-sample','true']),('duplicate',['--rust-output-bundle','CSI']),('wrong-index-selection',['--rust-index-format','CSI'])]:
 out=O/label;reject(label,merge(ref,inputs,out,n)+extra,out)
for label,ps in [('wrong-count',inputs[:-1]),('duplicate-sample',inputs[:-1]+[inputs[0]])]:
 out=O/label;reject(label,merge(ref,ps,out,n),out)
for label,data in [('unknown-producer',inputs[-1].read_text().replace('##source=HaplotypeCaller','##source=unknown')),('late-error',inputs[-1].read_text()+'broken\n')]:
 src=O/(label+'.g.vcf');src.write_text(data);out=O/label;reject(label,merge(ref,inputs[:-1]+[src],out,n),out)
# Three-sample input transport remains unchanged, even with otherwise valid files.
d=R/'tests/work/three-native/single';third=O/'three.g.vcf.gz';pysam.tabix_compress(str(d/'C.g.vcf'),str(third));q=run([B,'IndexFeatureFile','-I',third]);assert q.returncode==0,q.stderr
out=O/'three-compressed';reject('three-compressed',[B,'CombineGVCFs','--rust-experimental','true','--rust-three-sample','true','-R',d/'ref.fa','-V',d/'A.g.vcf','-V',d/'B.g.vcf','-V',third,'-O',out,'--rust-output-bundle','CSI'],out)
out=O/'three-compressed-default.g.vcf';reject('three-compressed-default',[B,'CombineGVCFs','--rust-experimental','true','--rust-three-sample','true','-R',d/'ref.fa','-V',d/'A.g.vcf','-V',d/'B.g.vcf','-V',third,'-O',out,'--create-output-variant-index','false'],out)
cr,ci,cn,ct,_,_,_=next(job for job in jobs if job[3]=='CSI');out=O/'CSI-input-with-default-TBI';reject('CSI-input-with-default-TBI',merge(cr,ci,out,cn),out)
for label in ['bad-csi','ambiguous-sidecar']:
 d=O/label;d.mkdir();copy=d/'merged.g.vcf.gz';copy.write_bytes(merged.read_bytes());idx=pathlib.Path(str(copy)+'.csi');idx.write_bytes(pathlib.Path(str(merged)+'.csi').read_bytes())
 if label=='bad-csi':idx.write_bytes(idx.read_bytes()[:-28])
 else:pathlib.Path(str(copy)+'.tbi').write_text('sentinel')
 out=d/'result';reject(label,final(ref,copy,out,n),out)
def limited():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(64,64))
for mode in ['merge','final']:
 out=O/(mode+'-write-failure');command=merge(ref,inputs,out,n) if mode=='merge' else final(ref,merged,out,n);q=run(command,limited);assert q.returncode!=0 and not out.exists();guards.append(mode+'-write-failure');nostage()
 out=O/(mode+'-race');command=merge(ref,inputs,out,n) if mode=='merge' else final(ref,merged,out,n)
 ps=[subprocess.Popen(list(map(str,command)),cwd='/tmp',env={'PATH':''},stdout=subprocess.PIPE,stderr=subprocess.PIPE) for _ in range(2)]
 for q in ps:q.communicate(timeout=30)
 assert sorted(q.returncode for q in ps)==[0,2];verify(out,'merged.g.vcf.gz' if mode=='merge' else 'final.vcf.gz',c['intermediate_rows' if mode=='merge' else 'final_rows'],site);guards.append(mode+'-race')
assert hashes=={p:sha(pathlib.Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps(dict(checks=checks,guards=guards,queries=queries,input_hashes=hashes,binary_sha256=sha(B),scope='Installed frozen native four/five sample single SNP bundle chains; no Java/BAM/caller'),indent=2)+'\n');print('PASS',len(checks),'chains',len(queries),'queries',len(guards),'guards')
