#!/usr/bin/env python3
"""Installed region merge bundle -> independently launched genotype bundle; frozen inputs only."""
import argparse,gzip,hashlib,json,pathlib,resource,signal,subprocess
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--bin',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();B=a.bin.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';D=R/'tests/work/core-region-input-v3';oracle=json.loads((R/'docs/core-region-input-results.json').read_text());sources=[D/f'extracted{i}.gvcf' for i in range(2)]
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();rows=lambda t:[l for l in t.splitlines() if not l.startswith('#')]
assert sha(F)==oracle['input_hashes'][str(F)]
for i,s in enumerate(sources):assert sha(s)==oracle['extraction'][i]['sha256']
original_hashes={str(x):sha(x) for x in [F,*sources]};checks=[];guards=[];queries=[]
def run(cmd,pre=None):return subprocess.run(list(map(str,cmd)),cwd='/tmp',env={'PATH':''},capture_output=True,text=True,preexec_fn=pre,timeout=30)
def merge(inp,out,bundle=True):return [B,'CombineGVCFs','--rust-experimental','true','--rust-region-input','true','-R',F,'-V',inp[0],'-V',inp[1],'-O',out]+(['--rust-output-bundle','CSI'] if bundle else ['--create-output-variant-index','false'])
def final(src,out):return [B,'GenotypeGVCFs','--rust-experimental','true','--rust-indexed-reference','true','--rust-index-format','CSI','--rust-output-bundle','CSI','-R',F,'-V',src,'-O',out]
def no_stage():assert not list(O.rglob('.gatk-workflow-stage-*'))
def verify(out,name,expected):
 assert sorted(p.name for p in out.iterdir())==[name,name+'.csi']
 path=out/name;actual=rows(gzip.decompress(path.read_bytes()).decode());assert actual==expected
 with pysam.TabixFile(str(path),index=str(path)+'.csi') as t:
  for start,end in [(0,1),(380,381),(449,450),(499,500),(500,501),(549,550),(619,620),(650,651)]:
   want=[]
   for line in expected:
    f=line.split('\t');lo=int(f[1])-1;hi=next((int(x[4:]) for x in f[7].split(';') if x.startswith('END=')),lo+len(f[3]))
    if lo<end and hi>start:want.append(line)
   got=list(t.fetch('chr1',start,end));assert got==want,(start,end,got,want)
   queries.append(dict(file=str(path),start=start,end=end,rows=got))
 no_stage();return path
for order,inputs in [('SR',sources),('RS',sources[::-1])]:
 expected=next(c for c in oracle['cases'] if c['order']==order)
 dest=O/(order+'-merge');q=run(merge(inputs,dest));assert q.returncode==0,q.stderr
 path=verify(dest,'merged.g.vcf.gz',expected['merged_rows']);assert '##source=gatk-rust-native-combine-dev' in gzip.decompress(path.read_bytes()).decode()
 out=O/(order+'-final');q=run(final(path,out));assert q.returncode==0,q.stderr;verify(out,'final.vcf.gz',expected['final_rows'])
 plain=O/(order+'.g.vcf');q=run(merge(inputs,plain,False));assert q.returncode==0 and rows(plain.read_text())==expected['merged_rows'];assert all(not pathlib.Path(str(plain)+x).exists() for x in ['.idx','.tbi','.csi'])
 checks.append(dict(order=order,merged_rows=expected['merged_rows'],final_rows=expected['final_rows'],plain_sha256=sha(plain),bundle_sha256=sha(path)))
 for command,target in [(merge(inputs,dest),dest),(final(path,out),out)]:
  before={x.name:sha(x) for x in target.iterdir()};q=run(command);assert q.returncode!=0 and before=={x.name:sha(x) for x in target.iterdir()};guards.append('existing-'+target.name);no_stage()
def reject(label,cmd,target):
 q=run(cmd);assert q.returncode!=0 and not target.exists(),(label,q.stderr);no_stage();guards.append(dict(case=label,error=q.stderr.strip()))
for label,extra in [('index-false',['--create-output-variant-index','false']),('index-true',['--create-output-variant-index','true']),('rust-pair',['--rust-input-mode','rust-pair']),('three',['--rust-three-sample','true']),('four',['--rust-cohort-size','4']),('input-CSI',['--rust-index-format','CSI']),('duplicate',['--rust-output-bundle','CSI']),('bad-format',['--rust-output-bundle','TBI'])]:
 out=O/label;reject(label,merge(sources,out)+extra,out)
out=O/'without-region';c=merge(sources,out);i=c.index('--rust-region-input');del c[i:i+2];reject('without-region',c,out)
for label,content in [('unknown-source',sources[0].read_text().replace('##source=HaplotypeCaller','##source=unknown')),('late-error',sources[0].read_text()+'broken\n')]:
 x=O/(label+'.gvcf');x.write_text(content);out=O/label;reject(label,merge([x,sources[1]],out),out)
for kind in ['directory','file','symlink']:
 out=O/('existing-'+kind)
 if kind=='directory':out.mkdir()
 elif kind=='file':out.write_text('sentinel')
 else:out.symlink_to(O/'existing-file')
 q=run(merge(sources,out));assert q.returncode!=0;no_stage();guards.append('existing-'+kind)
assert (O/'existing-file').read_text()=='sentinel' and not list((O/'existing-directory').iterdir()) and (O/'existing-symlink').is_symlink()
for suffix in ['.idx','.tbi','.csi']:
 out=O/('sidecar'+suffix);side=pathlib.Path(str(out)+suffix);side.write_text('sentinel');reject('sidecar'+suffix,merge(sources,out),out);assert side.read_text()=='sentinel'
def limited():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(64,64))
out=O/'write-failure';q=run(merge(sources,out),limited);assert q.returncode!=0 and not out.exists();no_stage();guards.append('write-failure')
# Damage only scratch copies; the successful installed merge artifact stays untouched.
for label in ['bad-csi','conflicting-tbi','late-bgzf']:
 d=O/label;d.mkdir();src=d/'merged.g.vcf.gz';origin=O/'SR-merge/merged.g.vcf.gz';src.write_bytes(origin.read_bytes());idx=pathlib.Path(str(src)+'.csi');idx.write_bytes(pathlib.Path(str(origin)+'.csi').read_bytes())
 if label=='bad-csi':idx.write_bytes(idx.read_bytes()[:-28])
 if label=='conflicting-tbi':pathlib.Path(str(src)+'.tbi').write_text('sentinel')
 if label=='late-bgzf':src.write_bytes(src.read_bytes()[:-28])
 out=d/'final';reject(label,final(src,out),out)
for mode in ['merge','final']:
 out=O/(mode+'-race');command=merge(sources,out) if mode=='merge' else final(O/'SR-merge/merged.g.vcf.gz',out)
 ps=[subprocess.Popen(list(map(str,command)),cwd='/tmp',env={'PATH':''},stdout=subprocess.PIPE,stderr=subprocess.PIPE) for _ in range(2)]
 for q in ps:q.communicate(timeout=30)
 assert sorted(q.returncode for q in ps)==[0,2]
 expected=oracle['cases'][0];verify(out,'merged.g.vcf.gz' if mode=='merge' else 'final.vcf.gz',expected['merged_rows' if mode=='merge' else 'final_rows']);guards.append(mode+'-race')
assert original_hashes=={p:sha(pathlib.Path(p)) for p in original_hashes}
(O/'results.json').write_text(json.dumps(dict(checks=checks,guards=guards,queries=queries,input_hashes=original_hashes,binary_sha256=sha(B),scope='Installed bounded native region pipeline; no Java/BAM/caller; empty PATH'),indent=2)+'\n');print('PASS',len(checks),'installed chains',len(queries),'CSI queries',len(guards),'guards')
