#!/usr/bin/env python3
"""Native compressed handoff and independent HTSlib reads/queries; saved inputs only."""
import argparse,gzip,hashlib,json,resource,signal,subprocess
import pysam
assert pysam.__version__ == "0.23.3"
from pathlib import Path
from bam_fixtures import bgzf
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);B=R/'target/debug/gatkrs'
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def run(c,pre=None):return subprocess.run(list(map(str,c)),env={'PATH':''},capture_output=True,text=True,timeout=30,preexec_fn=pre)
def pack(src,dest):
 data=src.read_bytes();dest.write_bytes(bgzf(data,1000));assert gzip.decompress(dest.read_bytes())==data
 q=run([B,'IndexFeatureFile','-I',dest]);assert q.returncode==0,q.stderr
 return dest
checks=[];guards=[];jobs=[]
m=json.loads((R/'docs/core-gvcf-acceptance.json').read_text())
for c in m['cases']:
 for path,h in c['untouched_original_input_hashes'].items():assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==h
 inputs=list(map(Path,c['untouched_original_input_hashes']))
 for order in c['orders']:jobs.append((c['case']+''.join(map(str,order['order'])),R/'tests/work/core-acceptance-native/ref.fa',[inputs[int(i)] for i in order['order']],order['original_merged_rows'],order['original_final_rows'],False))
m=json.loads((R/'docs/original-rust-pair-baseline.json').read_text())
for c in m['cases']:
 inputs=[R/'tests/work/haplotype-cli-final/balanced24.g.vcf',R/f"tests/work/hc-reference-final/{c['case']}.g.vcf"]
 if c['order']=='RS':inputs.reverse()
 jobs.append((c['case']+c['order'],R/'tests/work/nonref-likelihoods/balanced24/ref.fa',inputs,c['merged_rows'],c['final_rows'],True))
def combine(ref,inputs,out,mode):return [B,'CombineGVCFs','--rust-experimental','true','-R',ref,'-V',inputs[0],'-V',inputs[1],'-O',out,'--create-output-variant-index','false']+(['--rust-input-mode','rust-pair'] if mode else [])
def genotype(ref,src,out,mode):return [B,'GenotypeGVCFs','--rust-experimental','true','-R',ref,'-V',src,'-O',out,'--create-output-variant-index','false']+(['--rust-input-mode','rust-pair'] if mode else [])

def verify(path,expected):
 with pysam.BGZFile(str(path),'rb') as f: text=f.read().decode()
 assert [l for l in text.splitlines() if not l.startswith('#')]==expected
 assert not Path(str(path)+'.tbi').exists(), 'automatic index unexpectedly emitted'
 hts=str(path)+'.hts.tbi';pysam.tabix_index(str(path),preset='vcf',index=hts)
 q=run([B,'IndexFeatureFile','-I',path]);assert q.returncode==0,q.stderr
 parsed=[l.split('\t') for l in expected];contig=parsed[0][0]
 def end(f):return int(next((x[4:] for x in f[7].split(';') if x.startswith('END=')),str(int(f[1])+len(f[3])-1)))
 queries=[(0,2000),(int(parsed[0][1])-1,int(parsed[0][1])),(int(parsed[-1][1])-1,int(parsed[-1][1])),(1999,2000)]
 for index in [hts,str(path)+'.tbi']:
  with pysam.TabixFile(str(path),index=index) as t:
   for start,stop in queries:
    wanted=[l for l,f in zip(expected,parsed) if int(f[1])-1<stop and end(f)>start]
    assert list(t.fetch(contig,start,stop))==wanted,(path,index,start)
 return len(queries)*2
for name,ref,inputs,merged_rows,final_rows,mode in jobs:
 d=O/name;d.mkdir();merged=d/'merged.g.vcf.gz';final=d/'final.vcf.gz'
 q=run(combine(ref,inputs,merged,mode));assert q.returncode==0,q.stderr
 assert set(d.iterdir())=={merged}
 queries=verify(merged,merged_rows)
 q=run(genotype(ref,merged,final,mode));assert q.returncode==0,q.stderr
 queries+=verify(final,final_rows)
 for c,dest in [(combine(ref,inputs,merged,mode),merged),(genotype(ref,merged,final,mode),final)]:
  before=dest.read_bytes();assert run(c).returncode!=0 and dest.read_bytes()==before
 checks.append({'case':name,'rust_pair':mode,'merged_rows':len(merged_rows),'final_rows':len(final_rows),'exact_rows':True,'HTSlib_queries':queries,'no_automatic_sidecars':True,'no_overwrite':True})
name,ref,inputs,mrows,frows,mode=jobs[0];merged=O/name/'merged.g.vcf.gz'
for tool in ['combine','genotype']:
 suffix='.g.vcf.gz' if tool=='combine' else '.vcf.gz'
 def call(dest):return combine(ref,inputs,dest,mode) if tool=='combine' else genotype(ref,merged,dest,mode)
 for bad in ['bad.gz','bad.gvcf.gz','.g.vcf.gz' if tool=='combine' else 'bad.g.vcf.gz']:
  d=O/(tool+'-suffix-'+str(len(guards)));d.mkdir();assert run(call(d/bad)).returncode!=0 and not list(d.iterdir());guards.append(tool+':'+bad)
 for ext in ['.tbi','.csi','.idx']:
  d=O/(tool+'-side'+ext);d.mkdir();dest=d/('new'+suffix);side=Path(str(dest)+ext);side.write_bytes(b'keep');assert run(call(dest)).returncode!=0 and side.read_bytes()==b'keep' and set(d.iterdir())=={side};guards.append(tool+ext)
 d=O/(tool+'-failure');d.mkdir()
 def limit():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(1,1))
 assert run(call(d/('new'+suffix)),limit).returncode!=0 and not list(d.iterdir());guards.append(tool+'_write_failure')
 d=O/(tool+'-race');d.mkdir();dest=d/('new'+suffix);ps=[subprocess.Popen(list(map(str,call(dest))),env={'PATH':''},stdout=subprocess.PIPE,stderr=subprocess.PIPE) for _ in range(2)]
 for q in ps:q.communicate(timeout=30)
 assert sum(q.returncode==0 for q in ps)==1 and set(d.iterdir())=={dest}
 assert [l for l in gzip.decompress(dest.read_bytes()).decode().splitlines() if not l.startswith('#')]==(mrows if tool=='combine' else frows);guards.append(tool+'_race')
result={'checks':checks,'guards':guards,'pysam':pysam.__version__,'HTSlib':pysam.__samtools_version__,'runtime_PATH':'','new_BAM_or_caller':False,'source':'Saved approved gVCFs, frozen original expected data rows','indexes':'Explicit independent HTSlib and native IndexFeatureFile operations, never paired publication'}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(checks),'handoffs;',sum(c['HTSlib_queries'] for c in checks),'queries;',len(guards),'guards')
