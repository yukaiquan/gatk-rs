#!/usr/bin/env python3
"""Saved Rust gVCF text -> validated bundle. Never opens BAM or invokes Caller."""
import argparse,pathlib,json,hashlib,subprocess,gzip,concurrent.futures,resource,signal
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
M=json.loads((R/'docs/three-stage-cold-results.json').read_text());root=pathlib.Path(M['working_directory']);binary=next(d['executable'] for l in (R/'tests/work/producer-test-build.json').read_text().splitlines() if (d:=json.loads(l)).get('executable'))
ref=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();assert sha(ref)==M['input_sha256'][str(ref)]
checks=[];queries=[];guards=[];hashes={str(ref):sha(ref)}
def run(source,dest,reference=ref,fault=False):
 def pre():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(32,32))
 return subprocess.run([binary,'--exact','core_gvcf_output::bundle_tests::saved_producer_publish_probe','--ignored','--nocapture'],cwd='/tmp',env={'PATH':'','GATKRS_SAVED_PRODUCER':str(source),'GATKRS_SAVED_REFERENCE':str(reference),'GATKRS_PRODUCER_BUNDLE':str(dest)},capture_output=True,text=True,timeout=30,preexec_fn=pre if fault else None)
def snapshot():return {str(p):sha(p) for p in O.rglob('*') if p.is_file()}
def reject(label,source,dest=None,reference=ref,fault=False):
 before=snapshot();q=run(source,dest or O/(label+'-bundle'),reference,fault);assert q.returncode!=0,(label,q.stdout);assert snapshot()==before;assert not list(O.rglob('.gatk-*'));guards.append(label)
for case in M['checks']:
 for stage in [s for s in case['stages'] if s['stage'] in ['snp','reference']]:
  label=case['case']+case['order']+'-'+stage['stage'];source=root/(case['case']+case['order'])/(stage['stage']+'.g.vcf');assert sha(source)==stage['sha256'];hashes[str(source)]=sha(source)
  out=O/label;q=run(source,out);assert q.returncode==0,q.stdout+q.stderr
  v=out/'sample.g.vcf.gz';assert {p.name for p in out.iterdir()}=={'sample.g.vcf.gz','sample.g.vcf.gz.csi'};assert gzip.decompress(v.read_bytes())==source.read_bytes()
  text=source.read_text();rows=[l.split('\t') for l in text.splitlines() if not l.startswith('#')];start=int(rows[0][1]);end=int(dict(t.split('=',1) for t in rows[-1][7].split(';')).get('END',rows[-1][1]))
  with pysam.TabixFile(str(v),index=str(v)+'.csi') as t:
   for lo,hi in [(start-1,end),(start,start+1),(end,end+1)]:
    expected=['\t'.join(f) for f in rows if int(f[1])-1<hi and int(dict(t.split('=',1) for t in f[7].split(';')).get('END',f[1]))>lo];actual=list(t.fetch(rows[0][0],lo,hi));assert actual==expected;queries.append(dict(case=label,start=lo,end=hi,rows=len(actual)))
  reject('existing-'+label,source,out);checks.append(dict(case=label,input_sha256=sha(source),whole_text_equal=True,records=len(rows),source=[l for l in text.splitlines() if l.startswith('##source=')]))
source=root/'depth1q20SR/snp.g.vcf';text=source.read_text()
for name in ['producer','duplicate-source','NON_REF','PL','SB','REF','late-record','block-gap']:
 ls=text.splitlines();i=next(i for i,l in enumerate(ls) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');f=ls[i].split('\t');v=f[9].split(':')
 if name=='producer':ls=[l.replace('##source=gatk-rust-isolated-snp-development','##source=gatk-rust-reference-only-development') for l in ls]
 if name=='duplicate-source':ls.insert(1,'##source=unknown');i+=1
 if name=='NON_REF':f[4]=f[4].split(',')[0]
 if name=='PL':v[4]='0,0,0'
 if name=='SB':v[5]='0,0,0,0'
 if name=='REF':f[3]='A' if f[3]!='A' else 'C'
 f[9]=':'.join(v);ls[i]='\t'.join(f)
 if name=='late-record':ls.append('broken')
 if name=='block-gap':j=next(j for j,l in enumerate(ls) if not l.startswith('#'));z=ls[j].split('\t');z[7]=z[7].replace('END=', 'UNKNOWN=');ls[j]='\t'.join(z)
 changed='\n'.join(ls)+'\n';assert changed!=text;bad=O/(name+'.g.vcf');bad.write_text(changed);reject(name,bad)
reject('write-failure',source,fault=True)
empty=O/'existing-empty';empty.mkdir();reject('empty-directory',source,empty)
link=O/'dangling';link.symlink_to(O/'missing');reject('dangling',source,link);assert link.is_symlink()
out=O/'race'
with concurrent.futures.ThreadPoolExecutor(2) as pool:rs=list(pool.map(lambda _:run(source,out),range(2)))
assert sorted(r.returncode==0 for r in rs)==[False,True];assert gzip.decompress((out/'sample.g.vcf.gz').read_bytes())==source.read_bytes();guards.append('race-one-winner')
assert hashes=={p:sha(pathlib.Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps(dict(checks=checks,queries=queries,guards=guards,input_hashes=hashes,test_binary_sha256=sha(pathlib.Path(binary)),scope='file interface only; no caller/BAM',runtime_path=''),indent=2)+'\n');print('PASS',len(checks),'saved text publications',len(queries),'CSI queries',len(guards),'guards')
