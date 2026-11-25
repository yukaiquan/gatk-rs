#!/usr/bin/env python3
"""Replay approved reference-only fixtures; no new BAM, caller oracle or integration."""
import argparse,hashlib,json,resource,signal,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',required=True,type=Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=R/'target/debug/gatkrs';F=R/'tests/work/ref-confidence-native-v2';N=R/'tests/work/reference-only-bam';m=json.loads((R/'docs/reference-only-bam-results.json').read_text());checks=[];guards=[]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def cmd(bam,ref,interval,dest):return list(map(str,[B,'HaplotypeCaller','--rust-experimental','true','--rust-reference-only','true','-R',ref,'-I',bam,'-L',interval,'-ERC','GVCF','-O',dest,'--create-output-variant-index','false']))
def run(c,pre=None):return subprocess.run(c,env={'PATH':''},cwd='/tmp',capture_output=True,text=True,timeout=30,preexec_fn=pre)
for c in m['comparisons']:
 if c['mode']!='blocks':continue
 d=F/c['case']
 for name,h in c['input_hashes'].items():assert sha(d/name)==h
 expected=c['rows'];first=expected[0].split('\t');last=expected[-1].split('\t');end=last[7].split('END=')[1];interval=f'{first[0]}:{first[1]}-{end}'
 dest=O/(c['case']+'.g.vcf');call=cmd(d/'reads.bam',d/'ref.fa',interval,dest);q=run(call);assert q.returncode==0,(c['case'],q.stderr)
 assert rows(dest)==expected==rows(N/c['case']/'GVCF.vcf')
 assert '##source=gatk-rust-reference-only-development\n' in dest.read_text()
 before=dest.read_bytes();q=run(call);assert q.returncode!=0 and dest.read_bytes()==before
 checks.append({'case':c['case'],'rows':len(expected),'input_hashes':c['input_hashes'],'exact_rows':True,'truthful_source':True,'preserve_existing':True})
base=F/'tail8'
def reject(name,c,d,expected_files):
 q=run(c);assert q.returncode!=0 and set(d.iterdir())==set(expected_files),(name,q.stderr)
 guards.append({'case':name,'error':q.stderr.strip()})
# These are existing approved negative files, not generated/revised here. No paired input.
for name in ['snp','late_snp','reverse','low_mapq','indel','depth51','low_bq','corrupt_tail']:
 bam=N/(name+'.bam');h=sha(bam);d=O/name;d.mkdir();reject(name,cmd(bam,base/'ref.fa','chr1:301-750',d/'new.g.vcf'),d,[]);assert sha(bam)==h;guards[-1]['input_sha256']=h
# Existing SNP at500 is outside301–450; validation still scans all read bases.
d=O/'outside_alt';d.mkdir();reject('ALT_outside_request',cmd(N/'snp.bam',base/'ref.fa','chr1:301-450',d/'new.g.vcf'),d,[])
for name,change in {
 'missing_interval':lambda c:c[:c.index('-L')]+c[c.index('-L')+2:],
 'false_profile':lambda c:[*c[:5],'false',*c[6:]],
 'duplicate_profile':lambda c:c+['--rust-reference-only','true'],
 'missing_opt_in':lambda c:c[:2]+c[4:],
 'default_no_fallback':lambda c:c[:4]+c[6:],
}.items():
 d=O/name;d.mkdir();reject(name,change(cmd(base/'reads.bam',base/'ref.fa','chr1:301-750',d/'new.g.vcf')),d,[])
for suffix in ['.idx','.tbi','.csi']:
 d=O/('sidecar'+suffix);d.mkdir();dest=d/'new.g.vcf';side=Path(str(dest)+suffix);side.write_text('keep');reject('sidecar'+suffix,cmd(base/'reads.bam',base/'ref.fa','chr1:301-750',dest),d,[side]);assert side.read_text()=='keep'
for name in ['not_directory','ancestor_loop']:
 d=O/name;d.mkdir();ancestor=d/'parent'
 if name=='not_directory':ancestor.write_text('keep')
 else:ancestor.symlink_to('parent')
 reject(name,cmd(d/'missing.bam',base/'ref.fa','chr1:301-750',ancestor/'new.g.vcf'),d,[ancestor])
 assert ('Not a directory' in guards[-1]['error'] if name=='not_directory' else 'Too many levels' in guards[-1]['error']),guards[-1]
d=O/'write_failure';d.mkdir()
def limit():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(1,1))
q=run(cmd(base/'reads.bam',base/'ref.fa','chr1:301-750',d/'new.g.vcf'),limit);assert q.returncode!=0 and not list(d.iterdir());guards.append({'case':'write_failure','error':q.stderr.strip()})
d=O/'race';d.mkdir();dest=d/'new.g.vcf';c=cmd(base/'reads.bam',base/'ref.fa','chr1:301-750',dest);ps=[subprocess.Popen(c,env={'PATH':''},stdout=subprocess.PIPE,stderr=subprocess.PIPE) for _ in range(2)]
for p in ps:p.communicate(timeout=30)
assert sum(p.returncode==0 for p in ps)==1 and set(d.iterdir())=={dest};assert rows(dest)==next(c['rows'] for c in m['comparisons'] if c['case']=='tail8' and c['mode']=='blocks');guards.append({'case':'concurrent_publication','exact_rows':True})
(O/'results.json').write_text(json.dumps({'oracle':'Frozen original 4.7.0.0 reference blocks, no new BAM/Java','runtime_PATH':'','checks':checks,'guards':guards,'not_run':['paired writes','multi-site integration','SNP in flat terminal block'],'new_combiner_admission':False},indent=2)+'\n');print('PASS',len(checks),'full gVCFs;',len(guards),'guards')
