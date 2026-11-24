#!/usr/bin/env python3
"""Recheck frozen oracle rows after the explicit cross-RG restriction."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--evidence',type=pathlib.Path,required=True);p.add_argument('--baseline',type=pathlib.Path,required=True);p.add_argument('--cohort',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();W=a.evidence.resolve();B=a.baseline.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);meta=json.loads((W/'results.json').read_text());EX=R/'target/debug/examples/paired_annotation_dev';ref=a.cohort.resolve()/'n3_c2/ref.fa';checks=[];guards=[]
def run(b):return subprocess.run(list(map(str,[EX,b,ref,'chr1:301-750'])),env={'PATH':''},capture_output=True,text=True,timeout=180)
for c in meta['checks']:
 case,sample=c['case'].split('/');root=W if (W/case).is_dir() else B;b=root/case/(sample+'.bam');g=root/case/(sample+'.original.g.vcf');assert hashlib.sha256(b.read_bytes()).hexdigest()==c['bam_sha256'] and hashlib.sha256(g.read_bytes()).hexdigest()==c['original_sha256'];q=run(b)
 if case=='alias-groups':
  assert q.returncode==2 and not q.stdout and 'one read group' in q.stderr;guards.append({'case':c['case'],'error':q.stderr.strip()});continue
 assert q.returncode==0 and q.stdout.splitlines()==c['original_rows'],(c['case'],q.stderr)
 checks.append({k:v for k,v in c.items() if k not in ['rust_rows','error','exit']})
for b in [*sorted((B/'negative').glob('*.bam')),W/'unexpected-mate-variant.bam']:
 q=run(b);assert q.returncode==2 and not q.stdout;guards.append({'case':b.stem,'error':q.stderr.strip()})
# Reference-only is not automatically treated as an isolated SNP.
q=run(W/'mixed-strand/H.bam');assert q.returncode==2 and not q.stdout;guards.append({'case':'reference-only','error':q.stderr.strip()})
# Unknown/output arguments cannot activate a writer; this example has no output path.
for args in [['unused.g.vcf'],['--paired']]:
 q=subprocess.run(list(map(str,[EX,B/'left-q20/Z.bam',ref,'chr1:301-750',*args])),capture_output=True,text=True);assert q.returncode==2 and not q.stdout;guards.append({'case':'extra-argument-'+args[0],'error':q.stderr.strip()})
pre=[c for c in meta['checks'] if c['case'].startswith('alias-groups/')]
result={'jar_sha256':meta['jar_sha256'],'whole_row_checks':checks,'guards':guards,'pre_guard_cross_rg_differences':pre,'original_only_downstream':meta['original_cohorts'],'rust_writer_or_joint_enabled':False};(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(len(checks),'complete row comparisons',sum(len(c['original_rows']) for c in checks),'rows',len(guards),'guards')
