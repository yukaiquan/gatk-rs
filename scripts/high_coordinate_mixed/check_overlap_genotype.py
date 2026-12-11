"""Independent installed Genotype on the two verified overlapping paired merge profiles."""
import argparse,json,subprocess,sys,time
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','case','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
p.add_argument('--cold-run',action='store_true');p.add_argument('--reference-case',type=Path);p.add_argument('--expect-blocker',action='store_true');a=p.parse_args();root=a.output.resolve();root.mkdir(exist_ok=False);lock=json.loads((a.case/'results.json').read_text());assert lock['complete'];r={'complete':False,'commands':{},'cases':{}};start=time.monotonic()
if a.cold_run:
 assert not a.expect_blocker and a.reference_case is not None
 for c in ('sparse-agree','conflict'):
  cmd=[sys.executable,str(Path(__file__).with_name('check_paired_combine.py')),'--fixture',str(a.fixture.resolve()),'--paired-case',str((a.case/(c+'-input')).resolve()),'--reference-case',str(a.reference_case.resolve()),'--binary',str(a.binary.resolve()),'--jar',str(a.jar.resolve()),'--output',str(root/(c+'-cold')),'--with-genotype']
  r['commands'][c]=cmd;q=subprocess.run(cmd,text=True,capture_output=True);(root/(c+'.log')).write_text(q.stdout+q.stderr)
  result=root/(c+'-cold')/'results.json';r['cases'][c]=json.loads(result.read_text()) if result.exists() else {'complete':False};r['seconds']=time.monotonic()-start;(root/'results.json').write_text(json.dumps(r,indent=2)+'\n')
  assert q.returncode==0,q.stderr
  assert r['cases'][c]['complete'] and r['cases'][c]['chain_complete'] and r['cases'][c]['genotype']['complete']
 r['complete']=True;r['seconds']=time.monotonic()-start;(root/'results.json').write_text(json.dumps(r,indent=2)+'\n');raise SystemExit(0)
for c in ('sparse-agree','conflict'):
 case=(a.case/(c+'-run')).resolve();d=json.loads((case/'results.json').read_text());assert d==lock['cases'][c]
 cmd=[sys.executable,str(Path(__file__).with_name('check_paired_genotype.py')),'--fixture',str(a.fixture.resolve()),'--case',str(case),'--binary',str(a.binary.resolve()),'--jar',str(a.jar.resolve()),'--output',str(root/c)]+(['--expect-blocker'] if a.expect_blocker else [])
 r['commands'][c]=cmd;q=subprocess.run(cmd,text=True,capture_output=True);(root/(c+'.log')).write_text(q.stdout+q.stderr);r['cases'][c]=json.loads((root/c/'results.json').read_text());r['seconds']=time.monotonic()-start;(root/'results.json').write_text(json.dumps(r,indent=2)+'\n');assert q.returncode==0,q.stderr
if not a.expect_blocker:
 r['extra_negative']={}
 for c in ('sparse-agree','conflict'):
  base=r['cases'][c]['commands']['P-R-Rust'];src=Path(base[base.index('-V')+1]);original=src.read_text()
  for label in ('unknown-source','mixed-known-source','compressed-output','csi-mode','missing-rust-mode'):
   cmd=base.copy();dest=root/c/(label+'.vcf');cmd[cmd.index('-O')+1]=str(dest)
   if label in ('unknown-source','mixed-known-source'):
    source='##source=gatk-rust-native-combine-overlapping-snp-dev-v1'
    replacement='##source=unknown' if label=='unknown-source' else source+'\n##source=gatk-rust-native-combine-paired-snp-dev-v1'
    bad=root/c/(label+'.g.vcf');bad.write_text(original.replace(source,replacement));cmd[cmd.index('-V')+1]=str(bad)
   elif label=='compressed-output':dest=Path(str(dest)+'.gz');cmd[cmd.index('-O')+1]=str(dest)
   elif label=='csi-mode':cmd+=['--rust-index-format','CSI']
   else:i=cmd.index('--rust-input-mode');del cmd[i:i+2]
   q=subprocess.run(cmd,text=True,capture_output=True,env=__import__('os').environ|{'PATH':''});r['commands'][c+'-'+label]=cmd;r['extra_negative'][c+'-'+label]={'code':q.returncode,'error':q.stderr};assert q.returncode!=0 and not dest.exists()
r['complete']=True;r['seconds']=time.monotonic()-start;(root/'results.json').write_text(json.dumps(r,indent=2)+'\n')
