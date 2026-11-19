#!/usr/bin/env python3
"""One-setting-at-a-time full-command checks for the measured repeat-context right-boundary PL residual."""
import hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];report=json.loads((R/'docs/pcr-caller-e2e-results.json').read_text());assert hashlib.sha256((R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar').read_bytes()).hexdigest()==report['gatk_jar_sha256']
p=next(p for p in report['profiles'] if p['case']=='right_boundary')
for name,digest in p['input_hashes'].items():assert hashlib.sha256((R/name).read_bytes()).hexdigest()==digest
base=next(c for c in p['comparisons'] if c['mode']=='default')['command']
def pl(path):
 result={}
 for l in path.read_text().splitlines():
  if not l.startswith('#'):
   f=l.split('\t');result[':'.join([f[0],f[1],f[3],f[4]])]=dict(zip(f[8].split(':'),f[9].split(':')))['PL']
 return result
rows=[]
for name,args in [('exact_only',['--pair-hmm-implementation','EXACT']),('no_pcr_only',['--pcr-indel-model','NONE']),('k15_only',['--kmer-size','15']),('java_sw_only',['--smith-waterman','JAVA'])]:
 cmd=base.copy();out=pathlib.Path(cmd[cmd.index('-O')+1]).with_name('ablation-'+name+'.vcf');cmd[cmd.index('-O')+1]=str(out);cmd+=args
 proc=subprocess.run(cmd,cwd=R,text=True,capture_output=True,timeout=240);(R/out.with_suffix('.log')).write_text(proc.stdout+proc.stderr);assert proc.returncode==0,proc.stderr
 rows.append({'setting':name,'command':cmd,'PL':pl(R/out)})
folder=R/'tests/work/pcr-caller-e2e/right_boundary';result={'stage':87,'default_PL':pl(folder/'gatk-default.vcf'),'controlled_PL':pl(folder/'gatk-controlled_conservative.vcf'),'rust_NONE_PL':pl(folder/'rust-NONE.vcf'),'rust_CONSERVATIVE_PL':pl(folder/'rust-CONSERVATIVE.vcf'),'ablations':rows,'scope':'single synthetic right-boundary repeat fixture; changing one original command setting does not prove general upstream equivalence'}
(R/'docs/pcr-boundary-ablation-results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
