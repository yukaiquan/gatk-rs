#!/usr/bin/env python3
"""Replay approved saved unpaired SNP fixtures only; no BAM generation or Java."""
import argparse,hashlib,json,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',required=True,type=Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
m=json.loads((R/'docs/isolated-snp-gvcf-results.json').read_text());checks=[];guards=[]
def run(cmd):return subprocess.run(list(map(str,cmd)),env={'PATH':''},cwd='/tmp',capture_output=True,text=True,timeout=60)
for c in m['native']:
 paths=list(c['input_hashes']);bam=next(p for p in paths if p.endswith('.bam'));ref=next(p for p in paths if p.endswith('.fa'))
 for p,h in c['input_hashes'].items():assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h
 rows=c['original_gvcf_rows'];first=rows[0].split('\t');last=rows[-1].split('\t');end=last[7].split('END=')[1].split(';')[0];interval=f'{first[0]}:{first[1]}-{end}'
 dest=O/(c['case']+'.g.vcf');cmd=list(map(str,[R/'target/debug/gatkrs','HaplotypeCaller','--rust-experimental','true','-R',ref,'-I',bam,'-L',interval,'-ERC','GVCF','-O',dest,'--create-output-variant-index','false']))
 q=run(cmd);assert q.returncode==0,(c['case'],q.stderr)
 assert [x for x in dest.read_text().splitlines() if not x.startswith('#')]==rows,c['case']
 before=dest.read_bytes();q=run(cmd);assert q.returncode!=0 and dest.read_bytes()==before
 checks.append({'case':c['case'],'rows':len(rows),'command':cmd,'input_hashes':c['input_hashes'],'exact':True,'preserve_existing':True})
base=checks[0]['command'].copy()
for name,key,value in [('ordinary_vcf','-ERC','NONE'),('bad_interval','-L','chr1:0-20'),('wide_interval','-L','chr1:1-2001'),('multiple_intervals','-L','chr1:1-10,chr1:20-30'),('missing_bam','-I',str(O/'missing.bam')),('wrong_suffix','-O',str(O/'ordinary.vcf')),('index_enabled','--create-output-variant-index','true'),('not_opted_in','--rust-experimental','false')]:
 cmd=base.copy();cmd[cmd.index('-O')+1]=str(O/'rejected.g.vcf');cmd[cmd.index(key)+1]=value
 before=set(O.iterdir());q=run(cmd);assert q.returncode!=0 and set(O.iterdir())==before,(name,q.stderr);guards.append(name)
for name,extra in [('unknown',['--unknown','true']),('ploidy',['--sample-ploidy','4']),('repeat_interval',['-L','chr1:301-750'])]:
 cmd=base.copy();cmd[cmd.index('-O')+1]=str(O/'rejected.g.vcf');before=set(O.iterdir());q=run(cmd+extra);assert q.returncode!=0 and set(O.iterdir())==before;guards.append(name)
for suffix in ['.idx','.tbi','.csi']:
 dest=O/'blocked.g.vcf';side=Path(str(dest)+suffix);side.write_text('existing');cmd=base.copy();cmd[cmd.index('-O')+1]=str(dest);q=run(cmd);assert q.returncode!=0 and not dest.exists() and side.read_text()=='existing';side.unlink();guards.append('sidecar'+suffix)
result={'oracle':'Frozen GATK 4.7.0.0 whole data rows, no new BAM/Java','runtime_PATH':'','checks':checks,'guards':guards,'not_run':['paired BAM writes','multi-site integration','SNP inside flat terminal block']}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(checks),'complete gVCFs;',len(guards),'guards')
