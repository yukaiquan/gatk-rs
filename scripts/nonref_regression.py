#!/usr/bin/env python3
"""Final binary checks and unchanged ordinary/reference-only entry regressions."""
import argparse,pathlib,subprocess,json,hashlib
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--reference-fixtures',required=True,type=pathlib.Path);p.add_argument('--reference-baseline',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);p.add_argument('--boundary-fixtures',type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);F=a.prepared.resolve();d=json.loads((F/'results.json').read_text())
EX=R/'target/debug/examples/nonref_likelihoods_probe';CALL=R/'target/debug/examples/bounded_caller_dev';REF=R/'target/debug/examples/reference_only_bam_dev';checks=[];guards=[]
def run(cmd,data=None):return subprocess.run(list(map(str,cmd)),input=data,text=True,capture_output=True,env={'PATH':''},timeout=180)
def ok(cmd,data=None):
 r=run(cmd,data);assert r.returncode==0,r.stderr;return r.stdout
def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.rglob('*') if p.is_file()}
def reject(name,cmd,data=None):
 before=snapshot();r=run(cmd,data);assert r.returncode==2 and not r.stdout and snapshot()==before;(guards.append({'case':name,'error':r.stderr.strip()}))
for c in d['native']:
 f=F/c['case'];lines=ok([EX,f/'reads.bam',f/'ref.fa','chr1:301-750']).splitlines();assert lines[0].split('\t')==['SITE',*c['site']];r=lines[1].split('\t');assert r[0]==c['matrix'] and r[1]==c['nonref']
 output=O/(c['case']+'.vcf');args=[CALL,'--bam',f/'reads.bam','--reference',f/'ref.fa','--interval','chr1:301-750','--access','scan','--output',output];ok(args)
 row=next(l.split('\t') for l in output.read_text().splitlines() if not l.startswith('#'));v=dict(zip(row[8].split(':'),row[9].split(':')));want=c['compared_fields'];assert [row[1],row[3],row[4]]==c['site'];assert row[5]==row[7]=='.';assert v['GT']==want['GT'] and v['GQ']==want['GQ'] and v['PL']==','.join(want['PL'].split(',')[:3]) and v['AD']==','.join(want['AD'].split(',')[:2])
 reject(c['case']+'existing',args);reject(c['case']+'gvcf',args[:-1]+[O/(c['case']+'.g.vcf')]);reject(c['case']+'reference-only',[REF,'blocks',f/'reads.bam',f/'ref.fa','chr1',301,750,O/(c['case']+'ref.vcf')]);checks.append({'case':c['case'],'ordinary_fields_unchanged':True,'diagnostic_unchanged':True})
refmeta=json.loads((a.reference_fixtures/'results.json').read_text());reference=[]
for c in refmeta['cases']:
 f=a.reference_fixtures.resolve()/c['case']
 for mode in ['bp','blocks']:
  dest=O/(c['case']+mode+'.vcf');ok([REF,mode,f/'reads.bam',f/'ref.fa','chr1',*c['interval'],dest]);assert dest.read_bytes()==(a.reference_baseline/c['case']/(mode+'.vcf')).read_bytes();reference.append({'case':c['case'],'mode':mode,'byte_identical':True})
inputs='\n'.join(c['input'] for c in d['component'])+'\n';actual=ok([EX],inputs).splitlines();assert len(actual)==len(d['component'])
for r,c in zip(actual,d['component']):
 fields=r.split('\t');j=c['original'].split('\t');assert list(map(float,fields[1].split(',')))==list(map(float,j[0].split(','))) and fields[2:]==j[1:]
for name,data in [('range','-10001;0\n'),('late-invalid','0,-4;-4,0\nnan;0\n'),('rows','0;0;0\n'),('matrix_budget','0;0\n'*1025)]:reject(name,[EX],data)
boundary=[]
if a.boundary_fixtures:
 f=a.boundary_fixtures.resolve()
 for sample in ['A','B']:
  r=ok([EX,f/(sample+'.bam'),f/'ref.fa','chr1:301-750']).splitlines();row=next(l.split('\t') for l in (f/(sample+'.g.vcf')).read_text().splitlines() if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');v=dict(zip(row[8].split(':'),row[9].split(':')))
  assert r[0].split('\t')==['SITE',row[1],row[3],row[4].split(',')[0]] and r[1].split('\t')[2:]==[v[k] for k in ['PL','GT','GQ','AD','DP']]
  boundary.append({'sample':sample,'original_row':'\t'.join(row),'rust':r,'hashes':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [f/(sample+'.bam'),f/(sample+'.g.vcf'),f/'ref.fa']}})
(O/'results.json').write_text(json.dumps({'same_input_boundary':boundary,'ordinary':checks,'reference_only':reference,'components':len(actual),'guards':guards},indent=2)+'\n');print('PASS',len(checks),'ordinary',len(reference),'reference',len(actual),'components',len(guards),'guards')
