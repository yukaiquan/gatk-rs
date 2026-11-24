#!/usr/bin/env python3
"""Untouched native two-site high-QD producers through actual independent Rust command."""
import pathlib,subprocess,json,hashlib,argparse
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);F=a.prepared.resolve()
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_highqd_joint_dev';OLD=R/'target/debug/examples/native_joint_dev';MERGE=R/'target/debug/examples/native_combine_gvcfs_dev';reports=[];refusals=[]
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),env=env,capture_output=True,text=True,timeout=120)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
def snapshot(d):return {str(p):p.read_bytes() for p in d.rglob('*') if p.is_file()}
manifest=json.loads((F/'prepared.json').read_text())
for name,c in manifest.items():
 assert not c['balanced_control'];d=F/name;out=O/name;out.mkdir()
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 # Independently check synthetic BAM bytes really carry the declared MAPQ/BQ/allele coverage.
 bam_check=ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,sys,json;out={};\nfor fn in sys.argv[1:]:\n b=pysam.AlignmentFile(fn);rs=list(b);out[fn]=[{'pos':p,'counts':{x:sum(r.query_sequence[p-1-r.reference_start]==x for r in rs if r.reference_start<=p-1<r.reference_end) for x in 'ACGT'},'mapq':sorted(set(r.mapping_quality for r in rs if r.reference_start<=p-1<r.reference_end)),'bq':sorted(set(r.query_qualities[p-1-r.reference_start] for r in rs if r.reference_start<=p-1<r.reference_end))} for p in [451,701]]\nprint(json.dumps(out))",d/'A.bam',d/'B.bam'])
 for sample,sites in json.loads(bam_check).items():
  for k,site in enumerate(sites):
   high=name=='high_pair' or k==1;assert site['counts']['T']==(2 if high else 12) and site['counts']['A']==(22 if high else 12);assert site['mapq']==[80 if high else 40] and site['bq']==[80 if high else 40]
 results=[]
 for order in ['AB','BA']:
  m=out/(order+'.original.g.vcf');gold=out/(order+'.original.vcf');rm=out/(order+'.rust.g.vcf');actual=out/(order+'.rust.vcf')
  java('CombineGVCFs',d,'-V',d/(order[0]+'.g.vcf'),'-V',d/(order[1]+'.g.vcf'),'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',gold)
  ok([MERGE,d/'ref.fa',d/(order[0]+'.g.vcf'),d/(order[1]+'.g.vcf'),rm],{'PATH':''});assert rows(rm)==rows(m)
  ok([EX,d/'ref.fa',d/(order[0]+'.g.vcf'),d/(order[1]+'.g.vcf'),actual],{'PATH':''});assert rows(actual)==rows(gold)==rows(d/'original.vcf'),(name,order,rows(actual),rows(gold))
  java('GenotypeGVCFs',d,'-V',rm,'-O',out/(order+'.java-on-rust.vcf'));assert rows(out/(order+'.java-on-rust.vcf'))==rows(gold)
  ok([R/'upstream/csi-oracle-venv/bin/python','-c','import pysam,sys;v=pysam.VariantFile(sys.argv[1]);assert list(v.header.samples)==["A","B"];assert len(list(v))==2',actual])
  before=snapshot(out);r=run([EX,d/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',actual],{'PATH':''});assert r.returncode==2 and snapshot(out)==before
  before=snapshot(out);r=run([OLD,d/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',out/(order+'.old.vcf')],{'PATH':''});assert r.returncode==2 and 'QD >=35' in r.stderr and snapshot(out)==before
  final=rows(actual);qds=[dict(t.split('=',1) for t in l.split('\t')[7].split(';'))['QD'] for l in final];assert qds==(['25.36','28.73'] if name=='high_pair' else ['19.18','25.36'])
  results.append(dict(order=order,intermediate_rows=rows(rm),final_rows=final))
 assert (out/'AB.rust.vcf').read_bytes()==(out/'BA.rust.vcf').read_bytes()
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,hashes=c['hashes'],bam_observed=json.loads(bam_check),results=results));print(name,'full rows exact',flush=True)
base=F/'high_pair';bad=O/'bad-inputs';bad.mkdir()
for name in ['late-depth','late-corruption','unknown-info','phased','zero-depth']:
 lines=[]
 for l in (base/'A.g.vcf').read_text().splitlines():
  if not l.startswith('#') and l.split('\t')[1]=='701':
   f=l.split('\t');v=f[9].split(':');i=dict(t.split('=',1) for t in f[7].split(';'))
   if name=='late-depth':v[1]='100,101,0';v[2]='201';v[5]='100,0,101,0';i['DP']='201';i['RAW_MQandDP']='723600,201'
   if name=='unknown-info':i['Unknown']='1'
   if name=='phased':v[0]='0|1'
   if name=='zero-depth':v[1]='0,0,0';v[2]='0';v[5]='0,0,0,0';i['DP']='0';i['RAW_MQandDP']='0,0'
   f[9]=':'.join(v);f[7]=';'.join(k+'='+val for k,val in i.items());l='\t'.join(f)
  lines.append(l)
 if name=='late-corruption':lines+=['chr1\tbroken']
 path=bad/(name+'.g.vcf');path.write_text('\n'.join(lines)+'\n');before=snapshot(O);r=run([EX,base/'ref.fa',path,base/'B.g.vcf',O/(name+'.vcf')],{'PATH':''});assert r.returncode==2 and snapshot(O)==before;refusals.append(dict(case=name,error=r.stderr.strip()))
for name,d in [('one-site',R/'tests/work/two-contributors/both_forward'),('single-contributor',R/'tests/work/multi-snp/mixed_sites')]:
 before=snapshot(O);r=run([EX,d/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',O/(name+'.vcf')],{'PATH':''});assert r.returncode==2 and snapshot(O)==before;refusals.append(dict(case=name,error=r.stderr.strip()))
for suffix in ['.g.vcf','.vcf.gz','.gvcf','']:
 before=snapshot(O);r=run([EX,base/'ref.fa',base/'A.g.vcf',base/'B.g.vcf',O/('format'+suffix)],{'PATH':''});assert r.returncode==2 and snapshot(O)==before;refusals.append(dict(case='format'+suffix,error=r.stderr.strip()))
for suffix in ['.idx','.tbi','.csi']:
 dest=O/('side'+suffix+'.vcf');path=pathlib.Path(str(dest)+suffix);path.write_text('keep');before=snapshot(O);r=run([EX,base/'ref.fa',base/'A.g.vcf',base/'B.g.vcf',dest],{'PATH':''});assert r.returncode==2 and snapshot(O)==before;refusals.append(dict(case=suffix,error=r.stderr.strip()))
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,native_manifest=manifest,cases=reports,refusals=refusals,scope='untouched native sources; all intermediate and final data rows; isolated bounded two-site high-QD entry'),indent=2)+'\n');print('4 native whole-command comparisons;',len(refusals),'refusals; legacy high-QD guard intact')
