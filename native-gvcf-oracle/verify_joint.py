#!/usr/bin/env python3
"""Unmodified producer files -> Rust merge + joint; Java is an independent oracle only."""
import argparse, hashlib, json, os, pathlib, random, subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args()
P=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
manifest=json.loads((P/'prepared.json').read_text());EX=R/'target/debug/examples/native_joint_dev';MERGE=R/'target/debug/examples/native_combine_gvcfs_dev'
def run(cmd,env=None,stdin=None):return subprocess.run(list(map(str,cmd)),env=env,input=stdin,capture_output=True,text=True,timeout=120)
def ok(cmd,env=None,stdin=None):
 r=run(cmd,env,stdin);assert r.returncode==0,(cmd,r.stderr[-4000:]);return r.stdout

def rows(path):return [l for l in path.read_text().splitlines() if not l.startswith('#')]
def parse(row):
 f=row.split('\t');return dict(base=f[:7],info=dict(x.split('=',1) for x in f[7].split(';')),format=f[8],samples=[dict(zip(f[8].split(':'),s.split(':'))) for s in f[9:]])
omitted=[];reports=[]
for label in ['forward','mixed','balanced','flipped_all','flipped_reference']:
 d=P/label
 for n,h in manifest[label]['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h,(label,n)
 dest=O/(label+'.vcf');middle=O/(label+'.g.vcf')
 ok([MERGE,d/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',middle],{'PATH':''})
 ok([EX,d/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',dest],{'PATH':''})
 rev=O/(label+'-reverse.vcf');ok([EX,d/'ref.fa',d/'B.g.vcf',d/'A.g.vcf',rev],{'PATH':''});assert dest.read_bytes()==rev.read_bytes()
 actual=list(map(parse,rows(dest)));expected=list(map(parse,rows(d/'original.vcf')));assert len(actual)==len(expected)==1
 x,y=actual[0],expected[0]
 assert rows(dest)==rows(d/'original.vcf'),label
 assert x['base']==y['base'] and x['format']==y['format'] and x['samples']==y['samples'],(label,x,y)
 assert sorted(x['info'])==['AC','AF','AN','BaseQRankSum','DP','ExcessHet','FS','MLEAC','MLEAF','MQ','MQRankSum','QD','ReadPosRankSum','SOR']
 assert x['info']=={k:y['info'][k] for k in x['info']},(label,x,y)
 assert sorted(set(y['info'])-set(x['info']))==omitted
 m=next(parse(l) for l in rows(middle) if l.split('\t')[4]!='<NON_REF>')
 assert m['samples'][0]['SB']==manifest[label]['producer_sb'] and 'SB' not in m['samples'][1]
 ok([R/'upstream/csi-oracle-venv/bin/python','-c','import pysam,sys;v=pysam.VariantFile(sys.argv[1]);assert list(v.header.samples)==["A","B"];assert len(list(v))==1',dest])
 reports.append(dict(case=label,input_hashes=manifest[label]['hashes'],merged_sb=m['samples'][0]['SB'],compared=x,omitted_original_info={k:y['info'][k] for k in omitted},empty_runtime_path=True,reverse_order_exact=True))
# Diagnostic PL boundary copies: separate from the five unmodified producer cases.
cap_reports=[]
for pl in [98,99,100]:
 d=P/'forward';case=O/f'cap-{pl}';case.mkdir();source=(d/'A.g.vcf').read_text()
 source=source.replace('465,0,465,501,501,1002',f'{pl},0,{pl},501,501,1002').replace(':24:99:',f':24:{min(pl,99)}:')
 inp=case/'A.g.vcf';inp.write_text(source);gold_middle=case/'gold.g.vcf';gold=case/'gold.vcf';actual=case/'rust.vcf'
 for tool,extra in [('CombineGVCFs',['-V',inp,'-V',d/'B.g.vcf','-O',gold_middle]),('GenotypeGVCFs',['-V',gold_middle,'-O',gold])]:
  ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*extra])
 ok([EX,d/'ref.fa',inp,d/'B.g.vcf',actual],{'PATH':''})
 x=list(map(parse,rows(actual)));y=list(map(parse,rows(gold)));assert len(x)==len(y)==1
 assert x[0]['base']==y[0]['base'] and x[0]['samples']==y[0]['samples'] and x[0]['info']=={k:y[0]['info'][k] for k in x[0]['info']},(pl,x,y)
 cap_reports.append(dict(second_retained_PL=pl,compared=x[0],modified_diagnostic_input=True))
# Negative inputs are copies, never edits to the pinned producer files.
d=P/'mixed';source=(d/'A.g.vcf').read_text();sb=manifest['mixed']['producer_sb']
negative={
 'missing_sb':source.replace(':PL:SB',':PL').replace(':'+sb,''),
 'inconsistent_sb':source.replace(':'+sb,':10,3,2,10'),
 'extra_annotation':source.replace('BaseQRankSum=','Unknown=1;BaseQRankSum='),
 'wrong_gq':source.replace(':24:99:',':24:98:'),
 'phasing':source.replace('0/1:','0|1:'),
 'corrupt':'not a vcf\n',
 'low_confidence':source.replace('465,0,465,501,501,1002','1,0,1,501,501,1002').replace(':24:99:',':24:1:'),
}
refusals=[]
def refuse(inputs,dest):
 before=set(O.rglob('*'));r=run([EX,d/'ref.fa',*inputs,dest],{'PATH':''});assert r.returncode==2 and not r.stdout and set(O.rglob('*'))==before,(dest,r);refusals.append(dict(name=dest.name,error=r.stderr.strip()))
for label,text in negative.items():
 path=O/(label+'.g.vcf');path.write_text(text);refuse([path,d/'B.g.vcf'],O/(label+'.vcf'))
# SNP-position reference-block depth semantics are deliberately still restricted.
for label,change in [('dp_min_mismatch',lambda v:[v[0],'25',*v[2:]]),('zero_depth',lambda v:['0/0','0','0','0','0,0,0']),('positive_flat',lambda v:['0/0',v[1],'0',v[3],'0,0,0'])]:
 lines=(d/'B.g.vcf').read_text().splitlines();changed=False
 for i,l in enumerate(lines):
  if l.startswith('#'):continue
  f=l.split('\t');end=int(dict(x.split('=',1) for x in f[7].split(';')).get('END',f[1])) if f[7]!='.' else int(f[1])
  if int(f[1])<=451<=end:
   assert f[8]=='GT:DP:GQ:MIN_DP:PL';f[9]=':'.join(change(f[9].split(':')));lines[i]='\t'.join(f);changed=True
 assert changed;path=O/(label+'.g.vcf');path.write_text('\n'.join(lines)+'\n');refuse([d/'A.g.vcf',path],O/(label+'.vcf'))
inputs=[d/'A.g.vcf',d/'B.g.vcf']
existing=O/'existing.vcf';existing.write_bytes(b'keep');refuse(inputs,existing);assert existing.read_bytes()==b'keep'
link=O/'link.vcf';link.symlink_to(O/'absent');refuse(inputs,link);assert link.is_symlink()
dirpath=O/'directory.vcf';dirpath.mkdir();refuse(inputs,dirpath)
for name in ['bad.vcf.gz','bad.g.vcf','bad.gvcf','bad.g.vcf.gz','bad.txt','.vcf','missing/out.vcf']:refuse(inputs,O/name)
for suffix in ['.idx','.tbi','.csi']:
 dest=O/('sidecar'+suffix+'.vcf');side=pathlib.Path(str(dest)+suffix);side.symlink_to(O/'absent-index');refuse(inputs,dest)
# Independent pinned Java math oracle: compare formatted FS/SOR, not assumed constants.
java=O/'StrandProbe.java';java.write_text('''import java.util.*;
import org.broadinstitute.hellbender.tools.walkers.annotator.FisherStrand;
import org.broadinstitute.hellbender.tools.walkers.annotator.StrandOddsRatio;
class StrandProbe { public static void main(String[] args) { Locale.setDefault(Locale.US); Scanner s=new Scanner(System.in); while(s.hasNextInt()) { int[][] t={{s.nextInt(),s.nextInt()},{s.nextInt(),s.nextInt()}}; System.out.println(FisherStrand.makeValueObjectForAnnotation(t)+"\\t"+StrandOddsRatio.formattedValue(StrandOddsRatio.calculateSOR(t))); } } }
''')
rs=O/'strand_probe.rs';rs.write_text('#[path='+json.dumps(str(R/'native-gvcf-oracle/strand_annotations.rs'))+'] mod strands;\nuse std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let v:Vec<u32>=l.unwrap().split_whitespace().map(|x|x.parse().unwrap()).collect();let (f,s)=strands::annotations(v.try_into().unwrap()).unwrap();println!("{f}\\t{s}");}}\n')
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,java])
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'strand_probe'],env)
tables=[]
for total in range(3,13):
 for aa in range(total+1):
  for bb in range(total-aa+1):
   for cc in range(total-aa-bb+1):tables.append([aa,bb,cc,total-aa-bb-cc])
rng=random.Random(20261123)
for total in [24,60,199,200]:
 for _ in range(100):
  cuts=sorted([0,total]+[rng.randrange(total+1) for _ in range(3)]);tables.append([cuts[i+1]-cuts[i] for i in range(4)])
stdin=''.join(' '.join(map(str,t))+'\n' for t in tables)
gold=ok(['java','-XX:-UsePerfData','-cp',str(O)+os.pathsep+str(J),'StrandProbe'],stdin=stdin).splitlines();rust=ok([O/'strand_probe'],{'PATH':''},stdin).splitlines()
assert len(gold)==len(rust)==len(tables)
for t,g,r in zip(tables,gold,rust):assert g==r,(t,g,r)
for label in manifest:
 for n,h in manifest[label]['hashes'].items():assert hashlib.sha256((P/label/n).read_bytes()).hexdigest()==h
report=dict(jar_sha256=PIN,cases=reports,capped_gq_boundaries=cap_reports,refusals=refusals,strand_component_tables=len(tables),comparison='Exact VCF base columns, all output sample fields, AC/AN/DP/FS/SOR/MQ/QD/MLEAC/MLEAF; no INFO omitted in these fixtures; exact data-row parity')
(O/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
print(f'{len(reports)} pure Rust pipelines; {len(refusals)} refusals; {len(tables)} exact formatted FS/SOR oracle tables')
