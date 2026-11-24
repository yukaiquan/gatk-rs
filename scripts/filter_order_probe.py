#!/usr/bin/env python3
"""Synthetic FILTER ordering oracle: insertion, duplicates, collisions, size, process settings."""
import argparse,concurrent.futures,gzip,hashlib,itertools,json,os,pathlib,random,subprocess
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';digest=hashlib.sha256(jar.read_bytes()).hexdigest();assert digest==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def hashcode(s):
 h=0
 for i in range(0,len(s.encode('utf-16-be')),2):h=(31*h+int.from_bytes(s.encode('utf-16-be')[i:i+2],'big'))&0xffffffff
 return h^(h>>16)
def predict(tags):
 cap=16
 while cap<(len(tags)*4+2)//3:cap*=2
 unique=list(dict.fromkeys(tags));bins={}
 for t in unique:bins.setdefault(hashcode(t)&(cap-1),[]).append(t)
 if any(len(b)>8 for b in bins.values()):return None
 return ','.join(t for k in sorted(bins) for t in bins[k])
rng=random.Random(47);cases=[]
for tags in [['lowQD','highFS'],['LowQ','a','b'],['Aa','BB','x'],['AaAa','BBBB','AaBB','BBAa']]:
 for perm in itertools.permutations(tags):cases.append(list(perm))
for n in [1,8,11,12,13,16,24,48,96,128]:
 tags=['tag'+str(i) for i in range(n)]
 for _ in range(3):rng.shuffle(tags);cases.append(tags.copy())
for _ in range(60):cases.append([rng.choice(['a','b','LowQ','lowQD','highFS','Aa','BB']) for _ in range(rng.randrange(1,30))])
# Deliberate same-hash tree-bin inputs are diagnostic, not used to silently guess.
collisions=[''.join(x) for x in itertools.product(['Aa','BB'],repeat=4)]
for n in [8,9,12,16]:cases.append(collisions[:n]);cases.append(list(reversed(collisions[:n])))
labels=sorted({t for c in cases for t in c})
def fixture(reverse):return '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000>\n'+''.join(f'##FILTER=<ID={t},Description="synthetic">\n' for t in (labels[::-1] if reverse else labels))+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'+''.join(f'chr1\t{i+1}\t.\tA\tC\t30\t'+ ';'.join(c)+'\t.\n' for i,c in enumerate(cases))
base=['java','-XX:-UsePerfData','-Xmx256m','-jar',str(jar)]
for rev in [False,True]:
 f=O/('reverse' if rev else 'forward');f.with_suffix('.vcf').write_text(fixture(rev));f.with_suffix('.vcf.gz').write_bytes(bgzf(fixture(rev).encode(),97));q=subprocess.run(base+['IndexFeatureFile','-I',str(f.with_suffix('.vcf.gz'))],capture_output=True);assert q.returncode==0
jobs=[(r,m,repeat) for r in ['forward','reverse'] for m in ['vcf','vcf.gz'] for repeat in range(2)]
def run(job):
 r,m,i=job;out=O/f'{r}.{m}.{i}.tsv';env=os.environ.copy();env.update(LANG='C' if i==0 else 'C.UTF-8',TZ='UTC' if i==0 else 'Asia/Shanghai');opts=['-XX:ActiveProcessorCount='+str(i+1),'-Duser.language='+('en' if i==0 else 'tr')]
 q=subprocess.run(['java',*opts,*base[1:],'VariantsToTable','-V',str(O/(r+'.'+m)),'-O',str(out),'-F','POS','-F','FILTER','--show-filtered'],env=env,capture_output=True,text=True);assert q.returncode==0,q.stderr
 return out.read_text()
with concurrent.futures.ThreadPoolExecutor(3) as pool:outputs=list(pool.map(run,jobs))
assert len(set(outputs))==1,'process/header/encoding instability'
actual=[l.split('\t')[1] for l in outputs[0].splitlines()[1:]]
rows=[{'input':c,'actual':v,'prediction':predict(c)} for c,v in zip(cases,actual)]
bad=[x for x in rows if x['prediction'] is not None and x['actual']!=x['prediction']]
assert not bad, bad[:2]
report={'java_version':subprocess.run(['java','-version'],capture_output=True,text=True).stderr,'jar_sha256':digest,'processes':len(jobs),'rows':rows,'linked_bin_mismatches':bad,'same_outputs_across_runs':True};(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('rows',len(rows),'mismatch',len(bad));print(json.dumps(bad[:4]))

# Exercise the actual Rust CLI on each linked-bin case and each rejected collision case.
E=R/'target/debug/gatk-rust';checks=[]
for i,row in enumerate(rows):
 f=O/'single.vcf';f.write_text(fixture(False).split('#CHROM')[0]+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1\t.\tA\tC\t30\t'+';'.join(row['input'])+'\t.\n');out=O/'single.tsv';out.unlink(missing_ok=True)
 q=subprocess.run([str(E),'VariantsToTable','-V',str(f),'-O',str(out),'-F','FILTER','--show-filtered'],env={'PATH':''},capture_output=True,text=True)
 if row['prediction'] is None:
  assert q.returncode!=0 and not out.exists()
  out.write_text('previous');q=subprocess.run([str(E),'VariantsToTable','-V',str(f),'-O',str(out),'-F','FILTER','--show-filtered'],env={'PATH':''},capture_output=True,text=True);assert q.returncode!=0 and out.read_text()=='previous'
 else:
  assert q.returncode==0,q.stderr;assert out.read_text()=='FILTER\n'+row['actual']+'\n'
 checks.append({'case':i,'matched':row['prediction'] is not None,'explicit_reject':row['prediction'] is None})
report['rust_checks']=checks;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS actual Rust',len(checks))

# Reject late collision rows atomically; unrelated table fields can still be exported.
f=O/'single.vcf';header=fixture(False).split('#CHROM')[0]+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
f.write_text(header+'chr1\t1\t.\tA\tC\t30\tlowQD;highFS\t.\nchr1\t2\t.\tA\tC\t30\t'+';'.join(collisions[:9])+'\t.\n')
for existing in [False,True]:
 out=O/('late-'+str(existing)+'.tsv')
 if existing:out.write_text('previous')
 q=subprocess.run([str(E),'VariantsToTable','-V',str(f),'-O',str(out),'-F','FILTER','--show-filtered'],env={'PATH':''},capture_output=True,text=True)
 assert q.returncode!=0 and (out.read_text()=='previous' if existing else not out.exists())
out=O/'positions.tsv';q=subprocess.run([str(E),'VariantsToTable','-V',str(f),'-O',str(out),'-F','POS','--show-filtered'],env={'PATH':''},capture_output=True,text=True);assert q.returncode==0,q.stderr
report['late_collision_preservation']=True;report['unrelated_fields_not_rejected']=True;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n')
