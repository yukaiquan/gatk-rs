#!/usr/bin/env python3
"""Independent synthetic reference-validation CLI differential."""
import argparse, concurrent.futures, hashlib, json, pathlib, subprocess
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--oracle-only',action='store_true');p.add_argument('--reuse',type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];E=R/'target/debug/gatk-rust';java=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J)]
seqs=[('chr1','ACGTACGTNNACGTACGTAC'),('chr2','TTGGCCAATT')]
def ref(d):
 data=b'';fai=[];dic=['@HD\tVN:1.6']
 for name,s in seqs:
  data+=('>'+name+'\n').encode();fai.append(f'{name}\t{len(s)}\t{len(data)}\t5\t6');data+=''.join(s[i:i+5]+'\n' for i in range(0,len(s),5)).encode();dic.append(f'@SQ\tSN:{name}\tLN:{len(s)}')
 path=d/'ref.fa';path.write_bytes(data);(d/'ref.fa.fai').write_text('\n'.join(fai)+'\n');(d/'ref.dict').write_text('\n'.join(dic)+'\n');return path
header='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=20>\n##contig=<ID=chr2,length=10>\n##FILTER=<ID=LowQ,Description="low">\n##INFO=<ID=AC,Number=A,Type=Integer,Description="count">\n##INFO=<ID=AN,Number=1,Type=Integer,Description="count">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n'
def row(pos=1,r='A',alt='C',chrom='chr1',info='AC=1;AN=2',filt='PASS'):return f'{chrom}\t{pos}\t.\t{r}\t{alt}\t30\t{filt}\t{info}\tGT\t0/1\n'
cases=[('default',row(),[],''),('explicit-ids',row(),['-Xtype','IDS'],''),('mismatch',row(r='T'),[],''),('multibase',row(4,'TAC','T'),[],''),('multibase-mismatch',row(4,'TAG','T'),[],''),('last-base',row(20,'C','A'),[],''),('first-second-contig',row()+row(1,'T','A','chr2'),[],''),('last-second-contig',row(10,'T','A','chr2'),[],''),('past-end',row(20,'CA','C'),[],''),('pos-past-end',row(21),[],''),('unknown-contig',row(chrom='other'),[],''),('mismatched-dictionary',row(),[],'dict-length'),('reordered-contigs',row(),[],'reordered'),('no-contig-header',row(),[],'no-contig'),('n-match',row(9,'N','A'),[],''),('n-mismatch',row(9,'A','T'),[],''),('lower-fasta',row(),[],'lower'),('ambiguity-fasta',row(1,'N','A'),[],'ambiguity'),('missing-counts',row(info='.'),[],''),('bad-count',row(info='AC=2;AN=2'),[],''),('filtered-ref',row(r='T',filt='LowQ'),['--do-not-validate-filtered-records'],''),('excluded-ref',row(r='T'),['-Xtype','REF'],''),('ref-only-validation',row(info='AC=9;AN=9'),['-Xtype','ALLELES','-Xtype','CHR_COUNTS'],''),('late-mismatch',row()+row(2,'A','T'),[],''),('missing-fasta',row(),[],'missing-fa'),('missing-fai',row(),[],'missing-fai'),('missing-dict',row(),[],'missing-dict'),('excluded-missing-fasta',row(),['-Xtype','REF'],'missing-fa'),('no-reference-default',row(),[],'no-R'),('no-reference-excluded',row(),['-Xtype','REF','-Xtype','IDS'],'no-R'),('bgzf-valid',row(),[],'bgzf'),('bgzf-ref-mismatch',row(r='T'),[],'bgzf')]
cases += [('excluded-past-end',row(20,'CA','C'),['-Xtype','REF'],''),('filtered-past-end',row(20,'CA','C',filt='LowQ'),['--do-not-validate-filtered-records'],''),('fasta-dict-disagree',row(),[],'sidecar-length'),('fai-offset',row(),[],'offset'),('header-only', '',[],''),('all-excluded',row(),['-Xtype','REF','-Xtype','IDS','-Xtype','ALLELES','-Xtype','CHR_COUNTS'],'')]
prior=json.loads((a.reuse/'results.json').read_text()) if a.reuse else None
def run(c):
 name,body,opts,change=c;d=O/name;d.mkdir();reference=ref(d);h=header
 if change=='dict-length':h=h.replace('ID=chr1,length=20','ID=chr1,length=19')
 if change=='reordered':h=h.replace('##contig=<ID=chr1,length=20>\n##contig=<ID=chr2,length=10>','##contig=<ID=chr2,length=10>\n##contig=<ID=chr1,length=20>')
 if change=='no-contig':h='\n'.join(l for l in h.split('\n') if not l.startswith('##contig'))
 if change=='lower':reference.write_bytes(reference.read_bytes().lower())
 if change=='ambiguity':reference.write_bytes(reference.read_bytes().replace(b'ACGTA',b'RCGTA',1))
 if change=='sidecar-length':
  f=d/'ref.dict';f.write_text(f.read_text().replace('LN:20','LN:19'))
 if change=='offset':
  f=d/'ref.fa.fai';f.write_text(f.read_text().replace('20\t6','20\t7'))
 if change=='missing-fa':reference.unlink()
 if change=='missing-fai':(d/'ref.fa.fai').unlink()
 if change=='missing-dict':(d/'ref.dict').unlink()
 v=d/'input.vcf';v.write_text(h+body)
 if change=='bgzf':
  v=d/'input.vcf.gz';v.write_bytes(bgzf((h+body).encode(),71));q=subprocess.run([str(E),'IndexFeatureFile','-I',str(v)],capture_output=True,text=True);assert q.returncode==0,q.stderr
 cmd=['ValidateVariants','-V',str(v)]+([] if change=='no-R' else ['-R',str(reference)])+opts
 def snapshot():return {f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in d.iterdir() if f.is_file()}
 before=snapshot()
 if prior and any(x['case']==name for x in prior['cases']):
  old=next(x for x in prior['cases'] if x['case']==name);assert old['input_hashes']==before;j=old['original']
 else:
  q=subprocess.run(java+cmd,capture_output=True,text=True,timeout=120);j=dict(exit=q.returncode,stdout=q.stdout,stderr=q.stderr)
 q=subprocess.run([str(E),*cmd],env={'PATH':''},capture_output=True,text=True,timeout=120);r=dict(exit=q.returncode,stdout=q.stdout,stderr=q.stderr)
 return dict(case=name,input_hashes=before,original=j,rust=r,exit_match=j['exit']==r['exit'],unchanged=before==snapshot())
with concurrent.futures.ThreadPoolExecutor(4) as pool:results=list(pool.map(run,cases))
(O/'results.json').write_text(json.dumps(dict(jar_sha256=sha,cases=results),indent=2)+'\n')
for c in results: print(c['case'],c['original']['exit'],c['rust']['exit'],[l for l in c['original']['stderr'].splitlines() if 'ERROR' in l or 'Exception' in l][-2:])
if not a.oracle_only:
 known_stricter={'no-reference-default','all-excluded'}
 assert all(c['exit_match'] and c['unchanged'] and c['original']['stdout']==c['rust']['stdout']=='' for c in results if c['case'] not in known_stricter)
 assert all(c['rust']['exit']!=0 and c['unchanged'] for c in results if c['case'] in known_stricter)
 for c in results:
  if c['case'] in {'mismatch','multibase-mismatch','n-mismatch','late-mismatch','bgzf-ref-mismatch'}:assert 'REF validation failed at ' in c['rust']['stderr']
 # Real post-selection compressed workflow with the reference enabled.
 d=O/'pipeline';d.mkdir();reference=ref(d);v=d/'cohort.vcf';v.write_text(header.replace('\tA\n','\tA\tB\n')+row().rstrip()+'\t0/0\n');out=d/'selected.vcf.gz'
 def rust(args):return subprocess.run([str(E),*args],env={'PATH':''},capture_output=True,text=True)
 for args in [['SelectVariants','-V',str(v),'-O',str(out),'-sn','A','-OVI','false','--add-output-vcf-command-line','false'],['IndexFeatureFile','-I',str(out)],['ValidateVariants','-V',str(out),'-R',str(reference)]]:
  q=rust(args);assert q.returncode==0,q.stderr
 q=subprocess.run(java+['ValidateVariants','-V',str(out),'-R',str(reference)],capture_output=True,text=True);assert q.returncode==0,q.stderr
 report=json.loads((O/'results.json').read_text());report['pipeline']='Rust select BGZF -> native index -> REF validation, same product accepted by original';report['stricter_cases']=sorted(known_stricter)
 (O/'results.json').write_text(json.dumps(report,indent=2)+'\n')
 print('PASS REF workflow; documented stricter cases',sorted(known_stricter))
