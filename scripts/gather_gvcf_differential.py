#!/usr/bin/env python3
"""Synthetic chromosome-scattered reference-confidence records; gather is not joint genotyping."""
import concurrent.futures,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/gather-gvcf';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
h='##fileformat=VCFv4.2\n##contig=<ID=chr2,length=1000>\n##contig=<ID=chr1,length=1000>\n##ALT=<ID=NON_REF,Description="Any possible alternate allele">\n##INFO=<ID=END,Number=1,Type=Integer,Description="end">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="depth">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="quality">\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description="likelihoods">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'
a='chr2\t1\t.\tA\t<NON_REF>\t.\t.\tEND=100\tGT:DP:GQ:PL\t0/0:10:30:0,30,300\nchr2\t101\t.\tA\tG,<NON_REF>\t30\t.\t.\tGT:DP:GQ:PL\t0/1:20:40:40,0,60,80,100,120\n'
b='chr1\t1\t.\tC\t<NON_REF>\t.\t.\tEND=900\tGT:DP:GQ:PL\t0/0:10:30:0,30,300\n'
for name,body in [('a',a),('b',b),('overlap',a.splitlines()[0]+'\n'),('next',a.splitlines()[0].replace('\t1\t','\t50\t',1)+'\n')]:
 (w/(name+'.g.vcf')).write_text(h+body);(w/(name+'.g.vcf.gz')).write_bytes(bgzf((h+body).encode(),29))
def run(job):
 mode,keys,code=job;rows=[];records=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=w/(mode+'_'+'_'.join(keys)+'.'+engine+'.vcf');out.write_text('previous\n');args=sum((['-I',str(w/(k+'.g.vcf'+('.gz' if mode=='bgzf' else '')))] for k in keys),[]);p=subprocess.run(cmd+['GatherVcfs',*args,'-O',str(out),'--CREATE_INDEX','false'],capture_output=True);raw=out.read_bytes() if out.exists() else b'';records.append(b'\n'.join(x for x in raw.splitlines() if not x.startswith(b'##')));rows.append(dict(engine=engine,exit=p.returncode,preserved=raw==b'previous\n'))
 good=all(r['exit']==code for r in rows) and (records[0]==records[1] if code==0 else rows[1]['preserved']);return dict(case=mode+'_'+'_'.join(keys),results=rows,classification='exact_record_bytes' if code==0 else 'boundary_rejection_output_protection',**{'pass':good})
jobs=[(m,k,c) for m in ['plain','bgzf'] for k,c in [(['a','b'],0),(['a','overlap'],4),(['overlap','next'],0)]]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,jobs))
(root/'docs/gather-gvcf-results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2));assert all(r['pass'] for r in report)
