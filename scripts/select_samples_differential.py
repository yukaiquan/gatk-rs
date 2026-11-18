#!/usr/bin/env python3
"""All-sample selection: preserve sorted FORMAT payloads, pinned real and synthetic data."""
import concurrent.futures,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/select-samples';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
h='##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n##FILTER=<ID=q,Description="bad">\n'
for key,num,kind in [('GT','1','String'),('DP','1','Integer'),('GQ','1','Integer'),('AD','R','Integer'),('PL','G','Integer'),('FT','1','String'),('XX','.','String')]:h+=f'##FORMAT=<ID={key},Number={num},Type={kind},Description="Synthetic">\n'
h+='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\n'
rows=[('A','G','PASS','GT:DP:GQ:AD:PL:XX','0/1:8:30:4,4:30,0,40:alpha','1|1:9:40:0,9:99,30,0:beta','./.:.:.:.:.:.'),('A','AT','q','GT:DP','0:3','1:4','.'),('AC','A','PASS','GT:FT','0/0/0/1:PASS','1/1/1/1:q','./././.:.'),('A','G,T','.','GT:AD','1/2:0,3,4','0|2:5,0,5','./1:.,2,.'),('AC','GT','PASS','GT','0/1','0/0','1/1'),('A','.','.','GT:XX','0:unchanged','0/0:x,y','.:.')] 
plain=work/'synthetic.vcf';plain.write_text(h+''.join(f'1\t{i+1}\ts{i}\t{r}\t{a}\t30\t{f}\t.\t{fmt}\t{x}\t{y}\t{z}\n' for i,(r,a,f,fmt,x,y,z) in enumerate(rows)))
assets=json.loads((root/'docs/select-samples-assets.json').read_text())['files'];real=next(root/a['path'] for a in assets if a['path'].endswith('tetraploid-multisample.vcf'))
for a in assets:assert hashlib.sha256((root/a['path']).read_bytes()).hexdigest()==a['sha256']
sources=[]
for label,path in [('synthetic',plain),('real_tetraploid',real)]:
 sources.append((label,path))
 compressed=work/(label+'.vcf.gz');compressed.write_bytes(bgzf(path.read_bytes(),37));p=subprocess.run(java+['IndexFeatureFile','-I',str(compressed)],capture_output=True,timeout=90);assert p.returncode==0,p.stderr;sources.append((label+'_bgzf',compressed))
profiles=[('all',[]),('snp',['-select-type','SNP']),('indel',['-select-type','INDEL']),('filtered',['--exclude-filtered']),('biallelic',['--restrict-alleles-to','BIALLELIC']),('multiallelic',['--restrict-alleles-to','MULTIALLELIC']),('combined',['-select-type','SNP','-select-type','INDEL','--exclude-filtered']),('empty_type_set',['-select-type','SNP','-xl-select-type','SNP'])]
flags=['-OVI','false','--add-output-vcf-command-line','false']
def run(job):
 label,source,profile=job;name,args=profile;case=label+'_'+name;results=[];outputs=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=work/(case+'.'+engine+'.vcf');out.write_text('previous\n');p=subprocess.run(cmd+['SelectVariants','-V',str(source),'-O',str(out)]+flags+args,capture_output=True,timeout=90);(work/(case+'.'+engine+'.stderr')).write_bytes(p.stderr);data=out.read_bytes();records=b'\n'.join(l for l in data.splitlines() if not l.startswith(b'##'));outputs.append(records);results.append(dict(engine=engine,exit=p.returncode,records_and_sample_header_sha256=hashlib.sha256(records).hexdigest()))
 good=all(r['exit']==0 for r in results) and outputs[0]==outputs[1]
 print(case,good,flush=True);return dict(case=case,results=results,classification='exact_records_and_sample_header_metadata_difference',**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,[(label,source,p) for label,source in sources for p in profiles]))
(root/'docs/select-samples-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
