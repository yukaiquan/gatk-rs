#!/usr/bin/env python3
"""Sites-only selection: oracle record equality with explicit preserved-header difference."""
import concurrent.futures,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
root=pathlib.Path(__file__).resolve().parents[1]; work=root/'tests/work/select-variants';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
header='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n##FILTER=<ID=q,Description="bad">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
alleles=[('A','G'),('A','AT'),('AT','A'),('AC','GT'),('A','G,T'),('A','G,AT'),('A','<DEL>'),('A','.'),('A','*'),('A','G,<DEL>')]
body=''.join(f'chr1\t{i+1}\tv{i}\t{ref}\t{alt}\t30\t{["PASS","q","."][i%3]}\tDP={i}\n' for i,(ref,alt) in enumerate(alleles))
plain=work/'synthetic.vcf';plain.write_text(header+body)
compressed=work/'synthetic.vcf.gz';compressed.write_bytes(bgzf((header+body).encode(),37));p=subprocess.run(java+['IndexFeatureFile','-I',str(compressed)],capture_output=True);assert p.returncode==0,p.stderr
asset=next(a for a in json.loads((root/'docs/upstream-countvariants-assets.json').read_text()) if a['path'].endswith('/count_variants.vcf'))
real=root/'upstream'/asset['path'];assert hashlib.sha256(real.read_bytes()).hexdigest()==asset['sha256']
profiles=[('all',[]),*[(k,['-select-type',k]) for k in ['SNP','INDEL','MNP','MIXED','SYMBOLIC','NO_VARIATION']],('union',['-select-type','SNP','-select-type','INDEL']),('exclude',['-xl-select-type','SNP']),('conflicting',['-select-type','SNP','-xl-select-type','SNP']),('filtered',['--exclude-filtered']),('filtered_false',['--exclude-filtered','false']),('biallelic',['--restrict-alleles-to','BIALLELIC']),('multiallelic',['--restrict-alleles-to','MULTIALLELIC']),('combined',['-select-type','SNP','--exclude-filtered','true','--restrict-alleles-to','BIALLELIC'])]
flags=['-OVI','false','--add-output-vcf-command-line','false']
def run(job):
 label,source,profile=job;name,args=profile;case=label+'_'+name;results=[];bodies=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=work/(case+'.'+engine+'.vcf');out.write_text('previous\n')
  p=subprocess.run(cmd+['SelectVariants','-V',str(source),'-O',str(out)]+flags+args,capture_output=True,timeout=90)
  (work/(case+'.'+engine+'.stderr')).write_bytes(p.stderr)
  data=out.read_bytes();records=b'\n'.join(l for l in data.splitlines() if not l.startswith(b'#'));bodies.append(records)
  results.append(dict(engine=engine,exit=p.returncode,bytes=len(data),output_sha256=hashlib.sha256(data).hexdigest(),records_sha256=hashlib.sha256(records).hexdigest()))
 good=all(r['exit']==0 for r in results) and bodies[0]==bodies[1]
 if label!='bgzf':
  expected=[l for l in source.read_bytes().splitlines() if l.startswith(b'#')]
  good=good and expected==[l for l in out.read_bytes().splitlines() if l.startswith(b'#')]
 print(case,good,flush=True)
 return dict(case=case,results=results,classification='exact_record_bytes_preserved_input_header_difference',**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
 report=list(pool.map(run,[(label,source,p) for label,source in [('plain',plain),('bgzf',compressed),('real',real)] for p in profiles]))
(root/'docs/select-variants-differential-results.json').write_text(json.dumps(report,indent=2)+'\n')
assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
