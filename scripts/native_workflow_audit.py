#!/usr/bin/env python3
"""Native command vs pinned-original workflow evidence and Python entry; empty PATH."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess,sys
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--baseline',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);B=a.baseline.resolve();base=json.loads((B/'results.json').read_text());assert base['jar_sha256']==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];E=R/'target/debug/gatk-rust'
profiles={'overlap':(['chr2:8-12','chr2:10-21','chr1:9-11'],False),'multi':(['chr2:10-20','chr1:10-30'],True),'whole':([],False)}
def call(args):return subprocess.run([str(E),'RustVcfWorkflow',*args],capture_output=True,text=True,env={'PATH':''},timeout=120)
def compare(c):
 key=c['input']+'-'+c['profile'];d=O/key;d.mkdir();out=d/'native';script=d/'script';v=B/c['input'];intervals,show=profiles[c['profile']];args=['-V',str(v),'--sample','z','--sample','a']
 for interval in intervals:args+=['--interval',interval]
 if show:args+=['--show-filtered']
 q=call([*args,'-O',str(out)]);assert q.returncode==0 and q.stdout==str(out)+'\n',q.stderr
 q=subprocess.run([sys.executable,str(R/'scripts/vcf_workflow.py'),*args,'-O',str(script)],capture_output=True,text=True,env={'PATH':''},timeout=120);assert q.returncode==0,q.stderr
 for name in ['selected.vcf.gz','selected.vcf.gz.tbi','alleles.tsv']:
  assert (out/name).read_bytes()==(script/name).read_bytes(),(key,name)
 assert gzip.decompress((out/'selected.vcf.gz').read_bytes()).decode()==c['vcf']
 assert (out/'alleles.tsv').read_text()==c['tsv'];assert (out/'run.txt').exists()
 return dict(case=key,input_sha256=hashlib.sha256(v.read_bytes()).hexdigest(),native_python_products_identical=True,ordered_original_vcf_and_tsv_match=True)
with concurrent.futures.ThreadPoolExecutor(4) as ex:results=list(ex.map(compare,base['cases']))
# Verify optional REF/IDS mapping against the script and original validator.
from bam_fixtures import bgzf
d=O/'reference-known';d.mkdir();ref=d/'ref.fa';ref.write_text('>chr2\n'+'A'*100+'\n>chr1\n'+'A'*100+'\n');(d/'ref.fa.fai').write_text('chr2\t100\t6\t100\t101\nchr1\t100\t113\t100\t101\n');(d/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr2\tLN:100\n@SQ\tSN:chr1\tLN:100\n')
known=d/'known.vcf.gz';head='##fileformat=VCFv4.2\n##contig=<ID=chr2,length=100>\n##contig=<ID=chr1,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n';body=''.join(f'{chrom}\t{pos}\trs{pos}\tA\tC\t30\tPASS\t.\n' for chrom,pos in [('chr2',10),('chr2',20),('chr1',10),('chr1',30)]);known.write_bytes(bgzf((head+body).encode(),97))
q=subprocess.run([str(E),'IndexFeatureFile','-I',str(known)],capture_output=True,text=True,env={'PATH':''});assert q.returncode==0,q.stderr
args=['-V',str(B/'mixed.vcf.gz'),'--sample','a','--sample','z','--reference',str(ref),'--known-sites',str(known)]
q=call([*args,'-O',str(d/'native')]);assert q.returncode==0,q.stderr
q=subprocess.run([sys.executable,str(R/'scripts/vcf_workflow.py'),*args,'-O',str(d/'script')],capture_output=True,text=True,env={'PATH':''});assert q.returncode==0,q.stderr
for name in ['selected.vcf.gz','selected.vcf.gz.tbi','alleles.tsv']:assert (d/'native'/name).read_bytes()==(d/'script'/name).read_bytes()
jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(jar.read_bytes()).hexdigest()==base['jar_sha256']
q=subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar),'ValidateVariants','-V',str(d/'native/selected.vcf.gz'),'-R',str(ref),'--dbsnp',str(known)],capture_output=True,text=True,timeout=120);assert q.returncode==0,q.stderr
optional=True
guards=[]
for c in base['guards']:
 name=c['case'];old=B/('guard-'+name);source=old/('input.vcf.gz' if name in ['bad-interval','missing-index'] else 'input.vcf');d=O/('guard-'+name);d.mkdir();out=d/'result'
 if name=='preexisting-directory':out.mkdir();(out/'sentinel').write_text('previous\n')
 args=['-V',str(source),'-O',str(out),'--sample','unknown' if name=='missing-sample' else 'z','--sample','a']
 if name=='bad-interval':args+=['--interval','chr1:90-101']
 q=call(args);assert q.returncode!=0 and not q.stdout
 assert not list(d.glob('.gatk-workflow-stage-*'))
 assert out.exists()==(name=='preexisting-directory')
 if out.exists():assert (out/'sentinel').read_text()=='previous\n'
 guards.append(dict(case=name,exit=q.returncode,cleanup=True))
for name in ['file-destination','dangling-symlink','unknown-option','missing-parent']:
 d=O/name;d.mkdir();out=d/'result'
 if name=='file-destination':out.write_text('previous\n')
 if name=='dangling-symlink':out.symlink_to(d/'absent')
 if name=='missing-parent':out=d/'absent/result'
 args=['-V',str(B/'mixed.vcf.gz'),'-O',str(out),'--sample','a']+(['--unknown','x'] if name=='unknown-option' else [])
 q=call(args);assert q.returncode!=0 and not list(d.glob('.gatk-workflow-stage-*'))
 if name=='file-destination':assert out.read_text()=='previous\n'
 if name=='dangling-symlink':assert out.is_symlink()
 guards.append(dict(case=name,exit=q.returncode,cleanup=True))
# Concurrent actual commands: both requests are valid, output must belong to one complete run.
races=[]
for i in range(8):
 d=O/f'race-{i}';d.mkdir();out=d/'result';args=['-V',str(B/'mixed.vcf.gz'),'-O',str(out),'--sample','a','--sample','z']
 with concurrent.futures.ThreadPoolExecutor(2) as ex:rs=list(ex.map(lambda _:call(args),range(2)))
 assert sorted(r.returncode for r in rs)==[0,2]
 expected=next(c for c in base['cases'] if c['input']=='mixed.vcf.gz' and c['profile']=='whole');assert (out/'alleles.tsv').read_text()==expected['tsv'];assert not list(d.glob('.gatk-workflow-stage-*'))
 before={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()};q=call(args);assert q.returncode==2;assert before=={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()}
 races.append(dict(case=i,one_winner=True,complete_result=True,loser_clean=True,retry_preserved=True))
report=dict(baseline_jar_sha256=base['jar_sha256'],cases=results,optional_reference_ids_script_original_pass=optional,guards=guards,races=races);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(results),'native/script/oracle cases',len(guards),'guards',len(races),'concurrent CLI races')
