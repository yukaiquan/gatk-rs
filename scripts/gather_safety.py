#!/usr/bin/env python3
"""Gather failure atomicity, bounded output, corrupted shards and argument modes."""
import hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/gather-safety';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
h='##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n';row='1\t1\t.\tA\tG\t30\tPASS\t.\n';source=w/'source.vcf';source.write_text(h+row);report=[]
def run(name,inputs=None,extra=None,code=2,out=None):
 out=out or w/(name+'.vcf');out.write_text('previous\n');args=sum((['-I',str(p)] for p in (inputs or [source])),[]);p=subprocess.run([binary,'GatherVcfs',*args,'-O',str(out),*(extra if extra is not None else ['--CREATE_INDEX','false'])],capture_output=True,timeout=60);good=p.returncode==code and out.read_bytes()==b'previous\n' and not list(w.glob('.gatk-rust-vcf-*.tmp'));report.append(dict(case=name,exit=p.returncode,**{'pass':good}));print(name,good,flush=True)
for name,extra,code in [('index_default',[],2),('index_true',['--CREATE_INDEX','true'],2),('unknown',['--CREATE_INDEX','false','--NO_SUCH_OPTION','true'],4),('mixed',['CREATE_INDEX=false'],4),('duplicate_index',['--CREATE_INDEX','false','--CREATE_INDEX','false'],4)]:run(name,extra=extra,code=code)
for name,text,code in [('late_header',h+row.replace('\t1\t','\t2\t',1)+'##INFO=<ID=x>\n',2),('missing_dictionary',h.replace('##contig=<ID=1,length=100>\n','')+row,2),('changed_type',h.replace('#CHROM','##INFO=<ID=DP,Number=1,Type=Integer,Description="depth">\n#CHROM')+row.replace('\t1\t','\t2\t',1),2)]:
 p=w/(name+'.input.vcf');p.write_text(text);run(name,[source,p],code=code)
compressed=bgzf((h+row.replace('\t1\t','\t2\t',1)).encode(),31)
for name,data in [('truncated',compressed[:-12]),('bad_crc',compressed[:-36]+bytes([compressed[-36]^1])+compressed[-35:])]:
 p=w/(name+'.vcf.gz');p.write_bytes(data);run(name,[source,p],code=3)
for suffix in ['.idx','.tbi','.csi']:
 out=w/('sidecar'+suffix+'.vcf');side=pathlib.Path(str(out)+suffix);side.write_text('index');run('sidecar'+suffix,out=out,code=1);assert side.read_text()=='index'
for name in ['same','symlink','hardlink']:
 out=source if name=='same' else w/(name+'.vcf')
 if name!='same':
  out.unlink(missing_ok=True)
  if name=='symlink':out.symlink_to(source)
  else:out.hardlink_to(source)
 before=source.read_bytes();p=subprocess.run([binary,'GatherVcfs','-I',str(source),'-O',str(out),'--CREATE_INDEX','false'],capture_output=True);report.append(dict(case=name,exit=p.returncode,**{'pass':p.returncode==1 and source.read_bytes()==before}))
run('many_shards',[source]*1025)
large=w/'large.input.vcf'
with large.open('w') as f:
 f.write(h);r=row.replace('\t.\tA','\t'+'x'*65536+'\tA')
 for i in range(1025):f.write(r)
p=subprocess.run([binary,'GatherVcfs','-I',str(large),'-O',str(w/'large.vcf'),'--CREATE_INDEX','false'],capture_output=True)
report.append(dict(case='past_former_output_limit',exit=p.returncode,**{'pass':p.returncode==0 and (w/'large.vcf').stat().st_size>1<<26}))
# Both supported argument modes must match the original on a valid gather.
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
for mode in ['legacy','modern_long']:
 data=[];codes=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=w/(mode+'.'+engine+'.vcf');out.unlink(missing_ok=True);args=['INPUT='+str(source),'OUTPUT='+str(out),'CREATE_INDEX=false'] if mode=='legacy' else ['--INPUT',str(source),'--OUTPUT',str(out),'--CREATE_INDEX','false'];p=subprocess.run(cmd+['GatherVcfs']+args,capture_output=True);codes.append(p.returncode);data.append(b'\n'.join(x for x in out.read_bytes().splitlines() if not x.startswith(b'##')) if out.exists() else None)
 report.append(dict(case=mode,exits=codes,**{'pass':codes==[0,0] and data[0]==data[1]}))
(root/'docs/gather-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
