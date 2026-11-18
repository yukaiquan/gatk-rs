#!/usr/bin/env python3
"""Additive MAPQ/availability/read-length filters across both tools and index paths."""
import concurrent.futures,hashlib,json,pathlib,struct,subprocess
from bam_fixtures import header,bgzf,record,TEXT
from fasta_fixtures import write_reference
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/read-filters';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
def make(mq,**kwargs):
 r=bytearray(record(**kwargs));r[13]=mq
 if kwargs.get('ref',0)<0:r[14:16]=struct.pack('<H',4680)
 return bytes(r)
reads=[make(0,pos=10),make(9,pos=10,seq='AACGT',cigar=((5,0),)),make(10,pos=11,cigar=((1,4),(3,0))),make(20,pos=12,seq='AACGT',cigar=((1,0),(2,1),(2,0))),make(60,pos=13,cigar=((2,0),(2,2),(2,0))),make(254,pos=14,seq='ACGTAC',cigar=((6,0),)),make(255,pos=15),make(20,pos=16,cigar=((2,5),(4,0))),make(60,pos=17,flag=1024),make(60,pos=17,flag=256),make(20,pos=17,flag=512),make(10,pos=17,flag=2048),make(0,ref=-1,pos=-1,flag=4,cigar=())]
raw=header(TEXT.replace('SO:unsorted','SO:coordinate'))+b''.join(reads)
for mode in ['sequential','bai','csi']:
 source=work/(mode+'.bam');source.write_bytes(bgzf(raw,37))
 if mode=='bai':cmd=java+['BuildBamIndex','-I',str(source),'-O',str(source)+'.bai']
 elif mode=='csi':cmd=[str(root/'upstream/csi-oracle-venv/bin/python'),'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index("-c",sys.argv[1])',str(source)]
 else:continue
 p=subprocess.run(cmd,capture_output=True,timeout=90);assert p.returncode==0,p.stderr
ref=work/'ref.fa';write_reference(ref,[('chr1','ACGT'*250)])
mq=['-RF','MappingQualityReadFilter'];length=['-RF','ReadLengthReadFilter'];available=['--read-filter','MappingQualityAvailableReadFilter']
profiles=[('defaults',[]),('mq_default',mq),('mq_inclusive',mq+['--minimum-mapping-quality','10','--maximum-mapping-quality','60']),('mq_exact',mq+['--minimum-mapping-quality','20','--maximum-mapping-quality','20']),('mq_inverse',mq+['--minimum-mapping-quality','60','--maximum-mapping-quality','10']),('mq_max_only',mq+['--maximum-mapping-quality','9']),('mq_negative',mq+['--minimum-mapping-quality','-1','--maximum-mapping-quality','0']),('available',available),('mq_available',mq+available),('length_default_min',length+['--max-read-length','4']),('length_exact',length+['--min-read-length','4','--max-read-length','4']),('length_range',length+['--min-read-length','5','--max-read-length','6']),('length_negative',length+['--max-read-length','-1']),('combined',mq+available+length+['--minimum-mapping-quality','20','--min-read-length','4','--max-read-length','6']),('only_255',mq+['--minimum-mapping-quality','255']),('integer_extremes',mq+length+['--minimum-mapping-quality','-2147483648','--maximum-mapping-quality','2147483647','--max-read-length','2147483647']),('arguments_before_enable',['--minimum-mapping-quality','+10','--read-filter','MappingQualityReadFilter'])]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def run(job):
 tool,mode,profile=job;name,filters=profile;case=tool+'_'+mode+'_'+name;args=filters+([] if mode=='sequential' else ['-L','chr1:12-18','-L','chr1:15-20'])+(['-R',str(ref)] if tool=='Pileup' else []);rows=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=work/(case+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+[tool,'-I',str(work/(mode+'.bam')),'-O',str(out)]+args,capture_output=True,timeout=90);(work/(case+'.'+engine+'.stderr')).write_bytes(r.stderr);data=out.read_bytes() if out.exists() else None;rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),bytes=len(data) if data is not None else None,sha256=hashlib.sha256(data).hexdigest() if data is not None else None))
 good=all(r['exit']==0 and r['bytes'] is not None for r in rows) and rows[0]['stdout']==rows[1]['stdout'] and rows[0]['sha256']==rows[1]['sha256'];print(case,good,flush=True);return dict(case=case,results=rows,**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,[(tool,mode,p) for tool in ['CountReads','Pileup'] for mode in ['sequential','bai','csi'] for p in profiles]))
(root/'docs/read-filter-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
