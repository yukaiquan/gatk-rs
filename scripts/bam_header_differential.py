#!/usr/bin/env python3
import concurrent.futures,hashlib,json,pathlib,subprocess
from bam_fixtures import header,bgzf,TEXT,record
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/bam-header';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
cases=[('basic',TEXT,'sample',False,60000),('split_members',TEXT,'sample',False,7),('duplicates',TEXT+'@RG\tID:s\tSM:sample\n','sample',False,60000),('two_samples',TEXT+'@RG\tID:s\tSM:other\n','sample\nother',False,60000),('url',TEXT.replace('SM:sample','SM:hello world/+'),'hello+world%2F%2B',True,60000),('unicode',TEXT.replace('SM:sample','SM:测序'),'测序'.encode().decode('latin1'),False,60000),('no_sq',TEXT.replace('@SQ\tSN:chr1\tLN:1000\n',''),'sample',False,60000),('nul_padding',TEXT+'\0\0','sample',False,60000),('with_records',TEXT,'sample',False,60000)]
def run(c):
 name,text,expected,encode,chunk=c;source=work/(name+'.bam');source.write_bytes(bgzf(header(text)+(record() if name=='with_records' else b''),chunk));results=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+['GetSampleName','-I',str(source),'-O',str(out)]+(['-encode'] if encode else []),capture_output=True,timeout=60);(work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr);results.append(dict(engine=engine,exit=r.returncode,output=out.read_text() if out.exists() else None,stdout=r.stdout.decode()))
 good=all(r['exit']==0 and r['output']==expected and not r['stdout'] for r in results);print(name,good,flush=True);return dict(case=name,results=results,**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,cases))
(root/'docs/bam-header-differential-results.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n');assert all(r['pass'] for r in report),report
