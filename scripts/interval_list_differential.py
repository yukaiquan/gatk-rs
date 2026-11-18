#!/usr/bin/env python3
"""Canonical interval_list input and explicitly stricter malformed-input behavior."""
import concurrent.futures,hashlib,json,pathlib,subprocess,struct,zlib
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/interval-list-diff';w.mkdir(parents=True,exist_ok=True);jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
# Isolate input/index files from other runners that regenerate their own fixtures.
spec=json.loads((root/'tests/table-interval-cases.json').read_text());base=w/'inputs';base.mkdir(exist_ok=True);data=spec['vcf'].encode()
def block(d):
 c=zlib.compressobj(wbits=-15);c=c.compress(d)+c.flush();return bytes.fromhex('1f8b08040000000000ff060042430200')+struct.pack('<H',len(c)+25)+c+struct.pack('<II',zlib.crc32(d),len(d))
for suffix,payload,index_suffix in [('.vcf',data,'.idx'),('.vcf.gz',block(data)+block(b''),'.tbi')]:
 source=base/('input'+suffix);source.write_bytes(payload);pathlib.Path(str(source)+index_suffix).unlink(missing_ok=True)
 p=subprocess.run(['java','-XX:-UsePerfData','-jar',str(jar),'IndexFeatureFile','-I',str(source)],capture_output=True,timeout=60);assert p.returncode==0,p.stderr
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def run(item):
 c,kind,command=item;name=c['case']+'_'+kind+'_'+command;p=w/(name+'.interval_list');p.write_text(c['data']);source=base/('input.vcf'+('.gz' if kind=='bgzf' else ''));extra=([c.get('flag','-L'),str(p)]+c.get('extra',[])+(['-F','POS','--show-filtered'] if command=='VariantsToTable' else []));rows=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=w/(name+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+[command,'-V',str(source),'-O',str(out)]+extra,capture_output=True,timeout=60);(w/(name+'.'+engine+'.stderr')).write_bytes(r.stderr);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text() if out.exists() else None))
 good=True
 for r in rows:
  code=c.get(r['engine']+'_exit',c['exit']);expected=None if code else (str(len(c['positions'])) if command=='CountVariants' else 'POS\n'+''.join(str(n)+'\n' for n in c['positions']));stdout=f"Tool returned:\n{len(c['positions'])}\n" if code==0 and command=='CountVariants' else '';good=good and r['exit']==code and r['stdout']==stdout and r['output']==expected
 protected=None
 if c.get('rust_exit',c['exit']):
  out=w/(name+'.protected');out.write_bytes(b'old\n');r=subprocess.run([binary,command,'-V',str(source),'-O',str(out)]+extra,capture_output=True,timeout=20);protected=r.returncode==c.get('rust_exit',c['exit']) and out.read_bytes()==b'old\n';good=good and protected
 exact=all(rows[0][k]==rows[1][k] for k in ['exit','stdout','output']);result=dict(case=name,results=rows,classification='exact' if exact else 'explicit_stricter_rejection',output_preserved=protected,**{'pass':good});print(name,good,flush=True);return result
cases=json.loads((root/'tests/interval-list-cases.json').read_text());items=[(c,k,command) for c in cases for k in ['bgzf','plain'] if k=='bgzf' or c.get('plain') for command in ['CountVariants','VariantsToTable']]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,items))
(root/'docs/interval-list-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
