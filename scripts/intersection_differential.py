#!/usr/bin/env python3
"""Fixed-oracle exclusion semantics for both commands on original-generated indices."""
import concurrent.futures,hashlib,json,pathlib,struct,subprocess,zlib
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/intersection-tests';work.mkdir(parents=True,exist_ok=True);jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
data=json.loads((root/'tests/table-interval-cases.json').read_text())['vcf'].encode()
def block(d):
 c=zlib.compressobj(wbits=-15);c=c.compress(d)+c.flush();return bytes.fromhex('1f8b08040000000000ff060042430200')+struct.pack('<H',len(c)+25)+c+struct.pack('<II',zlib.crc32(d),len(d))
for kind,payload in [('plain',data),('bgzf',block(data)+block(b''))]:
 p=work/('input.vcf'+('.gz' if kind=='bgzf' else ''));p.write_bytes(payload);pathlib.Path(str(p)+('.tbi' if kind=='bgzf' else '.idx')).unlink(missing_ok=True)
 r=subprocess.run(['java','-XX:-UsePerfData','-jar',str(jar),'IndexFeatureFile','-I',str(p)],capture_output=True,timeout=60);assert r.returncode==0,r.stderr
(work/'remove.bed').write_text('1\t19\t24\n1\t29\t40\n');(work/'empty.bed').write_text('')
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def run(item):
 kind,c,command=item;name=kind+'_'+c['case']+'_'+command;source=work/('input.vcf'+('.gz' if kind=='bgzf' else ''));args=[x.replace('{bed}',str(work/'remove.bed')).replace('{empty}',str(work/'empty.bed')) for x in c['args']]+(['-F','POS','--show-filtered'] if command=='VariantsToTable' else []);results=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+[command,'-V',str(source),'-O',str(out)]+args,capture_output=True,timeout=60);(work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
  results.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text() if out.exists() else None))
 expected=None if c['exit'] else (str(len(c['positions'])) if command=='CountVariants' else 'POS\n'+''.join(str(n)+'\n' for n in c['positions']));stdout=f"Tool returned:\n{len(c['positions'])}\n" if not c['exit'] and command=='CountVariants' else ''
 good=all(x['exit']==c['exit'] and x['stdout']==stdout and x['output']==expected for x in results);protected=None
 if c['exit']:
  out=work/(name+'.protected');out.write_bytes(b'old\n');r=subprocess.run([binary,command,'-V',str(source),'-O',str(out)]+args,capture_output=True,timeout=20);protected=r.returncode==c['exit'] and out.read_bytes()==b'old\n';good=good and protected
 row=dict(case=name,results=results,output_preserved=protected,**{'pass':good});print(name,good,flush=True);return row
cases=json.loads((root/'tests/intersection-cases.json').read_text());items=[(kind,c,command) for kind in ['bgzf','plain'] for c in cases if kind=='bgzf' or c.get('plain') for command in ['CountVariants','VariantsToTable']]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,items))
(root/'docs/intersection-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
