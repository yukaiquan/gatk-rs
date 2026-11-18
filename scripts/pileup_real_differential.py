#!/usr/bin/env python3
"""Single-sample subset of real upstream data, converted by pinned GATK.
Source and derived alignments remain ignored; only output hashes are tracked.
"""
import pathlib,json,hashlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/pileup-real';work.mkdir(parents=True,exist_ok=True)
meta=json.loads((root/'docs/pileup-real-source.json').read_text());source=root/meta['local_path'];assert hashlib.sha256(source.read_bytes()).hexdigest()==meta['sha256']
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
full=work/'full.sam';r=subprocess.run(java+['SamFormatConverter','-I',str(source),'-O',str(full)],capture_output=True,timeout=90);assert r.returncode==0,r.stderr
lines=full.read_text().splitlines();rg={}
for line in lines:
 if line.startswith('@RG\t'):
  tags=dict(f.split(':',1) for f in line.split('\t')[1:]);rg[tags['ID']]=tags['SM']
records=[line for line in lines if not line.startswith('@')]
def group(line):return next(f[5:] for f in line.split('\t')[11:] if f.startswith('RG:Z:'))
sample=rg[group(records[0])];selected=[line for line in records if rg[group(line)]==sample]
heads=[line for line in lines if line.startswith('@') and (not line.startswith('@RG\t') or rg[next(f[3:] for f in line.split('\t') if f.startswith('ID:'))]==sample)]
sam=work/'single.sam';sam.write_text('\n'.join(heads+selected)+'\n');bam=work/'single.bam';r=subprocess.run(java+['SamFormatConverter','-I',str(sam),'-O',str(bam)],capture_output=True,timeout=90);assert r.returncode==0,r.stderr
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
rows=[]
for engine,cmd in [('gatk',java),('rust',[binary])]:
 out=work/(engine+'.txt');out.unlink(missing_ok=True);r=subprocess.run(cmd+['Pileup','-I',str(bam),'-O',str(out)],capture_output=True,timeout=90);(work/(engine+'.stderr')).write_bytes(r.stderr);data=out.read_bytes() if out.exists() else b'';rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),bytes=len(data),lines=data.count(b'\n'),sha256=hashlib.sha256(data).hexdigest()));print(rows[-1],flush=True)
good=all(r['exit']==0 and not r['stdout'] and r['bytes']>0 for r in rows) and rows[0]['sha256']==rows[1]['sha256'];(root/'docs/pileup-real-results.json').write_text(json.dumps(dict(source_sha256=meta['sha256'],derivation='GATK BAM-to-SAM; select the first alignment sample and its RG header records; GATK SAM-to-BAM. Read sequences/qualities/alignments unchanged.',selected_reads=len(selected),input_reads=len(records),results=rows,**{'pass':good}),indent=2)+'\n');assert good,rows
