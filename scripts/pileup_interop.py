#!/usr/bin/env python3
"""GATK-generated BAM and extracted reference used together by both pileup engines."""
import pathlib,json,hashlib,subprocess
from fasta_fixtures import write_reference
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/pileup-interop';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
source=work/'source.fa';write_reference(source,[('chr1','ACGT'*17500)],width=60);reference=work/'reference.fa'
for p in [reference,pathlib.Path(str(reference)+'.fai'),reference.with_suffix('.dict')]:p.unlink(missing_ok=True)
r=subprocess.run(java+['FastaReferenceMaker','-R',str(source),'-O',str(reference)],capture_output=True,timeout=90);assert r.returncode==0,r.stderr
sam=work/'input.sam';sam.write_text('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:1\tLN:70000\n@RG\tID:r\tSM:sample\nread1\t0\t1\t11\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:r\nread2\t0\t1\t65545\t60\t4M\t*\t0\t0\tTGCA\tJJJJ\tRG:Z:r\n');bam=work/'input.bam';r=subprocess.run(java+['SamFormatConverter','-I',str(sam),'-O',str(bam)],capture_output=True,timeout=90);assert r.returncode==0,r.stderr
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
rows=[]
for engine,cmd in [('gatk',java),('rust',[binary])]:
 out=work/(engine+'.txt');out.unlink(missing_ok=True);r=subprocess.run(cmd+['Pileup','-I',str(bam),'-R',str(reference),'-O',str(out)],capture_output=True,timeout=90);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text() if out.exists() else None))
good=all(r['exit']==0 and not r['stdout'] and r['output'] is not None for r in rows) and rows[0]['output']==rows[1]['output'];assert good,rows;(root/'docs/pileup-interop-results.json').write_text(json.dumps(dict(case='gatk_generated_inputs_reference_cache_boundary',results=rows,**{'pass':good}),indent=2)+'\n');print('interop and reference cache boundary',good)
