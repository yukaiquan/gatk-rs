#!/usr/bin/env python3
"""Filter CLI dependency checks and validation of reads even when none pass."""
import hashlib,json,pathlib,subprocess
from bam_fixtures import header,bgzf,record,TEXT
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/read-filter-errors';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));source=work/'input.bam';source.write_bytes(bgzf(header(TEXT)+record()))
mq=['-RF','MappingQualityReadFilter'];cases=[('unknown',['-RF','NoSuchReadFilter']),('duplicate_filter',mq+mq),('duplicate_bound',mq+['--minimum-mapping-quality','10','--minimum-mapping-quality','20']),('missing_filter',['-RF']),('missing_bound',mq+['--minimum-mapping-quality']),('fraction',mq+['--minimum-mapping-quality','1.5']),('overflow',mq+['--minimum-mapping-quality','2147483648']),('orphan_mq',['--minimum-mapping-quality','10']),('orphan_length',['--max-read-length','10']),('length_missing_max',['-RF','ReadLengthReadFilter']),('length_min_only',['-RF','ReadLengthReadFilter','--min-read-length','1'])]
report=[]
for tool in ['CountReads','Pileup']:
 for name,args in cases:
  rows=[]
  for engine,cmd in [('gatk',java),('rust',[binary])]:
   out=work/(tool+'.'+name+'.'+engine);out.write_bytes(b'old\n');r=subprocess.run(cmd+[tool,'-I',str(source),'-O',str(out)]+args,capture_output=True,timeout=90);(work/(tool+'.'+name+'.'+engine+'.stderr')).write_bytes(r.stderr);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output_preserved=out.read_bytes()==b'old\n'))
  good=all(r['exit']==1 and not r['stdout'] and r['output_preserved'] for r in rows);report.append(dict(case=tool+'_'+name,results=rows,**{'pass':good}));print(tool,name,good,flush=True)
 # Filtering cannot hide truncated BAM payloads: structural decoding precedes predicates.
 low=bytearray(record());low[13]=0;corrupt=work/(tool+'.truncated.bam');corrupt.write_bytes(bgzf(header(TEXT)+low[:-1]));rows=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=work/(tool+'.truncated.'+engine);out.write_bytes(b'old\n');r=subprocess.run(cmd+[tool,'-I',str(corrupt),'-O',str(out)]+mq+['--minimum-mapping-quality','256'],capture_output=True,timeout=90);(work/(tool+'.truncated.'+engine+'.stderr')).write_bytes(r.stderr);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output_preserved=out.read_bytes()==b'old\n'))
 good=all(r['exit']==3 and not r['stdout'] for r in rows) and rows[1]['output_preserved'];report.append(dict(case=tool+'_filtered_truncation',results=rows,classification='same_error_rust_preserves_output',**{'pass':good}));print(tool,'filtered_truncation',good,flush=True)
 for name,args in [('disable_defaults',['--disable-tool-default-read-filters','true']),('inverse_filter',['--inverted-read-filter','MappingQualityReadFilter'])]:
  out=work/(tool+'.'+name+'.scope');out.write_bytes(b'old\n');r=subprocess.run([binary,tool,'-I',str(source),'-O',str(out)]+args,capture_output=True);good=r.returncode==1 and out.read_bytes()==b'old\n';report.append(dict(case=tool+'_'+name,classification='explicit_unsupported_scope',exit=r.returncode,output_preserved=True,**{'pass':good}))
# An otherwise valid terminal-deletion read excluded by MQ never enters pileup projection.
low=bytearray(record(cigar=((4,0),(2,2))));low[13]=0;source=work/'filtered_terminal.bam';source.write_bytes(bgzf(header(TEXT)+low));rows=[]
for engine,cmd in [('gatk',java),('rust',[binary])]:
 out=work/('terminal.'+engine);out.write_bytes(b'old\n');r=subprocess.run(cmd+['Pileup','-I',str(source),'-O',str(out)]+mq,capture_output=True,timeout=90);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),bytes=out.stat().st_size));(work/('terminal.'+engine+'.stderr')).write_bytes(r.stderr)
good=all(r['exit']==0 and not r['stdout'] and r['bytes']==0 for r in rows);report.append(dict(case='filtered_terminal',results=rows,classification='exact',**{'pass':good}))
(root/'docs/read-filter-error-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
