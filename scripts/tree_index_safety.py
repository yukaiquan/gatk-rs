#!/usr/bin/env python3
"""Multi-block interval-tree oracle checks and bounded malformed-index rejection."""
import hashlib,json,pathlib,struct,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/tree-index-safety';work.mkdir(parents=True,exist_ok=True);jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
data=json.loads((root/'tests/table-interval-cases.json').read_text())['vcf'].encode();source=work/'input.vcf';source.write_bytes(data);groups={};offset=0
for line in data.splitlines(keepends=True):
 if not line.startswith(b'#'):
  c=line.rstrip().split(b'\t');start=int(c[1]);end=start+len(c[3])-1
  if c[7].startswith(b'END='):end=int(c[7][4:])
  groups.setdefault(c[0],[]).append((start,end,offset,len(line)))
 offset+=len(line)
index=b'TIDX'+struct.pack('<II',2,3)+str(source).encode()+b'\0';size_offset=len(index);index+=struct.pack('<QQ',len(data),0)+b'\0'+struct.pack('<III',0,0,len(groups));positions=[]
for name,blocks in groups.items():
 index+=name+b'\0'+struct.pack('<I',len(blocks))
 for block in blocks:positions.append(len(index));index+=struct.pack('<IIQI',*block)
ip=pathlib.Path(str(source)+'.idx');ip.write_bytes(index)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));report=[]
for region,positions_out in [('1:24-24',[20]),('1:10-40',[10,20,30]),('2',[10])]:
 for command in ['CountVariants','VariantsToTable']:
  rows=[]
  for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
   out=work/(region.replace(':','_')+'.'+command+'.'+engine);out.unlink(missing_ok=True);extra=['-F','POS'] if command=='VariantsToTable' else []
   r=subprocess.run(cmd+[command,'-V',str(source),'-L',region,'-O',str(out)]+extra,capture_output=True,timeout=60);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text() if out.exists() else None))
  expected=str(len(positions_out)) if command=='CountVariants' else 'POS\n'+''.join(str(n)+'\n' for n in positions_out);stdout=f'Tool returned:\n{len(positions_out)}\n' if command=='CountVariants' else ''
  good=all(r['exit']==0 and r['output']==expected and r['stdout']==stdout for r in rows);report.append(dict(case=region,command=command,results=rows,**{'pass':good}));print(region,command,good,flush=True)
# A structurally valid, same-size index can still describe the wrong coordinates.
# The full scan deliberately uses actual data rather than returning stale-index results.
stale=bytearray(index)
for pos in positions:struct.pack_into('<II',stale,pos,80,90)
ip.write_bytes(stale)
for command in ['CountVariants','VariantsToTable']:
 rows=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=work/('stale.'+command+'.'+engine);out.unlink(missing_ok=True);extra=['-F','POS'] if command=='VariantsToTable' else []
  r=subprocess.run(cmd+[command,'-V',str(source),'-L','1:24-24','-O',str(out)]+extra,capture_output=True,timeout=60)
  rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text() if out.exists() else None,disclosed=b'full-file scan' in r.stderr and b'no feature counts' in r.stderr))
 expected=['0','1'] if command=='CountVariants' else ['POS\n','POS\n20\n']
 good=all(x['exit']==0 and x['output']==expected[i] and x['stdout']==(f'Tool returned:\n{i}\n' if command=='CountVariants' else '') for i,x in enumerate(rows)) and rows[1]['disclosed']
 report.append(dict(case='stale_coordinates_scan_difference',command=command,results=rows,**{'pass':good}));print('stale_coordinates',command,good,flush=True)
# Never ask the Java oracle to allocate hostile counts; these are Rust safety limits.
mutations={'truncated':index[:-1],'trailing':index+b'x'}
for name,at,fmt,value in [('negative_count',positions[0]-4,'I',0xffffffff),('zero_start',positions[0],'I',0),('reverse_interval',positions[0]+4,'I',1),('offset_overflow',positions[0]+8,'Q',0xffffffffffffffff),('negative_size',positions[0]+16,'I',0xffffffff),('size_mismatch',size_offset,'Q',len(data)+1)]:
 bad=bytearray(index);struct.pack_into('<'+fmt,bad,at,value);mutations[name]=bytes(bad)
for name,payload in mutations.items():
 ip.write_bytes(payload)
 for command in ['CountVariants','VariantsToTable']:
  out=work/(name+'.'+command);out.write_bytes(b'old\n');extra=['-F','POS'] if command=='VariantsToTable' else [];r=subprocess.run([binary,command,'-V',str(source),'-L','1','-O',str(out)]+extra,capture_output=True,timeout=20)
  good=r.returncode==3 and not r.stdout and bool(r.stderr) and out.read_bytes()==b'old\n';report.append(dict(case=name,command=command,exit=r.returncode,output_preserved=out.read_bytes()==b'old\n',**{'pass':good}));print(name,command,good,flush=True)
(root/'docs/tree-index-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
