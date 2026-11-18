#!/usr/bin/env python3
"""Bounded BAI parsing, bad virtual offsets, record boundary checks and preservation."""
import pathlib,struct,json,subprocess,shutil
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/bai-safety';work.mkdir(parents=True,exist_ok=True)
source0=root/'tests/work/bai/small_blocks.bam';index0=pathlib.Path(str(source0)+'.bai');data=index0.read_bytes()
def layout(data):
 p=8;fields=[]
 for _ in range(struct.unpack_from('<I',data,4)[0]):
  nb=struct.unpack_from('<I',data,p)[0];p+=4
  for _ in range(nb):
   bin,nc=struct.unpack_from('<II',data,p);fields.append(('bin',p,bin));p+=8
   for j in range(nc):fields.append(('metadata' if bin==37450 else 'chunk',p,bin));p+=16
  nl=struct.unpack_from('<I',data,p)[0];p+=4
  for _ in range(nl):fields.append(('linear',p,0));p+=8
 return fields
fields=layout(data);chunk=next(p for kind,p,_ in fields if kind=='chunk');linear=next(p for kind,p,_ in fields if kind=='linear');binpos=next(p for kind,p,_ in fields if kind=='bin');start,end=struct.unpack_from('<QQ',data,chunk)
def patch(offset,fmt,value):
 b=bytearray(data);struct.pack_into(fmt,b,offset,value);return bytes(b)
cases={'bad_magic':b'CSI\1'+data[4:],'truncated':data[:-10],'count_bomb':patch(4,'<I',0xffffffff),'wrong_references':patch(4,'<I',1),'invalid_bin':patch(binpos,'<I',37449),'chunk_count_bomb':patch(binpos+4,'<I',0xffffffff),'outside_file':patch(chunk,'<Q',(source0.stat().st_size+1)<<16),'compressed_mid_block':patch(chunk,'<Q',(1<<16)),'within_block_overrun':patch(chunk,'<Q',(start&~65535)|65535),'header_chunk':patch(chunk,'<Q',0),'reversed_chunk':patch(chunk+8,'<Q',start),'mid_record_end':patch(chunk+8,'<Q',start+5),'linear_outside':patch(linear,'<Q',(source0.stat().st_size+1)<<16),'trailing_bytes':data+b'x'}
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));report=[]
for name,payload in cases.items():
 source=work/(name+'.bam');shutil.copyfile(source0,source);pathlib.Path(str(source)+'.bai').write_bytes(payload);out=work/(name+'.out');out.write_bytes(b'old\n');r=subprocess.run([binary,'CountReads','-I',str(source),'-L','chr1','-O',str(out)],capture_output=True,timeout=30);good=r.returncode!=0 and out.read_bytes()==b'old\n' and not r.stdout;assert good,(name,r.returncode,r.stderr);report.append(dict(case=name,exit=r.returncode,output_preserved=True))
for name in ['missing_index','ambiguous_index']:
 source=work/(name+'.bam');shutil.copyfile(source0,source)
 for p in [pathlib.Path(str(source)+'.bai'),source.with_suffix('.bai')]:
  p.unlink(missing_ok=True)
  if name=='ambiguous_index':p.write_bytes(data)
 out=work/(name+'.out');out.write_bytes(b'old\n');r=subprocess.run([binary,'CountReads','-I',str(source),'-L','chr1','-O',str(out)],capture_output=True);assert r.returncode==2 and out.read_bytes()==b'old\n';report.append(dict(case=name,exit=r.returncode,output_preserved=True))
(root/'docs/bai-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(len(report),'BAI safety checks passed')
