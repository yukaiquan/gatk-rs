#!/usr/bin/env python3
"""CSI malformed geometry, gzip integrity, virtual offsets, and output preservation."""
import gzip,json,pathlib,shutil,struct,subprocess
from bam_fixtures import bgzf
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/csi-safety';work.mkdir(parents=True,exist_ok=True)
source0=root/'tests/work/csi/small_m10.bam';compressed=pathlib.Path(str(source0)+'.csi').read_bytes();raw=gzip.decompress(compressed);shift,depth,aux,nref=struct.unpack_from('<4I',raw,4);limit=((1<<(3*(depth+1)))-1)//7
p=20;fields=[]
for _ in range(nref):
 nb=struct.unpack_from('<I',raw,p)[0];p+=4
 for _ in range(nb):
  bid,lo,nc=struct.unpack_from('<IQI',raw,p);fields.append((p,bid,nc));p+=16+16*nc
bpos,bid,nc=next(x for x in fields if x[1]<limit and x[2]);chunk=bpos+16;start,end=struct.unpack_from('<QQ',raw,chunk)
def patch(off,fmt,value):
 data=bytearray(raw);struct.pack_into(fmt,data,off,value);return bytes(data)
cases={'magic':b'XXX\1'+raw[4:],'negative_shift':patch(4,'<I',0xffffffff),'depth_bomb':patch(8,'<I',11),'aux_nonzero':patch(12,'<I',1),'references':patch(16,'<I',1),'bins_bomb':patch(20,'<I',0xffffffff),'reserved_bin':patch(bpos,'<I',limit),'invalid_bin':patch(bpos,'<I',limit+2),'loffset_outside':patch(bpos+4,'<Q',(source0.stat().st_size+1)<<16),'chunks_bomb':patch(bpos+12,'<I',0xffffffff),'chunk_outside':patch(chunk,'<Q',(source0.stat().st_size+1)<<16),'compressed_midblock':patch(chunk,'<Q',1<<16),'inner_overrun':patch(chunk,'<Q',(start&~65535)|65535),'header_chunk':patch(chunk,'<Q',0),'reversed_chunk':patch(chunk+8,'<Q',start),'midrecord_end':patch(chunk+8,'<Q',start+5),'truncation':raw[:-10],'trailing':raw+b'x'}
cases['duplicate_bin']=patch(fields[1][0],'<I',fields[0][1])
metadata=next(pos for pos,bid,nc in fields if bid==limit+1);cases['metadata_shape']=patch(metadata+12,'<I',1)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));report=[]
def run(name,data):
 source=work/(name+'.bam');shutil.copyfile(source0,source);pathlib.Path(str(source)+'.csi').write_bytes(data);out=work/(name+'.out');out.write_bytes(b'old\n');r=subprocess.run([binary,'CountReads','-I',str(source),'-L','chr1','-O',str(out)],capture_output=True,timeout=30);good=r.returncode!=0 and not r.stdout and out.read_bytes()==b'old\n';report.append(dict(case=name,exit=r.returncode,output_preserved=out.read_bytes()==b'old\n',**{'pass':good}));assert good,(name,r.returncode,r.stderr)
for name,data in cases.items():run(name,bgzf(data))
crc=bytearray(compressed);first_size=struct.unpack_from('<H',crc,16)[0]+1;crc[first_size-8]^=1;run('gzip_crc',bytes(crc))
run('gzip_truncated',compressed[:-29]);broken=bytearray(compressed);broken[18]^=255;run('gzip_corrupt',bytes(broken));run('inflation_budget',bgzf(b'\0'*(64*1024*1024+1)))
run('ordinary_gzip',gzip.compress(raw,mtime=0))
for kind in ['both_formats','both_csi_names']:
 source=work/(kind+'.bam');shutil.copyfile(source0,source);pathlib.Path(str(source)+'.csi').write_bytes(compressed)
 other=pathlib.Path(str(source)+'.bai') if kind=='both_formats' else source.with_suffix('.csi');other.write_bytes(compressed)
 out=work/(kind+'.out');out.write_bytes(b'old\n');r=subprocess.run([binary,'CountReads','-I',str(source),'-L','chr1','-O',str(out)],capture_output=True);good=r.returncode==2 and out.read_bytes()==b'old\n';report.append(dict(case=kind,exit=r.returncode,output_preserved=True,**{'pass':good}));assert good
(root/'docs/csi-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(len(report),'CSI safety checks passed')
