#!/usr/bin/env python3
"""Whole-file BAM traversal and GATK default read filter comparisons."""
import concurrent.futures,hashlib,json,pathlib,struct,subprocess
from bam_fixtures import header,bgzf,TEXT,record,block
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/bam-count';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
cases=[]
def add(name,records,count,**kw):cases.append(dict(name=name,records=records,count=count,**kw))
add('empty',b'',0);add('mapped',record(),1);add('many',record()*500,500);add('unmapped',record(flag=4,ref=-1,pos=-1,cigar=()),1)
for name,flag in [('duplicate',1024),('secondary',256),('supplementary',2048),('qcfail',512)]:add(name,record(flag=flag),1)
add('no_rg',record(aux=b''),0);add('unknown_rg',record(aux=b'RGZunknown\0'),1);add('no_qualities',record(qual=bytes([255]*4)),0)
add('no_sequence',record(seq='',cigar=()),0);add('cigar_mismatch',record(cigar=((3,0),)),0)
add('skipped_region',record(cigar=((2,0),(10,3),(2,0))),0)
add('insertion',record(cigar=((2,0),(1,1),(1,0))),1)
add('deletion',record(cigar=((2,0),(10,2),(2,0))),1)
add('soft_clip',record(cigar=((1,4),(3,0))),1)
add('hard_clip_padding',record(cigar=((2,5),(4,0),(1,6))),1)
add('equals_mismatch',record(cigar=((2,7),(2,8))),1)
add('beyond_reference_start',record(pos=1000),0);add('beyond_reference_end',record(pos=998),1)
add('position_missing',record(pos=-1),1);add('ref_missing',record(ref=-1),1)
add('split_members',record()*4,4,chunk=7)
aux=b'RGZr\0'+b'AAAX'+b'ABc'+struct.pack('<b',-1)+b'ACC'+bytes([200])+b'ADs'+struct.pack('<h',-200)+b'AES'+struct.pack('<H',40000)+b'AFi'+struct.pack('<i',-100000)+b'AGI'+struct.pack('<I',4000000000)+b'AHf'+struct.pack('<f',0.5)+b'AIZtext\0'+b'AJH0AFF\0'+b'AKBi'+struct.pack('<i3i',3,1,2,3)
add('aux_types',record(aux=aux),1);add('missing_header_rg',record(),1,text=TEXT.replace('@RG\tID:r\tSM:sample\n',''))
add('empty_embedded_member',record()*2,2,embedded=True)
def run(c):
 name=c['name'];raw=header(c.get('text',TEXT))+c['records'];payload=bgzf(raw,c.get('chunk',60000))
 if c.get('embedded'):payload=block(raw[:20])+block(b'')+bgzf(raw[20:])
 source=work/(name+'.bam');source.write_bytes(payload);results=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+['CountReads','-I',str(source),'-O',str(out)],capture_output=True,timeout=90);(work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr);results.append(dict(engine=engine,exit=r.returncode,output=out.read_text() if out.exists() else None,stdout=r.stdout.decode()))
 good=all(r['exit']==0 and r['output']==str(c['count']) and r['stdout']==f"Tool returned:\n{c['count']}\n" for r in results);print(name,good,flush=True);return dict(case=name,results=results,**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,cases))
(root/'docs/bam-count-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
