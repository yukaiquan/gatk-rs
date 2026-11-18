#!/usr/bin/env python3
import concurrent.futures,hashlib,json,pathlib,struct,subprocess
from bam_fixtures import TEXT,header,bgzf,record
from fasta_fixtures import write_reference
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/pileup';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def paired(flag,pos,mate,tlen):
 r=bytearray(record(flag=flag,pos=pos));r[24:36]=struct.pack('<iii',0,mate,tlen);return bytes(r)
cases=[('basic',record(),True),('no_reference',record(),False),('empty',b'',True),('overlap',record()+record(seq='TGCA',pos=12,qual=bytes([0,1,20,40])),True),('ties',record()+record(seq='NNNN'),True),('reverse',record(flag=16,seq='TGCA'),True),('insertion',record(cigar=((2,0),(1,1),(1,0))),True),('deletion',record(cigar=((2,0),(2,2),(2,0))),True),('deletion_with_base',record(cigar=((2,0),(2,2),(2,0)))+record(pos=12),True),('soft_clip',record(cigar=((1,4),(3,0))),True),('hard_pad',record(cigar=((1,5),(2,0),(1,6),(2,0))),True),('equal_mismatch',record(cigar=((2,7),(2,8))),True),('ambiguous',record(seq='=NRY'),True),('filters',record(flag=1024)+record(flag=256)+record(flag=512)+record(flag=4,ref=-1,pos=-1,cigar=())+record(flag=2048),True),('missing_qualities',record(qual=bytes([255]*4)),True),('missing_rg',record(aux=b''),True),('skip_filtered',record(cigar=((2,0),(3,3),(2,0))),True),('forward_adapter',paired(1|32,10,11,2),True),('reverse_adapter',paired(1|16,10,12,-2),True),('large_insert',paired(1|32,10,11,101),True),('negative_forward_insert',paired(1|32,10,12,-2),True),('leading_insertion',record(cigar=((1,1),(3,0))),True),('leading_deletion',record(cigar=((2,2),(4,0))),True),('trailing_deletion',record(cigar=((4,0),(2,2))),True)]
cases += [('two_read_groups',record(aux=b'RGZs\0')+record(),True),('soft_only',record(cigar=((4,4),)),True),('quality_extremes',record(qual=bytes([0,1,92,93])),True)]
def run(c):
 name,records,with_ref=c;d=work/name;d.mkdir(exist_ok=True);source=d/'input.bam';source.write_bytes(bgzf(header(TEXT.replace('SO:unsorted','SO:coordinate')+('@RG\tID:s\tSM:sample\n' if name=='two_read_groups' else ''))+records,17));ref=d/'ref.fa';write_reference(ref,[('chr1','acgtNRYswkmBDHV'+'ACGT'*246+'A')]);assert len('acgtNRYswkmBDHV'+'ACGT'*246+'A')==1000
 rows=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=d/(engine+'.txt');out.unlink(missing_ok=True);r=subprocess.run(cmd+['Pileup','-I',str(source),'-O',str(out)]+(['-R',str(ref)] if with_ref else []),capture_output=True,timeout=90);(d/(engine+'.stderr')).write_bytes(r.stderr);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text() if out.exists() else None))
 protected=None
 if name in ['leading_deletion','trailing_deletion']:
  out=d/'protected.txt';out.write_bytes(b'old\n');r=subprocess.run([binary,'Pileup','-I',str(source),'-O',str(out),'-R',str(ref)],capture_output=True);protected=r.returncode==2 and out.read_bytes()==b'old\n';good=all(x['exit']==2 and not x['stdout'] for x in rows) and rows[1]['output'] is None and protected
 else:good=all(x['exit']==0 and not x['stdout'] and x['output'] is not None for x in rows) and rows[0]['output']==rows[1]['output']
 print(name,good,flush=True);return dict(case=name,results=rows,output_preserved=protected,classification='protected_error_output_difference' if protected else 'exact',**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,cases))
(root/'docs/pileup-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
