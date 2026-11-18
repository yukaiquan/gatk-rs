#!/usr/bin/env python3
"""Native CSI versus pinned GATK, using independent samtools-generated indexes.
Test-only pysam 0.23.3 (samtools 1.21) is isolated in upstream/csi-oracle-venv.
Requires bai_differential.py fixtures and the pinned real upstream BAM.
"""
import concurrent.futures,gzip,hashlib,json,pathlib,shutil,struct,subprocess
from bam_fixtures import header,bgzf,record
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/csi';work.mkdir(parents=True,exist_ok=True)
python=root/'upstream/csi-oracle-venv/bin/python'
assert subprocess.check_output([str(python),'-c','import pysam;print(pysam.__version__,pysam.__samtools_version__)'],text=True).strip()=='0.23.3 1.21'
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
base_cases=[('first',['chr1:1-1'],1),('deletion',['chr1:150-150'],1),('window_cross',['chr1:16384-16385'],1),('identical_physical_reads',['chr1:17001-17004'],2),('long_middle',['chr1:50000-50000'],1),('long_both_ends',['chr1:40001-40002','chr1:69999-70000'],1),('overlap',['chr1:1-17004','chr1:16001-18000'],5),('duplicate',['chr1:16384-16385']*2,1),('whole',['chr1'],7),('second',['chr2'],1),('empty',['chr1:90000-90001'],0),('placed_unmapped',['chr1:70001-70001'],1),('reverse',['chr2','chr1:1-1'],2)]
jobs=[];geometries=[]
def index(source,shift,stem=False):
 for ext in ['bai','csi']:
  pathlib.Path(str(source)+'.'+ext).unlink(missing_ok=True);source.with_suffix('.'+ext).unlink(missing_ok=True)
 subprocess.run([str(python),'-c','import pysam,sys;pysam.index("-c","-m",sys.argv[2],sys.argv[1])',str(source),str(shift)],check=True,capture_output=True)
 adjacent=pathlib.Path(str(source)+'.csi');data=gzip.decompress(adjacent.read_bytes());ms,depth,aux=struct.unpack_from('<iii',data,4);geometries.append(dict(input=source.name,min_shift=ms,depth=depth,aux_length=aux,index_sha256=hashlib.sha256(adjacent.read_bytes()).hexdigest()))
 if stem:adjacent.rename(source.with_suffix('.csi'))
for name,block,shift,stem in [('small_m10','small_blocks',10,False),('small_m14','small_blocks',14,True),('large_m17','large_blocks',17,False)]:
 source=work/(name+'.bam');shutil.copyfile(root/('tests/work/bai/'+block+'.bam'),source);index(source,shift,stem)
 jobs.extend((name+'_'+n,source,regions,expected) for n,regions,expected in base_cases)
# A CSI-specific coordinate beyond BAI's 512 MiB span, without a giant BAM.
source=work/'long_contig.bam';text='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:700000000\n@RG\tID:r\tSM:sample\n';source.write_bytes(bgzf(header(text,[('chr1',700000000)])+record(pos=10)+record(pos=600000000)+record(pos=600000003),70));index(source,14)
for n,regions,expected in [('above_bai',['chr1:600000001-600000007'],2),('overlap',['chr1:600000001-600000004','chr1:600000003-600000007'],2),('duplicate',['chr1:600000001-600000007']*2,2),('whole',['chr1'],3),('empty',['chr1:699999999-700000000'],0)]:jobs.append(('long_'+n,source,regions,expected))
meta=json.loads((root/'docs/pileup-real-source.json').read_text());original=root/meta['local_path'];assert hashlib.sha256(original.read_bytes()).hexdigest()==meta['sha256'];source=work/'real.bam';shutil.copyfile(original,source);index(source,14)
for n,regions in [('whole',['chr1']),('overlap',['chr1:1-500','chr1:400-1000']),('empty',['chrM']),('point',['chr1:100-100']),('duplicate',['chr1','chr1'])]:jobs.append(('real_'+n,source,regions,None))
def run(item):
 name,source,regions,expected=item;args=[arg for region in regions for arg in ['-L',region]];rows=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=work/(name+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+['CountReads','-I',str(source),'-O',str(out)]+args,capture_output=True,timeout=90);(work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text() if out.exists() else None))
 good=all(r['exit']==0 and r['output'] is not None for r in rows) and all(rows[0][k]==rows[1][k] for k in ['stdout','output']) and (expected is None or rows[1]['output']==str(expected));print(name,good,flush=True);return dict(case=name,results=rows,**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,jobs))
(root/'docs/csi-differential-results.json').write_text(json.dumps(dict(generator='pysam 0.23.3 / samtools 1.21',geometries=geometries,real_source_sha256=meta['sha256'],cases=report),indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
