#!/usr/bin/env python3
"""Indexed Pileup clips loci, not only reads; compare native BAI/CSI with GATK."""
import concurrent.futures,hashlib,json,pathlib,shutil,subprocess
from fasta_fixtures import write_reference
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/pileup-indexed';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
ref=work/'ref.fa';write_reference(ref,[('chr1','ACGT'*25000),('chr2','TGCA'*250)])
bed=work/'regions.bed';bed.write_text('chr1\t40000\t40002\nchr1\t69998\t70000\nchr2\t10\t12\n');empty=work/'empty.bed';empty.write_text('');ilist=work/'regions.interval_list';ilist.write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chr2\tLN:1000\nchr1\t40001\t40002\t+\ta\nchr2\t11\t12\t+\tb\n')
cases=[('point',['chr1:1-1'],False),('reference_point',['chr1:1-3'],True),('deletion',['chr1:150-152'],True),('deletion_edges',['chr1:109-112'],False),('cross_window',['chr1:16384-16385'],True),('identical_reads',['chr1:17001-17004'],False),('long_middle',['chr1:50000-50002'],True),('disjoint_same_read',['chr1:40001-40002','chr1:69999-70000'],False),('overlap',['chr1:40001-40005','chr1:40003-40007'],True),('duplicate',['chr1:16384-16385']*2,False),('empty',['chr1:90000-90001'],True),('placed_unmapped',['chr1:70001-70001'],False),('dictionary_order',['chr2','chr1:1-1'],True),('bed',[str(bed)],False),('interval_list',[str(ilist)],True),('empty_bed',[str(empty)],False)]
jobs=[]
for kind in ['bai','csi']:
 for blocks in ['small_blocks','large_blocks']:
  name=kind+'_'+blocks;source=work/(name+'.bam');shutil.copyfile(root/('tests/work/bai/'+blocks+'.bam'),source)
  if kind=='bai':shutil.copyfile(root/('tests/work/bai/'+blocks+'.bam.bai'),str(source)+'.bai')
  else:
   r=subprocess.run([str(root/'upstream/csi-oracle-venv/bin/python'),'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index("-c",sys.argv[1])',str(source)],capture_output=True,timeout=90);assert r.returncode==0,r.stderr
  jobs.extend((name+'_'+n,source,regions,with_ref) for n,regions,with_ref in cases)
source=work/'long_contig.bam';shutil.copyfile(root/'tests/work/csi/long_contig.bam',source);shutil.copyfile(root/'tests/work/csi/long_contig.bam.csi',str(source)+'.csi');jobs.extend((n,source,regions,False) for n,regions in [('csi_above_bai',['chr1:600000001-600000007']),('csi_long_overlap',['chr1:600000001-600000004','chr1:600000003-600000007'])])
def run(job):
 name,source,regions,with_ref=job;args=[x for region in regions for x in ['-L',region]]+(['-R',str(ref)] if with_ref else []);rows=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=work/(name+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+['Pileup','-I',str(source),'-O',str(out)]+args,capture_output=True,timeout=90);(work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr);data=out.read_bytes() if out.exists() else None;rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),bytes=len(data) if data is not None else None,lines=data.count(b'\n') if data is not None else None,sha256=hashlib.sha256(data).hexdigest() if data is not None else None))
 protected=None
 if name.endswith('_empty_bed'):
  out=work/(name+'.protected');out.write_bytes(b'old\n');r=subprocess.run([binary,'Pileup','-I',str(source),'-O',str(out)]+args,capture_output=True);protected=r.returncode==3 and out.read_bytes()==b'old\n'
  good=all(r['exit']==3 and not r['stdout'] for r in rows) and rows[0]['bytes']==0 and rows[1]['bytes'] is None and protected
 else:good=all(r['exit']==0 and not r['stdout'] and r['bytes'] is not None for r in rows) and rows[0]['sha256']==rows[1]['sha256']
 print(name,good,flush=True);return dict(case=name,results=rows,output_preserved=protected,classification='protected_error_output_difference' if protected else 'exact',**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,jobs))
(root/'docs/pileup-indexed-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
