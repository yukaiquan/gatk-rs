#!/usr/bin/env python3
"""Diagnostic-only original QNAME collision/overlap cleanup investigation."""
import argparse,pathlib,json,hashlib,subprocess,concurrent.futures
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--cohort',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';ref=a.cohort.resolve()/'n3_c2/ref.fa';genome=''.join(x for x in ref.read_text().splitlines() if not x.startswith('>'));pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==pin
EX=R/'target/debug/examples/paired_annotation_dev';reports=[];guards=[]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(cmd):
 q=subprocess.run(list(map(str,cmd)),text=True,capture_output=True,timeout=180);assert q.returncode==0,q.stderr[-2000:];return q.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',O,R/'tests/oracles/CrossRgCleanupProbe.java'])
def rows(p):return [x for x in p.read_text().splitlines() if not x.startswith('#')]
def at600(rs):
 for line in rs:
  f=line.split('\t');end=next((int(x[4:]) for x in f[7].split(';') if x.startswith('END=')),int(f[1]))
  if int(f[1])<=600<=end:return f,dict(zip(f[8].split(':'),f[9].split(':')))
 raise AssertionError('no position600')
for sample in ['Z','M']:
 source=F/'alias-groups'/(sample+'.bam');original=F/'alias-groups'/(sample+'.original.g.vcf');beforehash=sha(source);jobs=[]
 for mode in ['unique-qname','swap-rg-labels','q20']:
  d=O/(sample+'-'+mode);d.mkdir();b=d/'reads.bam';g=d/'original.g.vcf'
  with pysam.AlignmentFile(str(source),'rb') as src:rs=list(src);h=src.header
  for r in rs:
   if mode=='unique-qname':r.query_name=r.get_tag('RG')+'_'+r.query_name
   elif mode=='swap-rg-labels':r.set_tag('RG','s' if r.get_tag('RG')=='r' else 'r')
   else:r.query_qualities=[20]*r.query_length
  # These are distinct synthetic counterfactuals, never a runtime transformation.
  with pysam.AlignmentFile(str(b),'wb',header=h) as dst:
   for r in rs:dst.write(r)
  pysam.index(str(b));jobs.append((mode,b,g))
 def oracle(job):
  mode,b,g=job;run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',ref,'-I',b,'-L','chr1:301-750','-ERC','GVCF','-O',g])
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(oracle,jobs))
 for mode,b,g in [('unchanged',source,original),*jobs]:
  trace=run(['java','-XX:-UsePerfData','-cp',f'{O}:{J}','org.broadinstitute.hellbender.tools.walkers.haplotypecaller.CrossRgCleanupProbe',b,600,genome[599]]).splitlines();prior=next(x.split('\t') for x in trace if x.startswith('BEFORE'));after=next(x.split('\t') for x in trace if x.startswith('AFTER'));pairs=[x for x in trace if x.startswith('PAIR')];rs=rows(g);f,fields=at600(rs);pl=lambda s:[int(x) for x in s.strip('[]').split(',')];assert pl(after[2])==list(map(int,fields['PL'].split(',')))
  if mode=='unique-qname':assert not pairs and prior==['BEFORE',*after[1:]] and rs==rows(F/'mixed-strand'/(sample+'.original.g.vcf'))
  else:assert len(pairs)==12 and after[1]=='{20=24}'
  if mode=='swap-rg-labels':assert rs==rows(original)
  if mode=='q20':assert prior[1:]==after[1:]
  if mode=='unchanged':assert prior[2]!=after[2]
  q=subprocess.run(list(map(str,[EX,b,ref,'chr1:301-750'])),env={'PATH':''},capture_output=True,text=True);assert q.returncode==2 and not q.stdout and 'one read group' in q.stderr;guards.append({'sample':sample,'mode':mode,'error':q.stderr.strip()})
  reports.append({'sample':sample,'mode':mode,'bam_sha256':sha(b),'original_sha256':sha(g),'trace':trace,'original_rows':rs,'block600':f,'after_cleanup_pl_matches_original_block':True});print(sample,mode,prior[1:],after[1:],flush=True)
 assert sha(source)==beforehash
# Capture the actual pinned bytecode call chain, without interpreting source guesses.
bytecode={}
for name in ['org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils','org.broadinstitute.hellbender.utils.fragments.FragmentCollection','org.broadinstitute.hellbender.utils.fragments.FragmentUtils']:
 text=run(['java','-XX:-UsePerfData','-m','jdk.jdeps/com.sun.tools.javap.Main','-c','-private','-classpath',J,name]);file=O/(name.split('.')[-1]+'.javap');file.write_text(text);bytecode[name]=sha(file)
(O/'results.json').write_text(json.dumps({'jar_sha256':pin,'reports':reports,'guards':guards,'bytecode_sha256':bytecode,'rust_runtime_changed':False,'paired_writer_enabled':False,'joint_enabled':False},indent=2)+'\n');print('PASS',len(reports),'original/probe comparisons',len(guards),'unchanged rejection checks')
