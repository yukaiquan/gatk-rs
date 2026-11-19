#!/usr/bin/env python3
"""Synthetic retained internal-indel partial reads: original clipping/components and native index audit."""
import hashlib,json,pathlib,subprocess
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/bam-paired-vcf';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-3000:]}')
 return p.stdout
sources=['PairedVcfInputProbe','ExperimentalVcfProbe','AssemblyPathsProbe','PairHMMProbe','CandidateEventsProbe','DiploidGenotypeProbe','ReadClippingProbe','CallerQualityProbe']
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W]+[R/f'tests/oracles/{s}.java' for s in sources])
b=run([R/'scripts/cargo-local','build','--release','--locked','--examples','--message-format=json']);bins={x['target']['name']:x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable')};binary=bins['bam_experimental_vcf']
def java(name):return ['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.'+name]
gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',J];py=R/'upstream/csi-oracle-venv/bin/python'
ref='AACGTTGCACTGATCGATGCTACGA';genome='C'*100+ref+'G'*875
text='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:syn\tLN:1000\n@RG\tID:r\tSM:sample_A\n@RG\tID:s\tSM:sample_A\n';h=header(text,(('syn',1000),))
import struct
alt=ref[:11]+'A'+ref[12:]
def rec(seq=ref,role=1,name='pair',rg='r',pos=100,mate=100,mapq=60,extra=0):
 d=bytearray(record(name=name,flag=(99 if role==1 else 147)|extra,pos=pos,seq=seq,cigar=((25,0),),aux=b'RGZ'+rg.encode()+b'\0'));struct.pack_into('<ii',d,24,0,mate);d[13]=mapq;return bytes(d)
policy='##gatk_rust_bam_policy=Full_scan_exact_span_paired_overlap_Q20_conflict0_pre_BQ18_MAPQ20_gap45_GCP10_no_PCR_indel_adjustment_raw_likelihoods\n'
indexpolicy='##gatk_rust_index_policy=Native_BAI_CSI_query_with_mandatory_full_scan_record_audit_no_speedup_claim\n'
flows=0;indexed=0
for kind in ['concordant','conflict','RG_collision']:
 for split in [False,True]:
  folder=W/f'{kind}-{split}';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('syn',genome)])
  mq=20 if split else 60
  records=[rec(role=1,name='ref',mapq=mq),rec(role=2,name='ref',mapq=mq),rec(alt,1,'alt',mapq=mq),rec(alt,2,'alt',mapq=mq)]
  if kind=='conflict':records=[rec(mapq=mq),rec(alt,2,mapq=mq)]
  if kind=='RG_collision':records=[rec(role=1,mapq=mq),rec(role=2,mapq=mq),rec(alt,1,rg='s',mapq=mq),rec(alt,2,rg='s',mapq=mq)]
  if split:records.reverse()
  bam.write_bytes(bgzf(h+b''.join(records),31 if split else 60000));args=[bam,fa,'syn',101,125,7]
  prepared=run(java('utils.pairhmm.PairedVcfInputProbe')+args).splitlines();sample,contiglen=prepared[0].split('\t');payload='\n'.join(prepared[1:])+'\n'
  assert run([binary]+args+['--paired-overlap','--paired-evidence'])=='\n'.join(prepared)+'\n'
  native=run([binary]+args+['--paired-overlap']);assert native.replace(policy,'')==run([bins['experimental_vcf'],sample,contiglen],payload)
  out=folder/'result.vcf';out.write_text(native);decoded=run(java('utils.variant.ExperimentalVcfProbe')+[out]).strip().split('\t')
  f=prepared[1].split('\t');graph=run(java('tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe'),'\t'.join(f[2:])+'\n').strip();candidates=[s.rsplit(',',1)[0] for s in graph.split('\t')[2].split(';')]
  events=run(java('utils.haplotype.CandidateEventsProbe'),'\n'.join(f'syn\t101\t{ref}\t{c}' for c in candidates)+'\n').splitlines();groups=[0 if e=='.' else 1 for e in events];site=next(e for e in events if e!='.').split(',');reads=prepared[2:]
  values=list(map(float,run(java('utils.pairhmm.PairHMMProbe'),'\n'.join(c+'\t'+r for c in candidates for r in reads)+'\n').splitlines()));matrix=[values[j*len(reads):(j+1)*len(reads)] for j in range(len(candidates))]
  row=','.join(map(str,groups))+'\t'+';'.join(','.join(map(str,r)) for r in matrix)+'\n';gt=run(java('tools.walkers.genotyper.DiploidGenotypeProbe'),row).strip().split('\t');assert decoded==site+[sample,gt[3],gt[2],contiglen],(decoded,site,gt)
  for index in ['bai','csi']:
   side=pathlib.Path(str(bam)+'.'+index)
   if index=='bai':run(gatk+['BuildBamIndex','-I',bam,'-O',side])
   else:run([py,'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index("-c",sys.argv[1])',bam])
   assert run([binary]+args+['--indexed-audit','--paired-overlap']).replace(indexpolicy,'')==native;indexed+=1;side.unlink()
  flows+=1
folder=W/'failures';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('syn',genome)])
cases={'orphan':h+rec(),'filtered_mate':h+rec()+rec(alt,2,mapq=0),'duplicate_marked_mate':h+rec()+rec(alt,2,extra=1024),'outside_mate':h+rec(mate=130)+rec(alt,2,pos=130,mate=100),'partial_mate':h+rec(mate=101)+rec(alt,2,pos=101,mate=100),'same_role':h+rec()+rec(alt,1),'third_primary':h+rec()+rec(alt,2)+rec(),'RG_orphans':h+rec()+rec(alt,2,rg='s'),'unpaired':h+record(seq=ref,cigar=((25,0),),pos=100),'unknown_RG':h+rec(rg='x'),'nonreciprocal':h+rec(mate=99)+rec(alt,2)}
failures=0
for name,data in cases.items():
 bam.write_bytes(bgzf(data));before={p.name:p.read_bytes() for p in folder.iterdir()}
 for flags in [['--paired-overlap'],['--paired-overlap','--paired-evidence']]:
  p=proc([binary,bam,fa,'syn',101,125,7]+flags);assert p.returncode==2 and not p.stdout,(name,p)
 assert {p.name:p.read_bytes() for p in folder.iterdir()}==before;failures+=1
# A valid complete pair plus a truncated late record must not emit evidence or VCF.
from bam_fixtures import block
bam.write_bytes(bgzf(h+rec()+rec(alt,2))+block(b'\1\2'))
p=proc([binary,bam,fa,'syn',101,125,7,'--paired-overlap']);assert p.returncode==2 and not p.stdout;failures+=1
bam=W/'conflict-False/reads.bam';fa=W/'conflict-False/ref.fa';U=lambda n:struct.pack('<I',n);indexfail=0
for kind,empty in [('bai',b'BAI\1'+U(1)+U(0)+U(0)),('csi',b'CSI\1'+U(14)+U(5)+U(0)+U(1)+U(0))]:
 side=pathlib.Path(str(bam)+'.'+kind)
 for data in [empty,b'broken']:
  side.write_bytes(data);p=proc([binary,bam,fa,'syn',101,125,7,'--paired-overlap','--indexed-audit']);assert p.returncode==2 and not p.stdout;indexfail+=1
 side.unlink()
summary={'stage':82,'original_prepared_quality_and_VCF_profiles':flows,'BAI_CSI_scan_profiles':indexed,'paired_guard_and_late_failure_cases':failures,'index_failure_cases':indexfail,'scope':'explicit exact-span complete single-M pairs, per-RG original overlap Q20/conflict0 then cap/EXACT components; not complete paired HaplotypeCaller'}
(R/'docs/bam-paired-vcf-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
