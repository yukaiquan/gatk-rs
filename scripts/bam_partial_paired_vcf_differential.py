#!/usr/bin/env python3
"""Synthetic retained internal-indel partial reads: original clipping/components and native index audit."""
import hashlib,json,pathlib,subprocess
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/bam-partial-paired-vcf';W.mkdir(parents=True,exist_ok=True)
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
text='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:syn\tLN:1000\n@RG\tID:r\tSM:sample_A\n';h=header(text,(('syn',1000),))
import struct
altgenome=genome[:111]+'A'+genome[112:]
def rec(pos,length,mate,role=1,alt=False,tlen=0,name='pair'):
 seq=(altgenome if alt else genome)[pos:pos+length]
 d=bytearray(record(name=name,flag=99 if role==1 else 147,pos=pos,seq=seq,cigar=((length,0),),aux=b'RGZr\0'));struct.pack_into('<iii',d,24,0,mate,tlen);return bytes(d)
policy='##gatk_rust_bam_policy=Full_scan_paired_partial_clip_sort_overlap_Q20_conflict0_adapter_free_pre_BQ18_MAPQ20_gap45_GCP10_raw_likelihoods\n'
indexpolicy='##gatk_rust_index_policy=Native_BAI_CSI_query_with_mandatory_full_scan_record_audit_no_speedup_claim\n'
flows=0;indexed=0
for kind in ['overhang','contained','conflict','clipped_tie']:
 for split in [False,True]:
  folder=W/f'{kind}-{split}';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('syn',genome)])
  ap,an,bp,bn=(95,26,102,28) if kind!='contained' else (100,25,102,21)
  if kind=='clipped_tie':ap,an,bp,bn=95,35,97,33
  span=max(ap+an,bp+bn)-ap;tl=0 if split else span
  ar,br=(2,1) if kind=='clipped_tie' and split else (1,2)
  records=[rec(ap,an,bp,ar,kind!='conflict',tl),rec(bp,bn,ap,br,True,-tl)]
  bam.write_bytes(bgzf(h+b''.join(records),31 if split else 60000));args=[bam,fa,'syn',101,125,7]
  prepared=run(java('utils.pairhmm.PairedVcfInputProbe')+args+['partial']).splitlines();sample,contiglen=prepared[0].split('\t');payload='\n'.join(prepared[1:])+'\n'
  assert run([binary]+args+['--paired-partial','--paired-evidence'])=='\n'.join(prepared)+'\n'
  native=run([binary]+args+['--paired-partial']);assert native.replace(policy,'')==run([bins['experimental_vcf'],sample,contiglen],payload)
  out=folder/'result.vcf';out.write_text(native);decoded=run(java('utils.variant.ExperimentalVcfProbe')+[out]).strip().split('\t')
  f=prepared[1].split('\t');graph=run(java('tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe'),'\t'.join(f[2:])+'\n').strip();candidates=[s.rsplit(',',1)[0] for s in graph.split('\t')[2].split(';')]
  events=run(java('utils.haplotype.CandidateEventsProbe'),'\n'.join(f'syn\t101\t{ref}\t{c}' for c in candidates)+'\n').splitlines();groups=[0 if e=='.' else 1 for e in events];site=next(e for e in events if e!='.').split(',');reads=prepared[2:]
  values=list(map(float,run(java('utils.pairhmm.PairHMMProbe'),'\n'.join(c+'\t'+r for c in candidates for r in reads)+'\n').splitlines()));matrix=[values[j*len(reads):(j+1)*len(reads)] for j in range(len(candidates))]
  row=','.join(map(str,groups))+'\t'+';'.join(','.join(map(str,r)) for r in matrix)+'\n';gt=run(java('tools.walkers.genotyper.DiploidGenotypeProbe'),row).strip().split('\t');assert decoded==site+[sample,gt[3],gt[2],contiglen],(decoded,site,gt)
  for index in ['bai','csi']:
   side=pathlib.Path(str(bam)+'.'+index)
   if index=='bai':run(gatk+['BuildBamIndex','-I',bam,'-O',side])
   else:run([py,'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index("-c",sys.argv[1])',bam])
   assert run([binary]+args+['--indexed-audit','--paired-partial']).replace(indexpolicy,'')==native;indexed+=1;side.unlink()
  flows+=1
folder=W/'failures';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('syn',genome)])
cases={'outside_mate':h+rec(100,25,150,1,True)+rec(150,25,100,2),'orphan':h+rec(95,26,102,1,True),'short_retained':h+rec(90,15,102,1,True)+rec(102,28,90,2,True),'adapter_required':h+rec(95,26,102,1,True,10)+rec(102,28,95,2,True,-10),'nonoverlap_after_clip':h+rec(100,10,115,1,True)+rec(115,10,100,2,True),'nonreciprocal':h+rec(95,26,101,1,True)+rec(102,28,95,2,True)}
for name,data in cases.items():
 bam.write_bytes(bgzf(data));before=bam.read_bytes()
 for flags in [['--paired-partial'],['--paired-partial','--paired-evidence']]:
  p=proc([binary,bam,fa,'syn',101,125,7]+flags);assert p.returncode==2 and not p.stdout,(name,p)
 assert bam.read_bytes()==before
from bam_fixtures import block
bam.write_bytes(bgzf(h+rec(95,26,102,1,True)+rec(102,28,95,2,True))+block(b'\1\2'));p=proc([binary,bam,fa,'syn',101,125,7,'--paired-partial']);assert p.returncode==2 and not p.stdout
bam=W/'conflict-False/reads.bam';fa=W/'conflict-False/ref.fa';U=lambda n:struct.pack('<I',n);indexfail=0
for kind,empty in [('bai',b'BAI\1'+U(1)+U(0)+U(0)),('csi',b'CSI\1'+U(14)+U(5)+U(0)+U(1)+U(0))]:
 side=pathlib.Path(str(bam)+'.'+kind)
 for data in [empty,b'broken']:
  side.write_bytes(data);p=proc([binary,bam,fa,'syn',101,125,7,'--paired-partial','--indexed-audit']);assert p.returncode==2 and not p.stdout;indexfail+=1
 side.unlink()
# A valid index must preserve rejection when the actual mate lies outside the interval.
folder=W/'outside-index';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('syn',genome)])
bam.write_bytes(bgzf(cases['outside_mate']));outside_indexes=0
for kind in ['bai','csi']:
 side=pathlib.Path(str(bam)+'.'+kind)
 if kind=='bai':run(gatk+['BuildBamIndex','-I',bam,'-O',side])
 else:run([py,'-c','import pysam,sys;pysam.index("-c",sys.argv[1])',bam])
 p=proc([binary,bam,fa,'syn',101,125,7,'--paired-partial','--indexed-audit'])
 assert p.returncode==2 and not p.stdout and 'both selected mates required' in p.stderr,p
 side.unlink();outside_indexes+=1
summary={'stage':83,'original_clipped_sorted_quality_and_VCF_profiles':flows,'BAI_CSI_scan_profiles':indexed,'failure_cases':len(cases)+1,'index_failure_cases':indexfail,'valid_index_outside_mate_rejections':outside_indexes,'scope':'adapter-free overlapping retained single-M pairs; original clip-sort-adjust-cap components, not full HaplotypeCaller; outside mate rejected'}
(R/'docs/bam-partial-paired-vcf-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
