#!/usr/bin/env python3
"""Synthetic single-M partial reads: original clipping/components and native index audit."""
import hashlib,json,pathlib,subprocess
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/bam-partial-vcf';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-3000:]}')
 return p.stdout
sources=['BamVcfInputProbe','ExperimentalVcfProbe','AssemblyPathsProbe','PairHMMProbe','CandidateEventsProbe','DiploidGenotypeProbe','ReadClippingProbe','CallerQualityProbe']
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W]+[R/f'tests/oracles/{s}.java' for s in sources])
b=run([R/'scripts/cargo-local','build','--release','--locked','--examples','--message-format=json']);bins={x['target']['name']:x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable')};binary=bins['bam_experimental_vcf']
def java(name):return ['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.'+name]
gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',J];py=R/'upstream/csi-oracle-venv/bin/python'
ref='AACGTTGCACTGATCGATGCTACGA';genome='C'*100+ref+'G'*875
# Original coordinates/CIGAR/all four quality stages/EXACT HMM, both orientations in Java.
rows=[]
for start in [95,100,101,105,110,120,125]:
 for length in [8,16,25,35]:
  if start+length-1<101:continue
  bases=genome[start-1:start+length-1];q=lambda offset:','.join(str(20+(i+offset)%30) for i in range(length))
  rows.append(f'{length}M\t{start}\t{bases}\t{q(0)}\t{q(3)}\t{q(7)}\t30\t{ref}')
payload='\n'.join(rows)+'\n';expected=run(java('utils.pairhmm.ReadClippingProbe')+[101,125],payload).splitlines();actual=run([bins['read_clipping'],101,125],payload).splitlines();assert len(actual)==len(expected)
for a,e in zip(actual,expected):
 a=a.split('\t');e=e.split('\t');assert a[:-1]==e[:-1] and abs(float(a[-1])-float(e[-1]))<1e-10,(a,e)
text='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:syn\tLN:1000\n@RG\tID:r\tSM:sample_A\n';h=header(text,(('syn',1000),))
alts={'snp':(ref[:11]+'A'+ref[12:],((25,0),)),'insertion':(ref[:11]+'AA'+ref[11:],((11,0),(2,1),(14,0))),'deletion':(ref[:11]+ref[12:],((11,0),(1,2),(13,0)))}
patterns={'left':(96,20),'right':(110,22),'inside':(105,17),'both':(96,35),'partial-alt':(103,21)}
policy='##gatk_rust_bam_policy=Full_scan_single_M_partial_hard_clipped_unpaired_MAPQ20_BQ18_no_PCR_no_BI_BD_gap45_GCP10_raw_likelihoods\n'
indexpolicy='##gatk_rust_index_policy=Native_BAI_CSI_query_with_mandatory_full_scan_record_audit_no_speedup_claim\n'
flows=0;indexed=0
for kind,(alt,cigar) in alts.items():
 for i,(name,(start,length)) in enumerate(patterns.items()):
  if name=='partial-alt' and kind!='snp':continue
  folder=W/f'{kind}-{name}';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('syn',genome)])
  seq=genome[start-1:start+length-1];q=bytes(20+j%30 for j in range(length))
  recs=[(100,record(seq=ref,cigar=((25,0),),pos=100,name='ref')),(100,record(seq=alt,cigar=cigar,pos=100,name='alt')),(start-1,record(seq=seq,cigar=((length,0),),pos=start-1,name='partial',flag=16 if i%2 else 0,qual=q))]
  if name=='partial-alt':
   recs=[recs[0],(102,record(seq=alt[2:23],cigar=((21,0),),pos=102,name='partial_alternate'))]
  bam.write_bytes(bgzf(h+b''.join(r for _,r in sorted(recs,key=lambda x:x[0])),31 if i%2 else 60000));args=[bam,fa,'syn',101,125,7]
  prepared=run(java('utils.pairhmm.BamVcfInputProbe')+args+['partial']).splitlines();sample,contiglen=prepared[0].split('\t');payload='\n'.join(prepared[1:])+'\n'
  native=run([binary]+args+['--partial-aligned']);assert native.replace(policy,'')==run([bins['experimental_vcf'],sample,contiglen],payload)
  out=folder/'result.vcf';out.write_text(native);decoded=run(java('utils.variant.ExperimentalVcfProbe')+[out]).strip().split('\t')
  f=prepared[1].split('\t');graph=run(java('tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe'),'\t'.join(f[2:])+'\n').strip();candidates=[s.rsplit(',',1)[0] for s in graph.split('\t')[2].split(';')]
  events=run(java('utils.haplotype.CandidateEventsProbe'),'\n'.join(f'syn\t101\t{ref}\t{c}' for c in candidates)+'\n').splitlines();groups=[0 if e=='.' else 1 for e in events];site=next(e for e in events if e!='.').split(',');reads=prepared[2:]
  values=list(map(float,run(java('utils.pairhmm.PairHMMProbe'),'\n'.join(c+'\t'+r for c in candidates for r in reads)+'\n').splitlines()));matrix=[values[j*len(reads):(j+1)*len(reads)] for j in range(len(candidates))]
  row=','.join(map(str,groups))+'\t'+';'.join(','.join(map(str,r)) for r in matrix)+'\n';gt=run(java('tools.walkers.genotyper.DiploidGenotypeProbe'),row).strip().split('\t');assert decoded==site+[sample,gt[3],gt[2],contiglen],(decoded,site,gt)
  for index in ['bai','csi']:
   side=pathlib.Path(str(bam)+'.'+index)
   if index=='bai':run(gatk+['BuildBamIndex','-I',bam,'-O',side])
   else:run([py,'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index("-c",sys.argv[1])',bam])
   assert run([binary]+args+['--indexed-audit','--partial-aligned']).replace(indexpolicy,'')==native;indexed+=1;side.unlink()
  flows+=1
# Explicit domain failures: no partial stdout; inputs remain unchanged.
folder=W/'failures';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('syn',genome)])
base=record(seq=ref,cigar=((25,0),),pos=100)+record(seq=alts['snp'][0],cigar=((25,0),),pos=100)
cases={'short':record(seq=ref[-7:],cigar=((7,0),),pos=118),'partial_indel':record(seq=ref[:20],cigar=((10,0),(1,1),(9,0)),pos=104),'softclip':record(seq=ref,cigar=((1,4),(24,0)),pos=104),'paired':record(seq=ref[:20],cigar=((20,0),),pos=104,flag=1),'low_quality':record(seq=ref[:20],cigar=((20,0),),pos=104,qual=bytes([17]*20))}
for name,rec in cases.items():
 bam.write_bytes(bgzf(h+base+rec));before={p.name:p.read_bytes() for p in folder.iterdir()};p=proc([binary,bam,fa,'syn',101,125,7,'--partial-aligned']);assert p.returncode==2 and not p.stdout,(name,p);assert {p.name:p.read_bytes() for p in folder.iterdir()}==before
summary={'stage':78,'original_clip_coordinate_CIGAR_quality_likelihood_profiles':len(rows),'original_component_VCF_flows':flows,'BAI_CSI_scan_equivalence_flows':indexed,'failure_preservation_cases':len(cases),'scope':'single-M partial reads, explicit hard clipping; independent original components, not complete HaplotypeCaller'}
(R/'docs/bam-partial-vcf-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
