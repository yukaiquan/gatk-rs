#!/usr/bin/env python3
"""Synthetic real BAM/FASTA -> experimental VCF with original decoding and components."""
import hashlib,json,pathlib,subprocess
from bam_fixtures import header,record,bgzf,block
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/bam-experimental-vcf';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-3000:]}')
 return p.stdout
sources=['BamVcfInputProbe','ExperimentalVcfProbe','AssemblyPathsProbe','PairHMMProbe','CandidateEventsProbe','DiploidGenotypeProbe']
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W]+[R/f'tests/oracles/{s}.java' for s in sources])
b=run([R/'scripts/cargo-local','build','--release','--locked','--examples','--message-format=json']);bins={x['target']['name']:x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable')};binary=bins['bam_experimental_vcf']
def java(name):return ['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.'+name]
ref='AACGTTGCACTGATCGATGCTACGA';genome='A'*100+ref+'A'*875
text='@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:syn\tLN:1000\n@RG\tID:r\tSM:sample_A\n'
prefix=header(text,(('syn',1000),))
def rec(seq=ref,cigar=((25,0),),mapq=60,**kw):
 b=bytearray(record(seq=seq,cigar=cigar,pos=kw.pop('pos',100),**kw));b[13]=mapq;return bytes(b)
alts={'snp':(ref[:11]+'A'+ref[12:],((25,0),)),'insertion':(ref[:11]+'AA'+ref[11:],((11,0),(2,1),(14,0))),'deletion':(ref[:11]+ref[12:],((11,0),(1,2),(13,0)))}
flows=0;tables=0
for kind,(alt,cigar) in alts.items():
 for split in [False,True]:
  folder=W/(kind+('-split' if split else '-normal'));folder.mkdir(exist_ok=True);fasta=folder/'ref.fa';bam=folder/'reads.bam'
  write_reference(fasta,[('syn',genome)],width=7 if split else 60,newline=b'\r\n' if split else b'\n')
  mq=20 if split else 60
  selected=rec(name='reference',mapq=mq)+rec(alt,cigar,name='alternate',flag=16 if split else 0,mapq=mq)
  excluded=b''.join(rec(name='excluded'+str(flag),flag=flag) for flag in [256,512,1024,2048])+rec(name='low_mapq',mapq=0)+rec(name='no_mapq',mapq=255)+rec(name='outside',pos=300)
  bam.write_bytes(bgzf(prefix+selected+excluded,chunk=31 if split else 60000))
  args=[bam,fasta,'syn',101,125,7]
  prepared=run(java('utils.pairhmm.BamVcfInputProbe')+args).splitlines();sample,length=prepared[0].split('\t');payload='\n'.join(prepared[1:])+'\n'
  expected_vcf=run([bins['experimental_vcf'],sample,length],payload)
  native=run([binary]+args)
  policy='##gatk_rust_bam_policy=Full_scan_exact_span_unpaired_MAPQ20_BQ18_no_PCR_no_BI_BD_gap45_GCP10_raw_likelihoods\n'
  assert native.replace(policy,'')==expected_vcf
  out=folder/'result.vcf';out.write_text(native)
  decoded=run(java('utils.variant.ExperimentalVcfProbe')+[out]).strip().split('\t')
  # Independently calculate expected fields from original graph/events/HMM/genotype.
  f=prepared[1].split('\t');graph=run(java('tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe'),'\t'.join(f[2:])+'\n').strip()
  candidates=[s.rsplit(',',1)[0] for s in graph.split('\t')[2].split(';')]
  events=run(java('utils.haplotype.CandidateEventsProbe'),'\n'.join(f'syn\t101\t{ref}\t{c}' for c in candidates)+'\n').splitlines();groups=[0 if e=='.' else 1 for e in events];site=next(e for e in events if e!='.').split(',')
  reads=prepared[2:];values=list(map(float,run(java('utils.pairhmm.PairHMMProbe'),'\n'.join(c+'\t'+r for c in candidates for r in reads)+'\n').splitlines()))
  matrix=[values[i*len(reads):(i+1)*len(reads)] for i in range(len(candidates))]
  row=','.join(map(str,groups))+'\t'+';'.join(','.join(map(str,r)) for r in matrix)+'\n'
  gt=run(java('tools.walkers.genotyper.DiploidGenotypeProbe'),row).strip().split('\t');assert decoded==site+[sample,gt[3],gt[2],length],(decoded,site,gt)
  # Scanner intentionally does not consume sidecar indexes, even if present.
  pathlib.Path(str(bam)+'.bai').write_bytes(b'ignored in explicit full-scan mode');pathlib.Path(str(bam)+'.csi').write_bytes(b'ignored in explicit full-scan mode')
  assert run([binary]+args)==native
  flows+=1
  if not split:
   table=folder/'result.table';run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'VariantsToTable','-V',out,'-O',table,'-F','CHROM','-F','POS','-F','REF','-F','ALT','-GF','GT','-GF','PL']);fields=table.read_text().splitlines()[1].split('\t');assert fields[:4]==[site[0],site[1],site[3],site[4]] and fields[5]==gt[2];tables+=1
# Failure cases must leave inputs unchanged, stdout empty and create no temporary files.
fasta=W/'snp-normal/ref.fa';valid=prefix+rec()+rec(alts['snp'][0]);cases={
 'late_truncated':bgzf(valid)+block(b'\x01\x02'),
 'paired':bgzf(prefix+rec(flag=1)),
 'partial':bgzf(prefix+rec(pos=101)),
 'softclip':bgzf(prefix+rec('A'+ref,((1,4),(25,0)))),
 'hardclip':bgzf(prefix+rec(cigar=((1,5),(25,0)))),
 'low_bq':bgzf(prefix+rec(qual=bytes([17]*25))),
 'missing_bq':bgzf(prefix+rec(qual=bytes([255]*25))),
 'BI':bgzf(prefix+rec(aux=b'RGZr\0BIZ'+b'N'*25+b'\0')),
 'BD':bgzf(prefix+rec(aux=b'RGZr\0BDZ'+b'N'*25+b'\0')),
 'unknown_rg':bgzf(prefix+rec(aux=b'RGZother\0')),
 'ambiguous_base':bgzf(prefix+rec('N'+ref[1:])),
 'no_alt':bgzf(prefix+rec()),
 'many_reads':bgzf(prefix+rec()*129),
 'dict_mismatch':bgzf(header(text.replace('LN:1000','LN:999'),(('syn',999),))+rec()),
 'multi_sample':bgzf(header(text+'@RG\tID:s\tSM:other\n',(('syn',1000),))+rec()),
 'late_garbage':bgzf(valid)+b'garbage',
}
reasons={'paired':'unpaired','partial':'exact requested reference interval','softclip':'no clipping/skips','hardclip':'no clipping/skips','low_bq':'qualities 18..93','missing_bq':'malformed','BI':'BI/BD tagged qualities','BD':'BI/BD tagged qualities','unknown_rg':'unknown read group','ambiguous_base':'selected bases','no_alt':'no alternate candidate event','many_reads':'selected read budget','dict_mismatch':'dictionaries','multi_sample':'multiple samples'}
failures=0
for name,data in cases.items():
 folder=W/('bad-'+name);folder.mkdir(exist_ok=True);bam=folder/'input.bam';bam.write_bytes(data);before={p.name:p.read_bytes() for p in folder.iterdir()}
 p=proc([binary,bam,fasta,'syn',101,125,7]);assert p.returncode==2 and not p.stdout,(name,p)
 if name in reasons:assert reasons[name] in p.stderr,(name,p.stderr)
 assert {p.name:p.read_bytes() for p in folder.iterdir()}==before,name;failures+=1
for name in ['missing-fai','stale-fai']:
 folder=W/name;folder.mkdir(exist_ok=True);fa=folder/'ref.fa';write_reference(fa,[('syn',genome)])
 if name=='missing-fai':pathlib.Path(str(fa)+'.fai').unlink()
 else:pathlib.Path(str(fa)+'.fai').write_text('syn\t1000\t0\t7\t8\n')
 before={p.name:p.read_bytes() for p in folder.iterdir()};p=proc([binary,W/'snp-normal/reads.bam',fa,'syn',101,125,7]);assert p.returncode==2 and not p.stdout;assert {p.name:p.read_bytes() for p in folder.iterdir()}==before;failures+=1
summary={'stage':76,'BAM_FASTA_original_component_flows':flows,'independent_HTSJDK_VCF_reads':flows,'GATK_VariantsToTable_reads':tables,'sidecar_independence_checks':flows,'failure_input_preservation_and_no_partial_stdout':failures,'scope':'explicit full scan, exact-span unpaired primary reads, MAPQ>=20 except255, BQ>=18, missing BI/BD Q45 default, PCR disabled, one isolated site; no full HaplotypeCaller equivalence'}
(R/'docs/bam-experimental-vcf-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
