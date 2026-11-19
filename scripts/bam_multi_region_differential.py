#!/usr/bin/env python3
"""Restricted whole-contig multi-region SNP composition against fixed original components."""
import hashlib,json,pathlib,random,subprocess
from bam_fixtures import header,record,bgzf,block
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/bam-multi-region';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-3000:]}')
 return p.stdout
sources=['ActivityEvidenceProbe','ActivityPosteriorProbe','ActivityProbe','ActivityRegionsProbe','BamVcfInputProbe','AssemblyPathsProbe','PairHMMProbe','CandidateEventsProbe','DiploidGenotypeProbe']
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W]+[R/f'tests/oracles/{s}.java' for s in sources])
b=run([R/'scripts/cargo-local','build','--release','--locked','--examples','--message-format=json']);bins={x['target']['name']:x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable')};binary=bins['bam_multi_region']
def java(name):return ['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.'+name]
gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',J]
rng=random.Random(470084);genome=''.join(rng.choice('ACGT') for _ in range(1000));h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:r\tSM:sample_A\n')
def alt(b):return 'ACGT'[('ACGT'.index(b)+1)%4]
def reads(sites):
 out=[]
 for site in sites:
  ref=genome[site-21:site+20];a=ref[:20]+alt(ref[20])+ref[21:]
  out.extend(record(name=f'{site}-{i}',pos=site-21,seq=ref if i<2 else a,cigar=((41,0),),qual=bytes([40]*41)) for i in range(6))
 return out
flows=[];maxerr=0.;indexchecks=0
for sites in [(251,751),(201,501,801),(251,451),(51,951)]:
 for chunk in [60000,31]:
  folder=W/('-'.join(map(str,sites))+f'-{chunk}');folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('chr1',genome)]);bam.write_bytes(bgzf(h+b''.join(reads(sites)),chunk))
  native=run([binary,bam,fa,15]);records=[l.split('\t') for l in native.splitlines() if not l.startswith('#')];assert [int(r[1]) for r in records]==list(sites)
  plan=run([binary,bam,fa,15,'--plan']).splitlines();assert len(plan)==3
  evidence=run(java('tools.walkers.haplotypecaller.ActivityEvidenceProbe')+[bam,fa,'whole']).splitlines();assert len(evidence)==1000
  gl=[s.split('\t')[2] for s in evidence];post=run(java('tools.walkers.haplotypecaller.ActivityPosteriorProbe'),'\n'.join(gl)+'\n').splitlines();probs=[float(s.split('\t')[1]) for s in post];raw=list(map(float,plan[0].split(',')));assert len(raw)==len(probs)
  for a,c in zip(raw,probs):assert abs(a-c)<1e-12 and (a==0)==(c==0);maxerr=max(maxerr,abs(a-c))
  params=['1','1000','50','17','true','0.002'];ps=','.join(map(str,probs))
  smooth=run(java('utils.activityprofile.ActivityProbe'),'\t'.join(params+[ps])+'\n').strip().split('\t')[2];xs=list(map(float,plan[1].split(',')));ys=list(map(float,smooth.split(',')));assert len(xs)==len(ys) and all(abs(a-c)<1e-11 for a,c in zip(xs,ys))
  geometry=run(java('utils.activityprofile.ActivityRegionsProbe'),'\t'.join(params+['50','300','100',ps])+'\n').strip();assert geometry==plan[2]
  active=[list(map(int,r.split(','))) for r in geometry.split(';') if r.endswith(',1')];assert len(active)==len(sites)
  expected=[]
  for core_start,core_end,start,end,_ in active:
   prepared=run(java('utils.pairhmm.BamVcfInputProbe')+[bam,fa,'chr1',start,end,15,'partial']).splitlines();sample,contiglen=prepared[0].split('\t');f=prepared[1].split('\t');ref=f[3]
   graph=run(java('tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe'),'\t'.join(f[2:])+'\n').strip();candidates=[s.rsplit(',',1)[0] for s in graph.split('\t')[2].split(';')]
   events=run(java('utils.haplotype.CandidateEventsProbe'),'\n'.join(f'chr1\t{start}\t{ref}\t{c}' for c in candidates)+'\n').splitlines();groups=[0 if e=='.' else 1 for e in events];site=next(e for e in events if e!='.').split(',');assert core_start<=int(site[1])<=core_end
   rr=prepared[2:];values=list(map(float,run(java('utils.pairhmm.PairHMMProbe'),'\n'.join(c+'\t'+r for c in candidates for r in rr)+'\n').splitlines()));matrix=[values[j*len(rr):(j+1)*len(rr)] for j in range(len(candidates))]
   gt=run(java('tools.walkers.genotyper.DiploidGenotypeProbe'),','.join(map(str,groups))+'\t'+';'.join(','.join(map(str,r)) for r in matrix)+'\n').strip().split('\t');expected.append([site[0],site[1],site[3],site[4],gt[3],gt[2]])
  actual=[[r[0],r[1],r[3],r[4],*r[9].split(':')] for r in records];assert actual==expected,(actual,expected)
  out=folder/'result.vcf';out.write_text(native);table=folder/'table.tsv';run(gatk+['VariantsToTable','-V',out,'-O',table,'-F','CHROM','-F','POS','-F','REF','-F','ALT','-GF','GT','-GF','PL']);rows=table.read_text().splitlines();assert len(rows)==len(sites)+1;assert [x.split('\t')[:4] for x in rows[1:]]==[x[:4] for x in expected]
  for suffix in ['.bai','.csi']:
   side=pathlib.Path(str(bam)+suffix);side.write_bytes(b'intentionally invalid: full scan only');assert run([binary,bam,fa,15])==native;side.unlink();indexchecks+=1
  flows.append({'sites':sites,'bgzf_chunk_bytes':chunk,'active_regions':len(active),'geometry':geometry,'records_exact_original_components':True})
folder=W/'failures';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('chr1',genome)])
base=reads((251,751));ref=genome[230:271];a=ref[:20]+alt(ref[20])+ref[21:];two=ref[:20]+alt(ref[20])+ref[21:25]+alt(ref[25])+ref[26:]
cases={'two_sites_one_region':h+b''.join(record(name=str(i),pos=230,seq=ref if i<2 else two,cigar=((41,0),),qual=bytes([40]*41)) for i in range(6)),
 'paired_primary':h+b''.join(base)+record(flag=1,seq=ref,pos=230,cigar=((41,0),)),
 'low_quality':h+b''.join(base)+record(seq=ref,pos=230,cigar=((41,0),),qual=bytes([17]*41)),
 'indel_primary':h+b''.join(base)+record(seq=ref,pos=230,cigar=((20,0),(1,1),(20,0))),
 'multi_allelic':h+b''.join(base)+record(seq=ref[:20]+alt(alt(ref[20]))+ref[21:],pos=230,cigar=((41,0),)),
 'inactive_mismatch':h+b''.join(base)+record(seq=genome[29:49]+alt(genome[49])+genome[50:70],pos=29,cigar=((41,0),),qual=bytes([18]*41)),
 'all_reference':h+record(seq=ref,pos=230,cigar=((41,0),)),
 'edge_mismatch':h+b''.join(record(name=str(i),pos=0,seq=alt(genome[0])+genome[1:41],cigar=((41,0),),qual=bytes([40]*41)) for i in range(6))}
failures=[]
for name,data in cases.items():
 bam.write_bytes(bgzf(data));before={p.name:p.read_bytes() for p in folder.iterdir()};p=proc([binary,bam,fa,15]);assert p.returncode==2 and not p.stdout,(name,p);assert {p.name:p.read_bytes() for p in folder.iterdir()}==before;failures.append({'case':name,'error':p.stderr.strip()})
 if name=='inactive_mismatch':assert 'coverage incomplete' in p.stderr,p.stderr
bam.write_bytes(bgzf(h+b''.join(base))+block(b'\1\2'));p=proc([binary,bam,fa,15]);assert p.returncode==2 and not p.stdout;failures.append({'case':'late_truncation','error':p.stderr.strip()})
summary={'stage':84,'profiles':flows,'original_activity_loci':len(flows)*1000,'max_abs_activity_error':maxerr,'full_scan_sidecar_independence_checks':indexchecks,'fail_closed_cases':failures,'scope':'whole small contig; one isolated biallelic SNP per active core; original component composition, not full HaplotypeCaller'}
(R/'docs/bam-multi-region-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
