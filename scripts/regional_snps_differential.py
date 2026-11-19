#!/usr/bin/env python3
"""Original regional haplotype allele mapping and opt-in multi-SNP BAM composition."""
import hashlib,json,pathlib,random,subprocess
from bam_fixtures import header,record,bgzf,block
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/regional-snps';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-3000:]}')
 return p.stdout
sources=['MultiSiteProbe','ActivityEvidenceProbe','ActivityPosteriorProbe','ActivityProbe','ActivityRegionsProbe','BamVcfInputProbe','AssemblyPathsProbe','PairHMMProbe','CandidateEventsProbe','DiploidGenotypeProbe']
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W]+[R/f'tests/oracles/{s}.java' for s in sources])
b=run([R/'scripts/cargo-local','build','--release','--locked','--examples','--message-format=json']);bins={x['target']['name']:x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable')};binary=bins['bam_multi_region']
def java(name):return ['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.'+name]
gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',J]
rng=random.Random(470084);genome=''.join(rng.choice('ACGT') for _ in range(1000));h=header('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:r\tSM:sample_A\n')
def alt(b):return 'ACGT'[('ACGT'.index(b)+1)%4]
def mapped(profile):return run(java('tools.walkers.haplotypecaller.MultiSiteProbe'),profile+'\n').strip()
def compare(a,b):
 aa=a.split('|');bb=b.split('|');assert len(aa)==len(bb)
 for x,y in zip(aa,bb):
  x=x.split('\t');y=y.split('\t');assert x[:2]==y[:2] and x[4:]==y[4:],(x,y)
  arr=lambda s:[[float(v) for v in r.split(',')] for r in s.split(';')]
  assert arr(x[2])==arr(y[2])
  assert all(abs(u-v)<1e-9 for u,v in zip(map(float,x[3].split(',')),map(float,y[3].split(','))))
def profile(ref,haps,matrix,start=231):return '\t'.join(['chr1',str(start),'15',ref,','.join(haps),';'.join(','.join(map(str,r)) for r in matrix)])
# Explicit full regional likelihood matrices, including nonreference haplotypes that
# support reference at the other site. Reversing rows must preserve site fields.
ref=genome[230:311]
def mutate(s,indices):
 a=list(s)
 for i in indices:a[i]=alt(a[i])
 return ''.join(a)
profiles=[]
for offsets in [(20,25),(20,21),(20,40)]:
 for kind in ['cis','trans','four']:
  haps=[ref]+([mutate(ref,offsets)] if kind=='cis' else [mutate(ref,[i]) for i in offsets])
  if kind=='four':haps.append(mutate(ref,offsets))
  for n in [1,6,17]:
   matrix=[[-rng.random()*20 for _ in range(n)] for h in haps];profiles.append(profile(ref,haps,matrix));profiles.append(profile(ref,haps[::-1],matrix[::-1]))
payload='\n'.join(profiles)+'\n';aa=run([bins['multi_site_genotype']],payload).splitlines();bb=run(java('tools.walkers.haplotypecaller.MultiSiteProbe'),payload).splitlines();assert len(aa)==len(bb)==54
for a,b in zip(aa,bb):compare(a,b)
for i in range(0,len(aa),2):
 for a,b in zip(aa[i].split('|'),aa[i+1].split('|')):assert a.split('\t')[4:]==b.split('\t')[4:]
flows=[];default_rejects=0
for kind in ['cis','trans','adjacent','two_regions']:
 for chunk in [60000,31]:
  folder=W/f'{kind}-{chunk}';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('chr1',genome)])
  records=[];sites=[]
  for origin in ([230,730] if kind=='two_regions' else [230]):
   rf=genome[origin:origin+81];offsets=[20,21 if kind=='adjacent' else 25];sites.extend(origin+i+1 for i in offsets)
   seqs=[rf]*2
   seqs+=([mutate(rf,[offsets[0]])]*3+[mutate(rf,[offsets[1]])]*3) if kind=='trans' else [mutate(rf,offsets)]*4
   records.extend(record(name=f'{origin}-{i}',pos=origin,seq=seq,cigar=((81,0),),qual=bytes([40]*81)) for i,seq in enumerate(seqs))
  if chunk==31:records.reverse()
  bam.write_bytes(bgzf(h+b''.join(records),chunk));native=run([binary,bam,fa,15,'--multi-snps']);actual=[[r[0],r[1],r[3],r[4],*r[9].split(':')] for r in (l.split('\t') for l in native.splitlines() if not l.startswith('#'))];assert [int(r[1]) for r in actual]==sites
  p=proc([binary,bam,fa,15]);assert p.returncode==2 and not p.stdout;default_rejects+=1
  plan=run([binary,bam,fa,15,'--plan']).splitlines();active=[list(map(int,r.split(','))) for r in plan[2].split(';') if r.endswith(',1')];assert len(active)==(2 if kind=='two_regions' else 1)
  # Original evidence/posterior/geometry remains part of the actual BAM composition check.
  evidence=run(java('tools.walkers.haplotypecaller.ActivityEvidenceProbe')+[bam,fa,'whole']).splitlines();gl=[e.split('\t')[2] for e in evidence];post=run(java('tools.walkers.haplotypecaller.ActivityPosteriorProbe'),'\n'.join(gl)+'\n').splitlines();ps=','.join(str(float(p.split('\t')[1])) for p in post)
  assert all(abs(a-b)<1e-12 for a,b in zip(map(float,plan[0].split(',')),map(float,ps.split(','))))
  geometry=run(java('utils.activityprofile.ActivityRegionsProbe'),'\t'.join(['1','1000','50','17','true','0.002','50','300','100',ps])+'\n').strip();assert geometry==plan[2]
  expected=[];maps=[]
  for cs,ce,start,end,_ in active:
   prepared=run(java('utils.pairhmm.BamVcfInputProbe')+[bam,fa,'chr1',start,end,15,'partial']).splitlines();f=prepared[1].split('\t');rf=f[3]
   graph=run(java('tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe'),'\t'.join(f[2:])+'\n').strip();candidates=[s.rsplit(',',1)[0] for s in graph.split('\t')[2].split(';')];rr=prepared[2:]
   values=list(map(float,run(java('utils.pairhmm.PairHMMProbe'),'\n'.join(c+'\t'+r for c in candidates for r in rr)+'\n').splitlines()));matrix=[values[j*len(rr):(j+1)*len(rr)] for j in range(len(candidates))]
   inp=profile(rf,candidates,matrix,start);original=mapped(inp);compare(run([bins['multi_site_genotype']],inp+'\n').strip(),original)
   for row in original.split('|'):
    event,groups,allele,gl,pl,gt=row.split('\t');e=event.split(',');assert cs<=int(e[1])<=ce;expected.append([e[0],e[1],e[3],e[4],gt,pl]);maps.append(groups)
  assert actual==expected,(actual,expected)
  out=folder/'result.vcf';out.write_text(native);table=folder/'result.tsv';run(gatk+['VariantsToTable','-V',out,'-O',table,'-F','CHROM','-F','POS','-F','REF','-F','ALT','-GF','GT','-GF','PL']);assert len(table.read_text().splitlines())==len(sites)+1
  flows.append({'kind':kind,'chunk':chunk,'active_regions':len(active),'sites':sites,'original_allele_maps':maps,'fields_exact':True})
folder=W/'failures';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('chr1',genome)]);rf=genome[230:311];seq=mutate(rf,[20,25]);good=h+b''.join(record(name=str(i),pos=230,seq=rf if i<2 else seq,cigar=((81,0),),qual=bytes([40]*81)) for i in range(6))
cases={'partial_site_evidence':good+record(seq=genome[215:253],pos=215,cigar=((38,0),)),
 'indel':good+record(seq=rf,pos=230,cigar=((40,0),(1,1),(40,0))),
 'multi_allelic':good+record(seq=rf[:20]+alt(alt(rf[20]))+rf[21:],pos=230,cigar=((81,0),)),
 'inactive_mismatch':good+record(seq=mutate(genome[29:70],[20]),pos=29,cigar=((41,0),),qual=bytes([18]*41)),
 'paired':good+record(seq=rf,pos=230,cigar=((81,0),),flag=1)}
fail=[]
for name,data in cases.items():
 bam.write_bytes(bgzf(data));before={p.name:p.read_bytes() for p in folder.iterdir()};p=proc([binary,bam,fa,15,'--multi-snps']);assert p.returncode==2 and not p.stdout,(name,p);assert before=={p.name:p.read_bytes() for p in folder.iterdir()}
 if name=='partial_site_evidence':assert 'cover every regional site' in p.stderr
 fail.append({'case':name,'error':p.stderr.strip()})
bam.write_bytes(bgzf(good)+block(b'\1\2'));p=proc([binary,bam,fa,15,'--multi-snps']);assert p.returncode==2 and not p.stdout;fail.append({'case':'late_truncation','error':p.stderr.strip()})
# Component guards: duplicate haps, unequal length/indel, alternate ambiguity and late invalid input.
bad=[profile(rf,[rf,seq,seq],[[-1.],[-2.],[-3.]]),profile(rf,[rf,seq+'A'],[[-1.],[-2.]]),profile(rf,[rf,mutate(rf,[20]),rf[:20]+alt(alt(rf[20]))+rf[21:]],[[-1.],[-2.],[-3.]])]
for inp in bad:
 p=proc([bins['multi_site_genotype']],profiles[0]+'\n'+inp+'\n');assert p.returncode==2 and not p.stdout
summary={'stage':85,'explicit_haplotype_matrix_profiles':54,'BAM_composed_profiles':flows,'default_guard_rejections':default_rejects,'failure_cases':fail,'component_guard_cases':len(bad),'scope':'original component composition; full regional haplotype matrix, SNP-only biallelic site mapping, unphased GT/PL; not full HaplotypeCaller'}
(R/'docs/regional-snps-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
