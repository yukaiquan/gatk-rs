#!/usr/bin/env python3
"""Experimental mixed event normalization/mapping with actual full original command comparisons."""
import hashlib,json,pathlib,platform,random,subprocess
from bam_fixtures import header,record,bgzf,block
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/mixed-event-mapping';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';lock=json.loads((R/'docs/upstream-lock.json').read_text());assert hashlib.sha256(J.read_bytes()).hexdigest()==lock['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-4000:]}')
 return p.stdout
b=run([R/'scripts/cargo-local','build','--release','--locked','--example','bam_multi_region','--message-format=json']);binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable'))
gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J.relative_to(R))]
controlled=['--pair-hmm-implementation','EXACT','--pcr-indel-model','NONE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1']
rng=random.Random(470088);genome=''.join(rng.choice('ACGT') for _ in range(1000));text='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:r\tSM:sample_A\tPL:ILLUMINA\n';h=header(text)
def mutate(s,indices):
 a=list(s)
 for i in indices:a[i]='ACGT'[('ACGT'.index(a[i])+1)%4]
 return ''.join(a)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def decode(p):
 records={};metadata=[];samples=[]
 for line in p.read_text().splitlines():
  if line.startswith('##'):metadata.append(line);continue
  if line.startswith('#CHROM'):samples=line.split('\t')[9:];continue
  f=line.split('\t');assert len(f)==10,(p,line)
  key=':'.join([f[0],f[1],f[3],f[4]]);assert key not in records
  fields=dict(zip(['CHROM','POS','ID','REF','ALT','QUAL','FILTER'],f[:7]));fields['FORMAT']=f[8];fields['SAMPLE']=samples[0]
  for v in ([] if f[7]=='.' else f[7].split(';')):
   a,sep,b=v.partition('=');fields['INFO/'+a]=b if sep else True
  for a,b in zip(f[8].split(':'),f[9].split(':')):fields['FORMAT/'+a]=b
  records[key]=fields
 return records,metadata
def comparison(a,b):
 out=[];counts={}
 for key in sorted(a.keys()|b.keys(),key=lambda x:(x.split(':')[0],int(x.split(':')[1]),x)):
  x=a.get(key,{});y=b.get(key,{});diff={}
  for f in sorted(x.keys()|y.keys()):
   u=x.get(f);v=y.get(f)
   status='equal' if u==v else ('missing_rust' if v is None else 'missing_gatk' if u is None else 'unavailable_rust' if v=='.' and u!='.' else 'different')
   diff[f]={'gatk':u,'rust':v,'status':status};counts[status]=counts.get(status,0)+1
  out.append({'site':key,'presence':'both' if x and y else 'gatk_only' if x else 'rust_only','fields':diff})
 return {'field_counts':counts,'records':out}
sources=['BamVcfInputProbe','AssemblyPathsProbe','PairHMMProbe','CandidateEventsProbe','MixedSiteProbe']
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W]+[R/f'tests/oracles/{s}.java' for s in sources])
b=run([R/'scripts/cargo-local','build','--release','--locked','--examples','--message-format=json']);bins={x['target']['name']:x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable')}
def java(n):return ['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.'+n]
def events(text):
 if text=='.':return []
 out=[]
 for part in text.split(';'):
  c,s,e,r,a=part.split(',');out.append({'contig':c,'start':int(s),'end':int(e),'ref':r,'alt':a})
 return out
def checked_geometry(es,ref,start):
 for e in es:
  assert e['end']==e['start']+len(e['ref'])-1
  assert ref[e['start']-start:e['end']-start+1]==e['ref']
  if len(e['ref'])!=len(e['alt']) and e['ref'][0]==e['alt'][0]:
   assert min(len(e['ref']),len(e['alt']))==1
   assert e['ref'][-1]!=e['alt'][-1],('not left normalized',e)
 return all(a['end']<b['start'] for a,b in zip(es,es[1:]))
def regions(path):
 result=[]
 for line in path.read_text().splitlines()[2:]:
  c,s,e,feature,state=line.split('\t')
  if feature.startswith('size=') and float(state)>0:result.append({'contig':c,'start':int(s)+1,'end':int(e)})
 return result
def compare_sites(a,b):
 aa=a.split('|');bb=b.split('|');assert len(aa)==len(bb)
 for x,y in zip(aa,bb):
  x=x.split('\t');y=y.split('\t');assert x[:2]==y[:2] and x[4:]==y[4:],(x,y)
  arr=lambda s:[[float(v) for v in r.split(',')] for r in s.split(';')]
  assert arr(x[2])==arr(y[2])
  assert all(abs(u-v)<1e-9 for u,v in zip(map(float,x[3].split(',')),map(float,y[3].split(','))))
def site_records(text):
 out={}
 for row in text.split('|'):
  e,groups,matrix,gl,pl,gt=row.split('\t');c,start,end,ref,alt=e.split(',');key=':'.join([c,start,ref,alt])
  out[key]={'CHROM':c,'POS':start,'REF':ref,'ALT':alt,'FORMAT/GT':gt,'FORMAT/PL':pl}
 return out
base_genome=genome;profiles=[];candidate_count=0;likelihood_entries=0;maxerr=0.;mixed_rejected=0;pure_compared=0
cases=[('ins_cis','I','cis',230,False,False),('ins_trans','I','trans',230,False,False),('del_cis','D','cis',230,False,False),('del_trans','D','trans',230,False,False),('repeat_ins_cis','I','cis',230,True,False),('repeat_del_trans','D','trans',230,True,False),('left_ins_cis','I','cis',0,False,False),('right_del_trans','D','trans',919,False,False),('overlap_ins','I','cis',230,False,True),('overlap_del','D','cis',230,False,True)]
cases += [('repeat_ins_trans','I','trans',230,True,False),('repeat_del_cis','D','cis',230,True,False),('norm_boundary_cis','I','cis',230,True,False),('norm_boundary_trans','D','trans',230,True,False)]
for name,op,phase,origin,repeat,overlap in cases:
 g=list(base_genome)
 if repeat:g[origin+33:origin+43]='A'*10
 genome=''.join(g);rf=genome[origin:origin+81];snp=32 if name.startswith("norm_boundary") else 39 if overlap else 20;cut=40;ins='A' if repeat else next(a for a in 'ACGT' if a not in rf[39:41])
 snpseq=mutate(rf,[snp]);indelseq=rf[:cut]+(ins+rf[cut:] if op=='I' else rf[cut+1:]);mixed=snpseq[:cut]+(ins+snpseq[cut:] if op=='I' else snpseq[cut+1:]);gapcigar=((40,0),(1,1 if op=='I' else 2),(41 if op=='I' else 40,0))
 rows=([(rf,((81,0),))]*10+[(mixed,gapcigar)]*10) if phase=='cis' else [(snpseq,((81,0),))]*10+[(indelseq,gapcigar)]*10
 folder=W/name;folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('chr1',genome)]);bam.write_bytes(bgzf(h+b''.join(record(name=f'r{i}',pos=origin,seq=s,cigar=cigar,qual=bytes([40]*len(s))) for i,(s,cigar) in enumerate(rows)),31 if phase=='trans' else 60000));before=sha(bam),sha(fa)
 rel=lambda p:str(p.relative_to(R));index=pathlib.Path(str(bam)+'.bai');run(gatk+['BuildBamIndex','-I',rel(bam),'-O',rel(index)])
 # Actual existing Rust BAM entry points must refuse rather than emitting known events.
 refusals=[]
 for label,args in [('activity_pipeline',[bins['bam_multi_region'],bam,fa,15,'--multi-snps','--caller-fixed-likelihoods','--pcr-model','CONSERVATIVE']),('retained_indel_bridge',[bins['bam_experimental_vcf'],bam,fa,'chr1',origin+1,origin+81,15,'--partial-indel'])]:
  p=proc(args);assert p.returncode==2 and not p.stdout,(name,label,p);refusals.append({'entry':label,'command':[str(x).replace(str(R)+'/','') for x in args],'error':p.stderr.strip(),'no_partial_stdout':True})
 # Component-only preparation uses the independent original BAM decoder; no truth allele list is supplied.
 prepared=run(java('utils.pairhmm.BamVcfInputProbe')+[bam,fa,'chr1',origin+1,origin+81,15,'partial']).splitlines();f=prepared[1].split('\t');reads=prepared[2:];assert f[3]==rf
 assembly_input='\t'.join(f[2:]);native=run([bins['candidate_likelihoods']],assembly_input+'\n'+'\n'.join(reads)+'\n').splitlines();native_rows={r.split('\t')[0]:list(map(float,r.split('\t')[2].split(','))) for r in native[1:]}
 original_graph=run(java('tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe'),assembly_input+'\n').strip();original_candidates=[r.rsplit(',',1)[0] for r in original_graph.split('\t')[2].split(';')];assert set(native_rows)==set(original_candidates)
 native_candidates=list(native_rows);candidate_count+=len(native_candidates)
 vals=list(map(float,run(java('utils.pairhmm.PairHMMProbe'),'\n'.join(c+'\t'+r for c in native_candidates for r in reads)+'\n').splitlines()))
 for i,c in enumerate(native_candidates):
  expected=vals[i*len(reads):(i+1)*len(reads)];assert len(expected)==len(native_rows[c])
  for a,b in zip(native_rows[c],expected):maxerr=max(maxerr,abs(a-b));assert abs(a-b)<1e-10;likelihood_entries+=1
 event_rows=run(java('utils.haplotype.CandidateEventsProbe'),'\n'.join(f'chr1\t{origin+1}\t{rf}\t{c}' for c in native_candidates)+'\n').splitlines();audit=[];mixed_inputs=[]
 for c,original_text in zip(native_candidates,event_rows):
  es=events(original_text);disjoint=checked_geometry(es,rf,origin+1)
  # Validate reconstruction where the original events are nonoverlapping. This is a test assertion, never VCF production.
  if disjoint:
   reconstructed=rf
   for e in reversed(es):reconstructed=reconstructed[:e['start']-origin-1]+e['alt']+reconstructed[e['end']-origin:]
   assert reconstructed==c,(name,es)
  payload=f'chr1\t{origin+1}\t{rf}\t{c}\n';p=proc([bins['haplotype_events']],payload)
  is_mixed=any(len(e['ref'])==len(e['alt'])==1 for e in es) and any(len(e['ref'])!=len(e['alt']) for e in es)
  if p.returncode:
   assert p.returncode==2 and not p.stdout;assert 'mixed substitution/indel' in p.stderr or 'unsupported' in p.stderr
   mixed_inputs.append(payload);mixed_rejected+=1
  else:assert p.stdout.strip()==original_text;pure_compared+=1
  opt=proc([bins['haplotype_events'],'--mixed-events'],payload)
  if opt.returncode==0:assert opt.stdout.strip()==original_text,(name,c,opt.stdout,original_text)
  else:assert opt.returncode==2 and not opt.stdout
  audit.append({'experimental_exit':opt.returncode,'experimental_error':opt.stderr.strip(),'candidate_sha256':hashlib.sha256(c.encode()).hexdigest(),'candidate_length':len(c),'original_events':es,'disjoint_reference_spans':disjoint,'mixed_SNP_indel':is_mixed,'rust_event_exit':p.returncode,'rust_error':p.stderr.strip()})
 if not name.startswith('norm_boundary'):assert mixed_inputs,('no downstream blocker exercised',name)
 # A supported reference before a mixed candidate must not leak partial diagnostic output.
 if mixed_inputs:
  p=proc([bins['haplotype_events']],f'chr1\t{origin+1}\t{rf}\t{rf}\n'+mixed_inputs[0]);assert p.returncode==2 and not p.stdout
 matrix_payload='\t'.join(['chr1',str(origin+1),'15',rf,','.join(native_candidates),';'.join(','.join(map(str,native_rows[c])) for c in native_candidates)])+'\n'
 mapped=proc([bins['multi_site_genotype'],'--mixed-events'],matrix_payload)
 oracle=proc(java('tools.walkers.haplotypecaller.MixedSiteProbe'),matrix_payload)
 component_calls={}
 if mapped.returncode==0:
  assert oracle.returncode==0;compare_sites(mapped.stdout.strip(),oracle.stdout.strip());component_calls=site_records(mapped.stdout.strip())
  reverse_payload='\t'.join(['chr1',str(origin+1),'15',rf,','.join(native_candidates[::-1]),';'.join(','.join(map(str,native_rows[c])) for c in native_candidates[::-1])])+'\n'
  reversed_calls=site_records(run([bins['multi_site_genotype'],'--mixed-events'],reverse_payload).strip());assert reversed_calls==component_calls
 else:assert mapped.returncode==2 and not mapped.stdout
 item={'case':name,'phase_fixture':phase,'indel':op,'repeat_context':repeat,'overlap_fixture':overlap,'input_hashes':{rel(p):sha(p) for p in [bam,fa,pathlib.Path(str(fa)+'.fai'),fa.with_suffix('.dict'),index]},'rust_refusals':refusals,'component_scope':'original BAM preparation -> native assembly/PairHMM; original graph/event/HMM comparison, NOT a completed Rust caller','candidate_count':len(native_candidates),'candidate_event_audit':audit,'experimental_mapping':{'exit':mapped.returncode,'error':mapped.stderr.strip(),'original_exit':oracle.returncode,'original_output':oracle.stdout.strip(),'rust_output':mapped.stdout.strip(),'scope':'raw matrix component, not caller preprocessing or VCF'},'full_commands':[]}
 for mode,args in [('default',[]),('controlled',controlled)]:
  out=folder/f'gatk-{mode}.vcf';igv=folder/f'gatk-{mode}.igv';cmd=gatk+['HaplotypeCaller','-R',rel(fa),'-I',rel(bam),'-O',rel(out),'--assembly-region-out',rel(igv)]+args;p=proc(cmd);(folder/f'gatk-{mode}.log').write_text(p.stdout+p.stderr);assert p.returncode==0,p.stderr[-3000:]
  calls,meta=decode(out);active=regions(igv);ownership=[]
  for key,r in calls.items():
   start=int(r['POS']);end=start+len(r['REF'])-1;assert genome[start-1:end]==r['REF'];owners=[i for i,a in enumerate(active) if a['start']<=start<=a['end']];assert len(owners)==1,(name,key,active)
   ownership.append({'site':key,'core':active[owners[0]],'reference_span_within_core':end<=active[owners[0]]['end']})
  if not overlap and not name.startswith('norm_boundary'):assert len(calls)==2,(name,mode,calls);assert len({(x['core']['start'],x['core']['end']) for x in ownership})==1
  item['full_commands'].append({'mode':mode,'command':cmd,'exit':p.returncode,'original_source':[l for l in meta if l.startswith('##source=')],'active_core_intervals_1based':active,'event_ownership':ownership,'field_comparison_to_refused_Rust':comparison(calls,{}),'field_comparison_to_raw_component':comparison(calls,component_calls)})
 assert before==(sha(bam),sha(fa));profiles.append(item);print(name, "mapping exit", mapped.returncode,flush=True)
# Slice-boundary events cannot be quietly omitted even if the original component does so.
ref='ACGTTGCACTGATCGATGCTACGA';boundary=[]
for label,c in [('leading_insertion','T'+ref),('leading_deletion',ref[1:]),('terminal_insertion',ref+'T')]:
 payload=f'chr1\t101\t{ref}\t{c}\n';p=proc([bins['haplotype_events']],payload);assert p.returncode==2 and not p.stdout
 q=proc(java('utils.haplotype.CandidateEventsProbe'),payload);boundary.append({'case':label,'rust_error':p.stderr.strip(),'original_exit':q.returncode,'original_stdout':q.stdout.strip(),'original_stderr':q.stderr[-1200:]})
summary={'stage':89,'enabled_mixed_caller':False,'profiles':profiles,'assembled_candidates':candidate_count,'original_HMM_entries':likelihood_entries,'max_abs_HMM_error':maxerr,'legacy_event_profiles_exact':pure_compared,'legacy_mixed_candidate_profiles_rejected':mixed_rejected,'boundary_components':boundary,'scope':'experimental event normalization and site mapping components; raw-matrix fields compared with actual full original commands, no mixed BAM caller enabled'}
(R/'docs/mixed-event-mapping-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({k:v for k,v in summary.items() if k!='profiles'},indent=2))
