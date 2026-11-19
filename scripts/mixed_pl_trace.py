#!/usr/bin/env python3
"""Trace complete original caller PairHMM inputs through native/original replay."""
import hashlib,json,pathlib,platform,random,subprocess
from bam_fixtures import header,record,bgzf,block
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/mixed-pl-trace';W.mkdir(parents=True,exist_ok=True)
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
sources=['BamVcfInputProbe','AssemblyPathsProbe','PairHMMProbe','CandidateEventsProbe','MixedSiteProbe','LikelihoodPostprocessProbe']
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
def parse_matrix(s):return [list(map(float,row.split(','))) for row in s.split(';')]
def matrix_text(m):return ';'.join(','.join(map(str,row)) for row in m)
def score(head,reads):
 lines=run([bins['candidate_likelihoods']],head+'\n'+'\n'.join(reads)+'\n').splitlines()
 return {row.split('\t')[0]:list(map(float,row.split('\t')[2].split(','))) for row in lines[1:]}
def mapped(ref,haps,matrix,start):
 payload='\t'.join(['chr1',str(start),'15',ref,','.join(haps),matrix_text(matrix)])+'\n'
 p=proc([bins['multi_site_genotype'],'--mixed-events'],payload);q=proc(java('tools.walkers.haplotypecaller.MixedSiteProbe'),payload)
 if p.returncode==0:
  assert q.returncode==0;compare_sites(p.stdout.strip(),q.stdout.strip())
  return {'exit':0,'records':site_records(p.stdout.strip()),'native_output':p.stdout.strip(),'original_output':q.stdout.strip()}
 assert p.returncode==2 and not p.stdout
 return {'exit':p.returncode,'error':p.stderr.strip(),'original_exit':q.returncode,'records':{}}
def post(haps,ref,matrix,reads,cap=-4.5):
 payload='\t'.join([str(haps.index(ref)),str(cap),'true','.02',','.join(str(len(r.split('\t')[0])) for r in reads),matrix_text(matrix)])+'\n'
 a=run([bins['likelihood_postprocess']],payload).strip().split('\t');b=run(java('tools.walkers.haplotypecaller.LikelihoodPostprocessProbe'),payload).strip().split('\t');assert a[:2]==b[:2]
 for x,y in zip(a[2:],b[2:]):assert parse_matrix(x)==parse_matrix(y)
 assert a[1]=='.','discarding evidence unsupported'
 return parse_matrix(a[3]),{'retained':a[0],'rejected':a[1],'normalized':parse_matrix(a[2])}
profiles=[]
# Four-read reduction, plus original-depth and trans/repeat controls.
for name,phase,op,n,repeat in [('ins_cis_four','cis','I',2,False),('ins_cis_twenty','cis','I',10,False),('del_trans_four','trans','D',2,False),('repeat_del_trans_four','trans','D',2,True)]:
 rng=random.Random(470088);genome=''.join(rng.choice('ACGT') for _ in range(1000));origin=230
 if repeat:genome=genome[:263]+'A'*10+genome[273:]
 rf=genome[origin:origin+81];snp=mutate(rf,[20]);ins=next(a for a in 'ACGT' if a not in rf[39:41]);indel=rf[:40]+(ins+rf[40:] if op=='I' else rf[41:]);mixed=snp[:40]+(ins+snp[40:] if op=='I' else snp[41:]);gap=((40,0),(1,1 if op=='I' else 2),(41 if op=='I' else 40,0))
 rows=[(rf,((81,0),))]*n+[(mixed,gap)]*n if phase=='cis' else [(snp,((81,0),))]*n+[(indel,gap)]*n
 folder=W/name;folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('chr1',genome)]);bam.write_bytes(bgzf(h+b''.join(record(name=f'r{i}',pos=origin,seq=s,cigar=c,qual=bytes([40]*len(s))) for i,(s,c) in enumerate(rows))));run(gatk+['BuildBamIndex','-I',bam,'-O',str(bam)+'.bai'])
 before=sha(bam),sha(fa)
 prepared=run(java('utils.pairhmm.BamVcfInputProbe')+[bam,fa,'chr1',231,311,15,'partial']).splitlines();f=prepared[1].split('\t');reads=prepared[2:];local=score('\t'.join(f[2:]),reads);lh=list(local);lm=list(local.values());local_raw=mapped(rf,lh,lm,231);lp,lpost=post(lh,rf,lm,reads);local_fixed=mapped(rf,lh,lp,231)
 item={'case':name,'reads':2*n,'input_hashes':{'bam':sha(bam),'fasta':sha(fa)},'local_reference':rf,'local_haplotypes':lh,'local_prepared_reads':reads,'local_raw_matrix':lm,'local_normalization':lpost,'local_raw_mapping':local_raw,'local_fixed_mapping':local_fixed,'commands':[]}
 for mode,args in [('default',[]),('controlled',controlled),('default_exact_trace',['--pair-hmm-implementation','EXACT'])]:
  vcf=folder/(mode+'.vcf');dump=folder/(mode+'.pairs');cmd=gatk+['HaplotypeCaller','-R',fa,'-I',bam,'-O',vcf,'--pair-hmm-results-file',dump]+args;p=proc(cmd);assert p.returncode==0,p.stderr[-3000:];(folder/(mode+'.log')).write_text(p.stdout+p.stderr);calls,meta=decode(vcf)
  data=[line.split() for line in dump.read_text().splitlines() if not line.startswith('#') and line.strip()]
  entry={'mode':mode,'command':[str(x).replace(str(R)+'/','') for x in cmd],'vcf_records':calls,'local_raw_comparison':comparison(calls,local_raw['records']),'local_fixed_comparison':comparison(calls,local_fixed['records']),'trace_rows':len(data),'trace_sha256':sha(dump)}
  entry['engine_log']=[line for line in (p.stdout+p.stderr).splitlines() if 'Using' in line and ('PairHMM' in line or 'SmithWaterman' in line)]
  if data:
   assert all(len(row)==7 for row in data)
   haps=list(dict.fromkeys(row[0] for row in data));nr=len(data)//len(haps);assert nr*len(haps)==len(data)
   ref=next(x for x in haps if x in genome);assert sum(x in genome for x in haps)==1;start=genome.index(ref)+1
   scoring=[];inputs=[]
   for j in range(nr):
    block=data[j*len(haps):(j+1)*len(haps)];assert [x[0] for x in block]==haps and all(x[1:6]==block[0][1:6] for x in block)
    r='\t'.join([block[0][1]]+[','.join(str(ord(c)-33) for c in q) for q in block[0][2:6]]);scoring.append(r);inputs.extend(x[0]+'\t'+r for x in block)
   payload='\n'.join(inputs)+'\n';native=list(map(float,run([bins['pairhmm']],payload).splitlines()));original=list(map(float,run(java('utils.pairhmm.PairHMMProbe'),payload).splitlines()));err=max(abs(a-b) for a,b in zip(native,original));assert err<1e-10
   # GATK debug output prints %e (six digits after decimal), so compare rounded trace at its actual precision.
   dump_error=max(abs(a-float(row[6])) for a,row in zip(original,data))
   if mode!='default':assert all(abs(a-float(row[6]))<=max(1e-6,abs(a)*6e-7) for a,row in zip(original,data))
   matrix=[[native[j*len(haps)+i] for j in range(nr)] for i in range(len(haps))];normalized,pp=post(haps,ref,matrix,scoring);raw=mapped(ref,haps,matrix,start);fixed=mapped(ref,haps,normalized,start)
   segments=','.join(r.split('\t')[0] for r in reads);full_native=score(f'15\t{ref}\t{segments}\t0',scoring)
   prefix=genome[start-1:origin];suffix=genome[origin+81:start-1+len(ref)];expanded={prefix+x+suffix for x in lh}
   entry['trace']={'reference':ref,'reference_start':start,'haplotypes':haps,'read_inputs':scoring,'native_original_max_error':err,'rounded_dump_max_error':dump_error,'native_assembly_candidates':list(full_native),'native_assembly_same_candidates':set(full_native)==set(haps),'local_candidates_with_reference_flanks_equal':expanded==set(haps),'same_read_sequences_as_local':sorted(x.split('\t')[0] for x in scoring)==sorted(x.split('\t')[0] for x in reads),'same_prepared_reads_as_local':sorted(scoring)==sorted(reads),'raw_matrix':matrix,'normalization':pp,'raw_mapping':raw,'fixed_mapping':fixed,'raw_full_comparison':comparison(calls,raw['records']),'fixed_full_comparison':comparison(calls,fixed['records'])}
  item['commands'].append(entry);print(name,mode,'trace rows',len(data),flush=True)
 assert before==(sha(bam),sha(fa));profiles.append(item)
 (W/'checkpoint.json').write_text(json.dumps(profiles,indent=2)+'\n')
summary={'stage':90,'scope':'actual full-command PairHMM trace and component replay; no mixed BAM caller enabled; default EXACT is a labeled ablation, not the default native engine','profiles':profiles}
(R/'docs/mixed-pl-trace-results.json').write_text(json.dumps(summary,indent=2)+'\n')
