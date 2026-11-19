#!/usr/bin/env python3
"""Locate the first repeat-insertion PL divergence without tolerating a final-field mismatch."""
import pathlib,json,subprocess,os,hashlib,math,collections
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/mixed-rounding-root';W.mkdir(parents=True,exist_ok=True);J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None,env=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,env=env,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data);assert p.returncode==0,p.stderr[-3000:];return p.stdout
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
sources=['PairHMMProbe','MixedSiteProbe','LikelihoodPostprocessProbe','DiploidGenotypeProbe']
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W]+[R/f'tests/oracles/{s}.java' for s in sources])
def java(name):return ['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.'+name]
b=run([R/'scripts/cargo-local','test','--release','--locked','--test','bam_mixed_candidate_audit','--no-run','--message-format=json']);audit=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bam_mixed_candidate_audit')
run([R/'scripts/cargo-local','build','--release','--locked','--examples'])
bin=lambda n:R/'target/release/examples'/n
mt=lambda m:';'.join(','.join(map(str,r)) for r in m)
parse=lambda s:[list(map(float,r.split(','))) for r in s.split(';')]
def oracle_pipeline(ref,haps,m,reads,start):
 data='\t'.join([str(haps.index(ref)),'-4.5','true','.02',','.join(str(len(x.split('\t')[0])) for x in reads),mt(m)])+'\n'
 out=run(java('tools.walkers.haplotypecaller.LikelihoodPostprocessProbe'),data).strip().split('\t');assert out[1]=='.'
 payload='\t'.join(['chr1',str(start),'15',ref,','.join(haps),out[3]])+'\n';mapped=run(java('tools.walkers.haplotypecaller.MixedSiteProbe'),payload).strip();records={}
 for row in mapped.split('|'):
  f=row.split('\t');e=f[0].split(',');gl=list(map(float,f[3].split(',')));best=max(gl)
  records[':'.join([e[0],e[1],e[3],e[4]])]={'membership':f[1],'allele_likelihoods':parse(f[2]),'GL':gl,'unrounded_PL':[-10*(x-best) for x in gl],'PL':f[4],'GT':f[5]}
 return {'normalized':parse(out[3]),'records':records,'mapping_payload':payload}
gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',J];controlled=['--pair-hmm-implementation','EXACT','--pcr-indel-model','NONE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1'];profiles=[]
for name in ['repeat_ins_cis','repeat_ins_trans']:
 folder=W/name;folder.mkdir(exist_ok=True);inputs=R/'tests/work/independent-mixed-audit'/name;bam=inputs/'reads.bam';fa=inputs/'ref.fa';genome=''.join(fa.read_text().splitlines()[1:]);before=sha(bam),sha(fa)
 out=folder/'native.vcf';trace=folder/'native.tsv';out.unlink(missing_ok=True);trace.unlink(missing_ok=True)
 env=dict(os.environ,PATH='',GATK_RS_AUDIT_BAM=str(bam),GATK_RS_AUDIT_FASTA=str(fa),GATK_RS_AUDIT_MODEL='NONE',GATK_RS_AUDIT_PADDING='100',GATK_RS_AUDIT_OUTPUT=str(out),GATK_RS_AUDIT_TRACE=str(trace))
 q=proc([audit,'--ignored','--exact','audit','--nocapture'],env=env);assert q.returncode==0,q.stderr
 lines=[x.split('\t') for x in trace.read_text().splitlines()];rr=next(x for x in lines if x[0]=='REF');nr=rr[3];ns=int(rr[2]);reads=['\t'.join(x[1:]) for x in lines if x[0]=='READ'];hs=[x for x in lines if x[0]=='HAP'];nh=[x[1] for x in hs];native_m=[list(map(float,x[2].split(','))) for x in hs]
 # Native evidence is emitted before any original trace exists; original inputs are never supplied to Rust.
 original_vcf=folder/'original.vcf';pairs=folder/'original.pairs';cmd=gatk+['HaplotypeCaller','-R',fa,'-I',bam,'-O',original_vcf,'--pair-hmm-results-file',pairs]+controlled;run(cmd)
 dump=[x.split() for x in pairs.read_text().splitlines() if x and not x.startswith('#')];oh=list(dict.fromkeys(x[0] for x in dump));oref=next(x for x in oh if x in genome);ostart=genome.index(oref)+1;oreads=[]
 for i in range(0,len(dump),len(oh)):
  block=dump[i:i+len(oh)];assert [x[0] for x in block]==oh and all(x[1:6]==block[0][1:6] for x in block)
  x=block[0];oreads.append('\t'.join([x[1]]+[','.join(str(ord(c)-33) for c in q) for q in x[2:6]]))
 assert collections.Counter(reads)==collections.Counter(oreads)
 def exact(haps,rs):
  vals=list(map(float,run(java('utils.pairhmm.PairHMMProbe'),'\n'.join(h+'\t'+r for h in haps for r in rs)+'\n').splitlines()));return [vals[i*len(rs):(i+1)*len(rs)] for i in range(len(haps))]
 jm=exact(nh,reads);om=exact(oh,oreads);a=oracle_pipeline(nr,nh,jm,reads,ns);b=oracle_pipeline(oref,oh,om,oreads,ostart)
 left=ostart-ns;right=ns+len(nr)-(ostart+len(oref));assert left>=0 and right>=0
 trim=lambda h:h[left:len(h)-right] if right else h[left:]
 assert set(map(trim,nh))==set(oh)
 queues=collections.defaultdict(list)
 for i,x in enumerate(oreads):queues[x].append(i)
 ri=[queues[x].pop(0) for x in reads];law=[]
 for i,h in enumerate(nh):
  k=oh.index(trim(h));term=-math.log10(len(h)/len(oh[k]));residuals=[jm[i][j]-om[k][ri[j]]-term for j in range(len(reads))]
  law.append({'native_length':len(h),'original_length':len(oh[k]),'predicted_log10_shift_from_initialization':term,'observed_first_read_shift':jm[i][0]-om[k][ri[0]],'max_abs_residual':max(map(abs,residuals))})
 site='chr1:263:G:GA';assert site in a['records'] and site in b['records'];assert a['records'][site]['PL']=='290,0,290' and b['records'][site]['PL']=='290,0,291'
 native_site=next(x for x in lines if x[0]=='SITE' and x[1]=='263');native_gl=list(map(float,native_site[6].split(',')));native_pl=[int(math.floor(x+.5)) for x in map(float,native_site[7].split(','))];assert ','.join(map(str,native_pl))==a['records'][site]['PL']
 # Candidate order and read order reversals use exactly the same evidence and must preserve integer fields.
 permutations=[]
 for label,haps,matrix,rs in [('reverse_haplotypes',nh[::-1],jm[::-1],reads),('reverse_reads',nh,[x[::-1] for x in jm],reads[::-1])]:
  x=oracle_pipeline(nr,haps,matrix,rs,ns);payload=x['mapping_payload'];native=run([bin('multi_site_genotype'),'--mixed-events'],payload).strip();nfields={row.split('\t')[0]:row.split('\t')[4:] for row in native.split('|')}
  for k,v in x['records'].items():assert v['PL']==a['records'][k]['PL'] and v['GT']==a['records'][k]['GT']
  for event,fields in nfields.items():
   e=event.split(',');key=':'.join([e[0],e[1],e[3],e[4]])
   assert fields==[a['records'][key]['PL'],a['records'][key]['GT']]
  permutations.append({'case':label,'site_PL':x['records'][site]['PL']})
 native_records={}
 for line in out.read_text().splitlines():
  if line.startswith('#'):continue
  f=line.split('\t');native_records[':'.join([f[0],f[1],f[3],f[4]])]=dict(zip(f[8].split(':'),f[9].split(':')))
 for key,row in a['records'].items():assert row['PL']==native_records[key]['PL'] and row['GT']==native_records[key]['GT']
 same_input_stages={'raw_PairHMM':native_m==jm,'normalized':parse(';'.join(x[3] for x in hs))==a['normalized'],'marginalized':parse(native_site[5])==a['records'][site]['allele_likelihoods'],'GL':native_gl==a['records'][site]['GL'],'PL':native_records[site]['PL']==a['records'][site]['PL']}
 assert all(same_input_stages.values()),same_input_stages
 original_records={}
 for line in original_vcf.read_text().splitlines():
  if line.startswith('#'):continue
  f=line.split('\t');original_records[':'.join([f[0],f[1],f[3],f[4]])]=dict(zip(f[8].split(':'),f[9].split(':')))
 for key,row in b['records'].items():assert row['PL']==original_records[key]['PL'] and row['GT']==original_records[key]['GT']
 assert before==(sha(bam),sha(fa))
 profiles.append({'case':name,'input_hashes':{'BAM':before[0],'FASTA':before[1]},'command':[str(x).replace(str(R)+'/','') for x in cmd],'native_reference_start':ns,'native_reference_length':len(nr),'original_reference_start':ostart,'original_reference_length':len(oref),'same_prepared_read_multiset':True,'same_candidates_after_reference_flank_projection':True,'native_haplotypes':nh,'original_haplotypes':oh,'native_raw_matrix':native_m,'original_exact_on_native_inputs':jm,'original_exact_on_original_inputs':om,'native_vs_original_exact_max_raw_difference':max(abs(u-v) for x,y in zip(native_m,jm) for u,v in zip(x,y)),'length_initialization_law':law,'original_pipeline_native_window':a,'original_pipeline_original_window':b,'same_input_exact_stage_matches':same_input_stages,'native_site_GL':native_gl,'native_site_unrounded_PL':list(map(float,native_site[7].split(','))),'permutations':permutations,'final_PL_is_strict_mismatch':True})
 print(name,a['records'][site]['unrounded_PL'],b['records'][site]['unrounded_PL'],flush=True)
# Exact neighboring representable inputs across a half-integer PL threshold. No tolerance acceptance.
boundaries=[]
for n in [0,1,2,10,290,999]:
 half=n+.5;x=half/10;lo=math.nextafter(x,0);hi=math.nextafter(x,math.inf)
 while 10*lo>=half:lo=math.nextafter(lo,0)
 while 10*hi<=half:hi=math.nextafter(hi,math.inf)
 assert 10*x==half
 for label,value,want in [('below',lo,n),('exact_half',x,n+1),('above',hi,n+1)]:
  payload=f'0,1\t0;{-value!r}\n';native=run([bin('diploid_genotype')],payload).strip().split('\t');original=run(java('tools.walkers.genotyper.DiploidGenotypeProbe'),payload).strip().split('\t');assert native[2:]==original[2:];assert int(native[2].split(',')[2])==want
  boundaries.append({'threshold':half,'side':label,'input_hex':value.hex(),'native_GL':native[1],'original_GL':original[1],'PL':native[2],'expected_alt_PL':want})
result={'stage':92,'root_cause':'different reference/haplotype window lengths change PairHMM initial deletion-state probability 1/haplotype_length before marginalization; resulting GLs straddle PL rounding boundary','profiles':profiles,'rounding_boundary_tests':boundaries,'tolerance_used_to_accept_final_fields':False,'public_opt_in_enabled':False}
(R/'docs/mixed-rounding-root-results.json').write_text(json.dumps(result,indent=2)+'\n')
