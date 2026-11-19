#!/usr/bin/env python3
"""Full original PCR default and controlled models on synthetic repeat contexts."""
import hashlib,json,pathlib,platform,random,subprocess
from bam_fixtures import header,record,bgzf,block
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/pcr-caller-e2e';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';lock=json.loads((R/'docs/upstream-lock.json').read_text());assert hashlib.sha256(J.read_bytes()).hexdigest()==lock['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-4000:]}')
 return p.stdout
b=run([R/'scripts/cargo-local','build','--release','--locked','--example','bam_multi_region','--message-format=json']);binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable'))
gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J.relative_to(R))]
controlled=['--pair-hmm-implementation','EXACT','--pcr-indel-model','NONE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1']
rng=random.Random(470084);genome=''.join(rng.choice('ACGT') for _ in range(1000));text='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:r\tSM:sample_A\tPL:ILLUMINA\n';h=header(text)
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
base_genome=genome;profiles=[];default_fields=0;default_pl_equal=0;controlled_fields=0;controlled_pl_equal=0;unsupported=0
cases=[('baseline_trans',230,[20,25],None,'',0,False),('homopolymer',230,[20,25],244,'A',8,False),('dinucleotide',230,[20,25],244,'AC',4,False),('trinucleotide',230,[20,25],243,'ACG',3,False),('octamer',230,[20,25],240,'ACGTACGA',2,False),('reverse_homopolymer',230,[20,25],244,'A',8,True),('left_boundary',0,[15,20],0,'A',8,False),('right_boundary',919,[60,65],992,'T',8,False),('long_repeat_rejection',230,[20,25],270,'A',30,False)]
for name,origin,offsets,insert,unit,count,reverse in cases:
 g=list(base_genome)
 if insert is not None:g[insert:insert+len(unit)*count]=unit*count
 genome=''.join(g);folder=W/name;folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('chr1',genome)]);rf=genome[origin:origin+81]
 seqs=[mutate(rf,[offsets[0]])]*10+[mutate(rf,[offsets[1]])]*10
 data=h+b''.join(record(name=f'r{i}',flag=16 if reverse else 0,pos=origin,seq=s,cigar=((81,0),),qual=bytes([40]*81)) for i,s in enumerate(seqs));bam.write_bytes(bgzf(data,31 if reverse else 60000));before=sha(bam),sha(fa)
 rel=lambda p:str(p.relative_to(R));index=pathlib.Path(str(bam)+'.bai');run(gatk+['BuildBamIndex','-I',rel(bam),'-O',rel(index)])
 rustbase=[binary,bam,fa,15,'--multi-snps','--caller-fixed-likelihoods'];native={};states={}
 for model in ['NONE','CONSERVATIVE']:
  p=proc(rustbase+['--pcr-model',model]);out=folder/f'rust-{model}.vcf';out.write_text(p.stdout);states[model]={'exit':p.returncode,'error':p.stderr.strip(),'command':[str(v).replace(str(R)+'/','') for v in rustbase+['--pcr-model',model]]}
  if p.returncode:assert p.returncode==2 and not p.stdout;native[model]={}
  else:native[model]=decode(out)[0]
 assert proc(rustbase).stdout==(folder/'rust-NONE.vcf').read_text()
 if name=='long_repeat_rejection':assert states['CONSERVATIVE']['exit']==2;unsupported+=1
 else:assert states['CONSERVATIVE']['exit']==0 and states['NONE']['exit']==0,(name,states)
 item={'case':name,'repeat_unit':unit,'repeat_count':count,'insert_zero_based':insert,'reverse_flag':reverse,'input_hashes':{rel(p):sha(p) for p in [bam,fa,pathlib.Path(str(fa)+'.fai'),fa.with_suffix('.dict'),index]},'rust':states,'comparisons':[]}
 for mode,args,model in [('default',[],'CONSERVATIVE'),('controlled_conservative',['--pair-hmm-implementation','EXACT','--pcr-indel-model','CONSERVATIVE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1'],'CONSERVATIVE'),('controlled_none',controlled,'NONE')]:
  out=folder/f'gatk-{mode}.vcf';cmd=gatk+['HaplotypeCaller','-R',rel(fa),'-I',rel(bam),'-O',rel(out)]+args;p=proc(cmd);(folder/f'{mode}.log').write_text(p.stdout+p.stderr);assert p.returncode==0,p.stderr[-3000:];original,meta=decode(out)
  comp=comparison(original,native[model]);summary={'mode':mode,'command':cmd,'matched_rust_model':model,'original_source':[l for l in meta if l.startswith('##source=')],'field_comparison':comp,'PL_by_rust_model':{m:{k:v.get('FORMAT/PL') for k,v in rows.items()} for m,rows in native.items()}}
  for rec in comp['records']:
   if states[model]['exit']==0:
    if mode=='default':default_fields+=1;default_pl_equal+=rec['fields'].get('FORMAT/PL',{}).get('status')=='equal'
    else:controlled_fields+=1;controlled_pl_equal+=rec['fields'].get('FORMAT/PL',{}).get('status')=='equal'
  if name=='baseline_trans' and mode=='default':
   key='chr1:251:T:A';assert native['CONSERVATIVE'][key]['FORMAT/PL']==original[key]['FORMAT/PL']=='387,0,390';assert native['NONE'][key]['FORMAT/PL']=='388,0,390'
  item['comparisons'].append(summary)
 assert before==(sha(bam),sha(fa));profiles.append(item)
# Unknown model must be an error, never a fallback to NONE.
folder=W/'baseline_trans';p=proc([binary,folder/'reads.bam',folder/'ref.fa',15,'--multi-snps','--pcr-model','UNKNOWN']);assert p.returncode==2 and not p.stdout
summary={'stage':87,'gatk_jar_sha256':sha(J),'profiles':profiles,'admitted_default_PL_equal':default_pl_equal,'admitted_default_site_comparisons':default_fields,'admitted_controlled_PL_equal':controlled_pl_equal,'admitted_controlled_site_comparisons':controlled_fields,'explicit_unsupported_contexts':unsupported,'unknown_model_rejected':True,'scope':'actual full HC default, controlled CONSERVATIVE and controlled NONE; rejected repeated assembly contexts remain rejected; all fields retained'}
(R/'docs/pcr-caller-e2e-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({k:v for k,v in summary.items() if k!='profiles'},indent=2))
