#!/usr/bin/env python3
"""Local short indels in overlapping padded regions; independent fixed-GATK audit."""
import pathlib,json,subprocess,os,hashlib,random,collections
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/indel-ownership';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,env=None):return subprocess.run(list(map(str,cmd)),cwd=R,capture_output=True,text=True,timeout=240,env=env)
def run(cmd):
 p=proc(cmd);assert p.returncode==0,p.stderr[-4000:];return p.stdout
b=run([R/'scripts/cargo-local','test','--release','--locked','--test','bam_ownership_audit','--no-run','--message-format=json'])
binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bam_ownership_audit')
gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',J]
controlled=['--pair-hmm-implementation','EXACT','--pcr-indel-model','NONE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1']
rng=random.Random(470094);genome=''.join(rng.choice('ACGT') for _ in range(1000))
base_genome=genome
h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:r\tSM:sample_A\tPL:ILLUMINA\n')
def decode(path):
 out={}
 for line in path.read_text().splitlines():
  if line.startswith('#'):continue
  f=line.split('\t');key=tuple(f[i] for i in [0,1,3,4]);assert key not in out
  out[key]={k:v for k,v in zip(f[8].split(':'),f[9].split(':')) if k in ['GT','PL','GQ','AD']}
 return out
def native(folder,model):
 out=folder/f'native-{model}.vcf';trace=folder/f'native-{model}.tsv';out.unlink(missing_ok=True);trace.unlink(missing_ok=True)
 env=dict(os.environ,PATH='',GATK_RS_OWNERSHIP_BAM=str(folder/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(folder/'ref.fa'),GATK_RS_OWNERSHIP_MODEL=model,GATK_RS_OWNERSHIP_OUTPUT=str(out),GATK_RS_OWNERSHIP_TRACE=str(trace))
 p=proc([binary,'--ignored','--exact','audit','--nocapture'],env)
 if p.returncode:assert not out.exists() and not trace.exists()
 return p,out,trace
def fixture(name,sites,spans,n=5,change=None,gap=None):
 global genome
 genome=base_genome
 if name=='repeat_shift':genome=genome[:400]+'A'*50+genome[450:]
 folder=W/name;folder.mkdir(exist_ok=True);write_reference(folder/'ref.fa',[('chr1',genome)]);rows=[]
 for a,z in spans:
  for allele in range(2):
   for j in range(n):
    seq=list(genome[a:z])
    if allele:
     for pos in sites:
      if a<pos<=z:seq[pos-a-1]='ACGT'[('ACGT'.index(seq[pos-a-1])+1)%4]
    cig=((z-a,0),)
    if allele and gap and a<gap[1]<z:
     op,cut,size=gap;offset=cut-a
     if op=='I':
      ins=('A' if name=='repeat_shift' else next(b for b in 'ACGT' if b not in genome[cut-1:cut+1]))*size
      seq=seq[:offset]+list(ins)+seq[offset:];cig=((offset,0),(size,1),(z-cut,0))
     else:seq=seq[:offset]+seq[offset+size:];cig=((offset,0),(size,2),(z-cut-size,0))
    rows.append({'name':f'r{len(rows):03}','pos':a,'seq':''.join(seq),'cigar':cig,'qual':bytes([40]*len(seq))})
 rows.sort(key=lambda r:(r['pos'],r['name']))
 if change:change(rows)
 payload=bgzf(h+b''.join(record(**r) for r in rows),31)
 if name=='late_crc':
  data=bytearray(payload);at=0;blocks=[]
  while at<len(data):nbytes=int.from_bytes(data[at+16:at+18],'little')+1;blocks.append((at,nbytes));at+=nbytes
  at,nbytes=blocks[-2];data[at+nbytes-8]^=1;payload=bytes(data)
 if name=='late_truncation':payload=payload[:-35]
 (folder/'reads.bam').write_bytes(payload)
 return folder
cases=[
 ('insertion_other_snp',[651],[(385,500),(600,736),(385,736)],('I',450,1)),
 ('deletion_other_snp',[651],[(385,500),(600,736),(385,736)],('D',450,1)),
 ('insertion_left_snp',[251],[(185,300),(400,536),(185,536)],('I',450,1))]
def retain_local_alternates_and_shared_reference(rows):
 # The long reads shared between cores carry reference sequence. Alternate
 # evidence is local, so clipping never has to remove an indel or its anchor.
 rows[:] = [r for r in rows if len(r['seq'])<250 or
            (len(r['cigar'])==1 and r['seq']==genome[r['pos']:r['pos']+len(r['seq'])])]
profiles=[]
for name,sites,spans,gap in cases:
 folder=fixture(name,sites,spans,gap=gap,change=retain_local_alternates_and_shared_reference);bam=folder/'reads.bam';fa=folder/'ref.fa';attempts={m:native(folder,m) for m in ['CONSERVATIVE','NONE']}
 run(gatk+['BuildBamIndex','-I',bam,'-O',str(bam)+'.bai'])
 item={'case':name,'input_hashes':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [bam,fa]},'comparisons':[]}
 for mode,args,model in [('default',[],'CONSERVATIVE'),('controlled',controlled,'NONE')]:
  p,out,trace=attempts[model];original=folder/f'original-{mode}.vcf';igv=folder/f'original-{mode}.igv';pairs=folder/f'original-{mode}.pairs'
  cmd=gatk+['HaplotypeCaller','-R',fa,'-I',bam,'-O',original,'--assembly-region-out',igv,'--pair-hmm-results-file',pairs]+args;run(cmd)
  result={'mode':mode,'native_exit':p.returncode,'error':p.stderr[-1800:] if p.returncode else '', 'command':[str(v).replace(str(R)+'/','') for v in cmd]}
  if not p.returncode:
   rows=[s.split('\t') for s in trace.read_text().splitlines()];nr=[(int(s[1]),int(s[2])) for s in rows if s[0]=='REGION' and s[5]=='1']
   gr=[]
   for line in igv.read_text().splitlines()[2:]:
    c,a,z,feature,state=line.split('\t')
    if feature.startswith('size=') and float(state)>0:gr.append((int(a)+1,int(z)))
   windows={s[1]:(int(s[2]),int(s[3]),s[4]) for s in rows if s[0]=='WINDOW'}
   dump=[s.split() for s in pairs.read_text().splitlines() if s and not s.startswith('#')]
   refs=list(dict.fromkeys(s[0] for s in dump if s[0] in genome));gw=[(genome.index(r)+1,genome.index(r)+len(r)) for r in refs]
   details=[]
   for rid,(a,z,ref) in windows.items():
    nh=[s[2] for s in rows if s[0]=='HAP' and s[1]==rid]
    # Assign original rows by their independently recovered reference window.
    original_ref=next((r for r in refs if genome.index(r)+1==a),None)
    # Unique unchanged flanks assign all original rows independently of haplotype order.
    buckets={r:[] for r in refs}
    for d in dump:
     matches=[r for r in refs if d[0][:15]==r[:15] and d[0][-15:]==r[-15:]]
     assert len(matches)==1, 'ambiguous original diagnostic window'
     buckets[matches[0]].append(d)
    block=buckets.get(original_ref,[])
    oh=list(dict.fromkeys(d[0] for d in block));oreads=[]
    if oh:
     for i in range(0,len(block),len(oh)):
      group=block[i:i+len(oh)];assert [s[0] for s in group]==oh
      s=group[0];oreads.append('\t'.join([s[1]]+[','.join(str(ord(c)-33) for c in q) for q in s[2:6]]))
    nreads=['\t'.join(s[5:]) for s in rows if s[0]=='READ' and s[1]==rid]
    details.append({'native_window':[a,z],'original_window':None if original_ref is None else [genome.index(original_ref)+1,genome.index(original_ref)+len(original_ref)],'candidates_equal':set(nh)==set(oh),'prepared_read_multisets_equal':collections.Counter(nreads)==collections.Counter(oreads),'native_reads':len(nreads),'original_reads':len(oreads)})
   original_calls=decode(original);native_calls=decode(out);diff=[]
   for key in sorted(original_calls.keys()|native_calls.keys()):
    for field in ['GT','PL','GQ','AD']:
     v=original_calls.get(key,{}).get(field);n=native_calls.get(key,{}).get(field)
     if v!=n:diff.append({'site':key,'field':field,'gatk':v,'rust':n})
   result.update(native_regions=nr,original_regions=gr,regions_equal=nr==gr,windows_equal=sorted((a,z) for a,z,r in windows.values())==sorted(gw),evidence=details,target_differences=diff,records=len(native_calls))
   core_rows=[s for s in rows if s[0]=='REGION']
   ownership=[]
   for r in [s for s in rows if s[0]=='OWN']:
    current,owner,pos=int(r[1]),int(r[2]),int(r[3])
    matches=[i for i,(a,z) in enumerate(gr) if a<=pos<=z]
    native_core=(int(core_rows[owner][1]),int(core_rows[owner][2]))
    assert len(matches)==1 and native_core==gr[matches[0]]
    ownership.append({'assembly_region_index':current,'owner_core':native_core,'position':pos,'REF':r[4],'ALT':r[5],'foreign':current!=owner})
   assert len(gr)==2, 'fixture must exercise two active cores'
   padded=[(int(s[3]),int(s[4])) for s in rows if s[0]=='REGION' and s[5]=='1']
   assert padded[0][1]>=padded[1][0], 'padded spans must overlap'
   result['overlapping_padded_spans']=padded
   result['ownership']=ownership
   result['shared_reads']=len({s[2] for s in rows if s[0]=='ATTACH' and sum(1 for t in rows if t[0]=='ATTACH' and t[2]==s[2])>1})
   assert result['shared_reads']>0
   result['unique_final_positions']=len(native_calls)==len({k[1] for k in native_calls})
   result['strict_pass']=nr==gr and result['windows_equal'] and all(d['candidates_equal'] and d['prepared_read_multisets_equal'] for d in details) and not diff
  else:result['strict_pass']=False
  item['comparisons'].append(result)
 profiles.append(item);print(name,[(c['mode'],c['strict_pass'],c.get('target_differences',c['error'])) for c in item['comparisons']],flush=True)
 (W/'checkpoint.json').write_text(json.dumps(profiles,indent=2)+'\n')
negative=[]
def paired(rs):rs[-1]['flag']=1
def lowq(rs):rs[-1]['qual']=bytes([17]*len(rs[-1]['seq']))
def duplicate(rs):rs[-1]['name']=rs[0]['name']
for name,sites,spans,change,gap in [
 ('paired',[251,351],[(200,401),(210,391)],paired,None),
 ('partial_sites',[251,261,351],[(200,401),(255,381)],None,None),
 ('anchor_removed',[651],[(385,736),(405,716)],None,('I',450,1)),
 ('deletion_anchor_removed',[651],[(385,736),(405,716)],None,('D',450,1)),
 ('foreign_indel',[551],[(385,636),(425,606)],None,('I',450,1)),
 ('core_endpoint',[1000],[(899,1000),(929,1000)],None,None),
 ('repeat_shift',[],[(365,536),(375,526)],None,('I',449,1)),
 ('late_crc',[251,351],[(200,401),(210,391)],None,None),
 ('late_truncation',[251,351],[(200,401),(210,391)],None,None)]:
 folder=fixture(name,sites,spans,change=change,gap=gap)
 for model in ['CONSERVATIVE','NONE']:
  p,out,trace=native(folder,model);assert p.returncode!=0,(name,model)
  negative.append({'case':name,'model':model,'exit':p.returncode,'error':p.stderr[-1800:],'no_output_or_trace':not out.exists() and not trace.exists()})
 if name in ['anchor_removed','deletion_anchor_removed','foreign_indel','core_endpoint','repeat_shift']:
  bam=folder/'reads.bam';fa=folder/'ref.fa';run(gatk+['BuildBamIndex','-I',bam,'-O',str(bam)+'.bai'])
  for mode,args in [('default',[]),('controlled',controlled)]:
   out=folder/f'original-{mode}.vcf';igv=folder/f'original-{mode}.igv';run(gatk+['HaplotypeCaller','-R',fa,'-I',bam,'-O',out,'--assembly-region-out',igv]+args)
   core=[]
   for line in igv.read_text().splitlines()[2:]:
    _,a,z,feature,state=line.split('\t')
    if feature.startswith('size=') and float(state)>0:core.append((int(a)+1,int(z)))
   calls=decode(out)
   if name=='core_endpoint':assert any(z==1000 for a,z in core)
   negative.append({'case':name,'original_mode':mode,'original_active_cores':core,'original_calls':[{'site':list(k),'fields':v} for k,v in calls.items()],'native_not_promoted':True})
result={'stage':97,'public_opt_in_enabled':False,'profiles':profiles,'negative_checks':negative,'strict_gate_passed':all(c['strict_pass'] for p in profiles for c in p['comparisons']),'original_intermediates_used_by_native':False}
(R/'docs/indel-ownership-results.json').write_text(json.dumps(result,indent=2)+'\n');print('strict gate',result['strict_gate_passed'])

raise SystemExit(0 if result["strict_gate_passed"] else 1)
