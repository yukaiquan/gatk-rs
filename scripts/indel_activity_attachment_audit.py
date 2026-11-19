#!/usr/bin/env python3
"""Independent varied-span short-indel activity/attachment integration vs complete fixed GATK."""
import pathlib,json,subprocess,os,hashlib,random,collections
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/indel-activity-attachment';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,env=None):return subprocess.run(list(map(str,cmd)),cwd=R,capture_output=True,text=True,timeout=240,env=env)
def run(cmd):
 p=proc(cmd);assert p.returncode==0,p.stderr[-4000:];return p.stdout
b=run([R/'scripts/cargo-local','test','--release','--locked','--test','bam_indel_activity_audit','--no-run','--message-format=json'])
binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bam_indel_activity_audit')
gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',J]
controlled=['--pair-hmm-implementation','EXACT','--pcr-indel-model','NONE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1']
rng=random.Random(470094);genome=''.join(rng.choice('ACGT') for _ in range(1000))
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
 env=dict(os.environ,PATH='',GATK_RS_INDEL_ACTIVITY_BAM=str(folder/'reads.bam'),GATK_RS_INDEL_ACTIVITY_FASTA=str(folder/'ref.fa'),GATK_RS_INDEL_ACTIVITY_MODEL=model,GATK_RS_INDEL_ACTIVITY_OUTPUT=str(out),GATK_RS_INDEL_ACTIVITY_TRACE=str(trace))
 p=proc([binary,'--ignored','--exact','audit','--nocapture'],env)
 if p.returncode:assert not out.exists() and not trace.exists()
 return p,out,trace
def fixture(name,sites,spans,n=5,change=None,gap=None):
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
      ins=next(b for b in 'ACGT' if b not in genome[cut-1:cut+1])*size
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
 ('insertion',[],[(365,536),(425,506)],('I',450,1)),
 ('deletion',[],[(365,536),(425,506)],('D',450,1)),
 ('mixed_ins',[431],[(385,546),(410,501)],('I',450,1)),
 ('mixed_del',[431],[(385,546),(410,501)],('D',450,1)),
 ('outer_insertion',[431],[(200,701),(410,491)],('I',450,1)),
 ('near_left',[21],[(0,101),(5,81)],('I',40,1)),
 ('near_right',[941],[(899,1000),(929,990)],('D',960,1)),
 ('two_regions',[651],[(165,336),(225,306),(600,701),(630,681)],('I',250,1)),
 ('short_deletion',[431],[(365,536),(410,501)],('D',450,3))]
profiles=[]
for name,sites,spans,gap in cases:
 folder=fixture(name,sites,spans,gap=gap);bam=folder/'reads.bam';fa=folder/'ref.fa';attempts={m:native(folder,m) for m in ['CONSERVATIVE','NONE']}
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
    # Full PairHMM dump orders regions consecutively. Separate independently by
    # the unique reference haplotype present in each row block, including indels.
    groups=[];current=[];current_ref=None
    for d in dump:
     if d[0] in refs and current_ref is not None and d[0]!=current_ref:
      groups.append(current);current=[]
     if d[0] in refs:current_ref=d[0]
     current.append(d)
    if current:groups.append(current)
    block=next((g for g in groups if any(d[0]==original_ref for d in g)),[])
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
 ('paired',[431],[(365,536),(410,501)],paired,('I',450,1)),
 ('low_quality',[431],[(365,536),(410,501)],lowq,('D',450,1)),
 ('duplicate',[431],[(365,536),(410,501)],duplicate,('I',450,1)),
 ('partial_sites',[431],[(365,536),(440,501)],None,('I',450,1)),
 ('overlapping_cores',[551],[(385,636),(425,506)],None,('I',450,1)),
 ('three_regions',[501,751],[(165,336),(480,531),(730,781)],None,('I',250,1)),
 ('late_crc',[431],[(365,536),(410,501)],None,('I',450,1)),
 ('late_truncation',[431],[(365,536),(410,501)],None,('D',450,1))]:
 folder=fixture(name,sites,spans,change=change,gap=gap)
 for model in ['CONSERVATIVE','NONE']:
  p,out,trace=native(folder,model);assert p.returncode!=0,(name,model)
  negative.append({'case':name,'model':model,'exit':p.returncode,'error':p.stderr[-1800:],'no_output_or_trace':not out.exists() and not trace.exists()})
result={'stage':95,'public_opt_in_enabled':False,'profiles':profiles,'negative_checks':negative,'strict_gate_passed':all(c['strict_pass'] for p in profiles for c in p['comparisons']),'original_intermediates_used_by_native':False}
(R/'docs/indel-activity-attachment-results.json').write_text(json.dumps(result,indent=2)+'\n');print('strict gate',result['strict_gate_passed'])

raise SystemExit(0 if result["strict_gate_passed"] else 1)
