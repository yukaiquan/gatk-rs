#!/usr/bin/env python3
"""Independent varied-span SNP activity/attachment integration vs complete fixed GATK."""
import pathlib,json,subprocess,os,hashlib,random,collections
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/activity-attachment';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,env=None):return subprocess.run(list(map(str,cmd)),cwd=R,capture_output=True,text=True,timeout=240,env=env)
def run(cmd):
 p=proc(cmd);assert p.returncode==0,p.stderr[-4000:];return p.stdout
b=run([R/'scripts/cargo-local','test','--release','--locked','--test','bam_activity_candidate_audit','--no-run','--message-format=json'])
binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bam_activity_candidate_audit')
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
 env=dict(os.environ,PATH='',GATK_RS_ACTIVITY_BAM=str(folder/'reads.bam'),GATK_RS_ACTIVITY_FASTA=str(folder/'ref.fa'),GATK_RS_ACTIVITY_MODEL=model,GATK_RS_ACTIVITY_OUTPUT=str(out),GATK_RS_ACTIVITY_TRACE=str(trace))
 p=proc([binary,'--ignored','--exact','audit','--nocapture'],env)
 if p.returncode:assert not out.exists() and not trace.exists()
 return p,out,trace
def fixture(name,sites,spans,n=5,change=None):
 folder=W/name;folder.mkdir(exist_ok=True);write_reference(folder/'ref.fa',[('chr1',genome)]);rows=[]
 for a,z in spans:
  for allele in range(2):
   for j in range(n):
    seq=list(genome[a:z])
    if allele:
     for pos in sites:
      if a<pos<=z:seq[pos-a-1]='ACGT'[('ACGT'.index(seq[pos-a-1])+1)%4]
    rows.append({'name':f'r{len(rows):03}','pos':a,'seq':''.join(seq),'cigar':((z-a,0),),'qual':bytes([40]*(z-a))})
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
cases=[('different_spans',[251],[(200,301),(230,281)]),('partial_window',[251],[(240,301),(200,261)]),('outer_clipping',[451],[(200,701),(410,491)]),('two_regions',[251,651],[(210,291),(230,281),(610,691),(630,681)]),('bridge_regions',[251,601],[(200,650),(230,280),(580,630)]),('near_left',[16],[(0,61),(5,46)]),('near_right',[985],[(939,1000),(954,995)]),('cis_two_snps',[251,261],[(210,301),(240,281)])]
profiles=[]
for name,sites,spans in cases:
 folder=fixture(name,sites,spans);bam=folder/'reads.bam';fa=folder/'ref.fa';attempts={m:native(folder,m) for m in ['CONSERVATIVE','NONE']}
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
    block=[]
    if original_ref:
     for d in dump:
      if len(d[0])==len(original_ref) and sum(u!=v for u,v in zip(d[0],original_ref))<=len(sites):block.append(d)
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
for name,sites,spans,change in [('paired',[251],[(200,301),(230,281)],paired),('low_quality',[251],[(200,301),(230,281)],lowq),('duplicate',[251],[(200,301),(230,281)],duplicate),('partial_sites',[251,271],[(200,301),(230,261)],None),('overlapping_cores',[251,351],[(200,401),(230,281)],None),('three_regions',[251,501,751],[(230,281),(480,531),(730,781)],None),('late_crc',[251],[(200,301),(230,281)],None),('late_truncation',[251],[(200,301),(230,281)],None)]:
 folder=fixture(name,sites,spans,change=change)
 for model in ['CONSERVATIVE','NONE']:
  p,out,trace=native(folder,model);assert p.returncode!=0,(name,model)
  negative.append({'case':name,'model':model,'exit':p.returncode,'error':p.stderr[-1800:],'no_output_or_trace':not out.exists() and not trace.exists()})
result={'stage':94,'public_opt_in_enabled':False,'profiles':profiles,'negative_checks':negative,'strict_gate_passed':all(c['strict_pass'] for p in profiles for c in p['comparisons']),'original_intermediates_used_by_native':False}
(R/'docs/activity-attachment-results.json').write_text(json.dumps(result,indent=2)+'\n');print('strict gate',result['strict_gate_passed'])

raise SystemExit(0 if result["strict_gate_passed"] else 1)
