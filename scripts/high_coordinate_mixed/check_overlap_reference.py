"""Fresh BP_RESOLUTION/GVCF reference-confidence differential for locked artificial pairs."""
import argparse,hashlib,json,subprocess,time,os,statistics
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for n in ('case','fixture','reference-binary','caller-binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();case=a.case.resolve();out=a.output.resolve();f=a.fixture.resolve();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();lock=json.loads((case/'results.json').read_text());assert lock['complete'];assert sha(a.jar)==lock['binary_hashes']['jar'];out.mkdir(exist_ok=False);start=time.monotonic();r={'complete':False,'commands':{},'cases':{}}
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(n,cmd,rust=False):
 cmd=list(map(str,cmd));r['commands'][n]=cmd;q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if rust else {}));(out/(n+'.log')).write_text(q.stdout+q.stderr);save();assert q.returncode==0,q.stderr;return q.stdout
for c in ('agree','conflict','variable-quality','nonoverlap'):
 bam=case/(c+'.bam');assert sha(bam)==lock['cases'][c]['bam_sha256'];d=r['cases'][c]={'bam_sha256':sha(bam)}
 text=run(c+'-reference',[a.reference_binary.resolve(),bam,f/'ref.fa',900,1400],True);sites={'raw':{},'prepared':{}};blocks={'raw':[],'prepared':[]}
 for l in text.splitlines():
  x=l.split('\t');kind,label=x[:2]
  if kind=='SITE':sites[label][int(x[2])]={'DP':int(x[3]),'informative_depth':int(x[4]),'GQ':min(int(x[5]),99),'uncapped_GQ':int(x[5]),'PL':list(map(int,x[6].split(','))),'qualities':x[7] if len(x)>7 else ''}
  else:blocks[label].append({'POS':int(x[2]),'END':int(x[3]),'DP':int(x[4]),'MIN_DP':int(x[5]),'GQ':int(x[6]),'PL':list(map(int,x[7].split(',')))})
 broad={}
 for erc in ('BP_RESOLUTION','GVCF'):
  v=out/(c+'.'+erc+'.g.vcf');run(c+'-'+erc,['java','-Xmx512m','-jar',a.jar.resolve(),'HaplotypeCaller','-R',f/'ref.fa','-I',bam,'-L','artificialHigh:900-1400','-ERC',erc,'--create-output-variant-index','false','-O',v]);broad[erc]=[l for l in v.read_text().splitlines() if not l.startswith('#')]
 def parsed(line):
  x=line.split('\t');v=dict(zip(x[8].split(':'),x[9].split(':')));return int(x[1]),{k:list(map(int,v[k].split(','))) if k=='PL' else int(v[k]) for k in ('DP','GQ','PL')}
 perbase=dict(parsed(l) for l in broad['BP_RESOLUTION'] if l.split('\t')[4]=='<NON_REF>')
 d['perbase_differences']={label:[{'POS':pos,'Rust':{k:s[k] for k in ('DP','GQ','PL')},'Broad':perbase.get(pos)} for pos,s in ss.items() if {k:s[k] for k in ('DP','GQ','PL')}!=perbase.get(pos)] for label,ss in sites.items()}
 target=next(b for b in blocks['prepared'] if b['POS']<=1131<=b['END']);segment=[(pos,s) for pos,s in sites['prepared'].items() if target['POS']<=pos<=target['END']]
 d['target_block']=target;d['PL_min_positions']=[[pos for pos,s in segment if s['PL'][i]==target['PL'][i]] for i in range(3)]
 d['min_site_GQ']=min(s['GQ'] for pos,s in segment);d['neighbors']={label:{str(pos):s for pos,s in ss.items() if 1129<=pos<=1141 or 1167<=pos<=1170} for label,ss in sites.items()}
 d['blocks']=blocks;d['Broad_GVCF_rows']=broad['GVCF'];d['Broad_BP_reference_rows']=len(perbase)
 actual=run(c+'-caller',[a.caller_binary.resolve(),bam,f/'ref.fa','artificialHigh:900-1400'],True).splitlines();d['Rust_rows']=actual;d['all_rows_equal']=actual==broad['GVCF'];d['row_counts']=[len(actual),len(broad['GVCF'])];save();assert not d['perbase_differences']['prepared'];assert d['all_rows_equal']
r['complete']=True;save()
