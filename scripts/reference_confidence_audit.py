#!/usr/bin/env python3
"""Prepared-read Rust module vs unchanged GATK BP_RESOLUTION and GVCF rows."""
import argparse,pathlib,subprocess,random,json,hashlib
from bam_fixtures import bgzf,header,record
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==pin
PY=R/'upstream/csi-oracle-venv/bin/python';EX=R/'target/debug/examples/reference_confidence_probe'
def run(args,env=None):return subprocess.run(list(map(str,args)),capture_output=True,text=True,env=env,timeout=180)
def ok(args,env=None):
 r=run(args,env);assert r.returncode==0,(args,r.stderr[-2000:]);return r
rng=random.Random(710701);random_ref=''.join(rng.choice('ACGT') for _ in range(1600))
# (case, reference, interval, prepared [start,end,count,quality])
cases=[('tail8',random_ref,(301,750),[(300,750,8,40)]),('padded8',random_ref,(301,750),[(290,780,8,40)]),('depth1q20',random_ref,(301,750),[(300,750,1,20)]),('depth3q30',random_ref,(301,750),[(300,750,3,30)]),('cap50q60',random_ref,(301,750),[(300,750,50,60)]),('staggered',random_ref,(301,750),[(300,750,8,40),(380,630,5,40),(420,690,9,30)]),('median_round',random_ref,(301,750),[(300,750,24,40),(520,750,1,40)]),('band99',random_ref,(301,750),[(300,750,32,40),(520,750,1,40)]),('gap',random_ref,(301,750),[(300,400,3,40),(600,750,5,40)]),('contig_end',random_ref,(1451,1600),[(1450,1600,8,40)]),('repeat','A'*1600,(301,750),[(300,750,8,40)]),('empty',random_ref,(301,750),[])]
reports=[];guards=[]
for name,ref,(start,end),groups in cases:
 d=O/name;d.mkdir();write_reference(d/'ref.fa',[('chr1',ref)]);(d/'ref.txt').write_text(ref+'\n');prepared=[];reads=[]
 for lo,hi,count,q in groups:
  for i in range(count):
   seq=ref[lo:hi];prepared.append(f'{lo}\t{seq}\t'+','.join([str(q)]*len(seq)))
   reads.append((lo,record(name=f'r{len(reads):04}',pos=lo,seq=seq,cigar=((hi-lo,0),),qual=bytes([q]*(hi-lo)))))
 h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:REF\tPL:ILLUMINA\n',refs=(('chr1',1600),));(d/'reads.bam').write_bytes(bgzf(h+b''.join(r for _,r in sorted(reads,key=lambda x:x[0])),47));(d/'reads.tsv').write_text('\n'.join(prepared)+('\n' if prepared else ''))
 ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',d/'reads.bam'])
 rust=ok([EX,d/'ref.txt',d/'reads.tsv',start,end],{'PATH':''}).stdout;(d/'rust.tsv').write_text(rust)
 sites=[];blocks=[]
 for l in rust.splitlines():
  f=l.split('\t')
  if f[0]=='S':sites.append([int(f[1]),int(f[2]),int(f[4]),list(map(int,f[5].split(',')))])
  else:blocks.append([*map(int,f[1:6]),list(map(int,f[6].split(',')))])
 originals={}
 for mode in ['BP_RESOLUTION','GVCF']:
  path=d/(mode+'.vcf');r=ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',d/'ref.fa','-I',d/'reads.bam','-L',f'chr1:{start}-{end}','-ERC',mode,'-O',path]);(d/(mode+'.log')).write_text(r.stderr)
  parsed=[];raw=[]
  for l in path.read_text().splitlines():
   if l.startswith('#'):continue
   raw.append(l);f=l.split('\t');assert f[4]=='<NON_REF>';v=dict(zip(f[8].split(':'),f[9].split(':')));info=dict(x.split('=',1) for x in f[7].split(';')) if f[7]!='.' else {};pl=list(map(int,v['PL'].split(',')))
   assert v['GT']=='0/0'
   if mode=='BP_RESOLUTION':
    assert v['AD']==v['DP']+',0';parsed.append([int(f[1]),int(v['DP']),int(v['GQ']),pl])
   else:parsed.append([int(f[1]),int(info.get('END',f[1])),int(v['DP']),int(v['MIN_DP']),int(v['GQ']),pl])
  actual=sites if mode=='BP_RESOLUTION' else blocks
  if parsed!=actual:
   differences=[(x,y) for x,y in zip(actual,parsed) if x!=y];raise AssertionError((name,mode,len(actual),len(parsed),differences[:5]))
  originals[mode]=raw
 reports.append({'case':name,'groups':groups,'interval':[start,end],'sites':len(sites),'blocks':blocks,'original_rows':originals,'input_hashes':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [d/'reads.bam',d/'reads.tsv',d/'ref.fa']}})
 print(name,'sites',len(sites),'blocks',len(blocks),'exact',flush=True)
# Only prepared evidence is accepted; refusal must emit no diagnostic rows.
d=O/'tail8';original=(d/'reads.tsv').read_text()
for name,text,start,end in [('mismatch',original.replace('\t'+random_ref[300:750],'\tN'+random_ref[301:750],1),301,750),('low_quality',original.replace('40','19'),301,750),('bad_coordinate',original,0,750),('past_end',original,301,1601),('bad_cardinality','300\tACGT\t40\n',301,750)]:
 path=O/(name+'.tsv');path.write_text(text);r=run([EX,d/'ref.txt',path,start,end],{'PATH':''});assert r.returncode==2 and not r.stdout;guards.append({'case':name,'error':r.stderr.strip()})
(O/'results.json').write_text(json.dumps({'jar_sha256':pin,'cases':reports,'guards':guards,'scope':'prepared exact-reference reads only; no BAM runtime or variant gVCF'},indent=2)+'\n');print('PASS',len(reports),'cases',sum(c['sites'] for c in reports),'sites',sum(len(c['blocks']) for c in reports),'blocks',len(guards),'refusals')
