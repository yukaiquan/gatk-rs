#!/usr/bin/env python3
"""3-5 same-BAM Rust cohorts, one/two contributors, independent full original rows."""
import argparse,pathlib,json,hashlib,subprocess,random,concurrent.futures
import pysam
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--previous',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==pin
EX=R/'target/debug/examples/rust_joint_dev';SNP=R/'target/debug/examples/isolated_snp_gvcf_dev';IV='chr1:301-750'
def run(cmd,rust=False):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env={'PATH':''} if rust else None,timeout=180)
def ok(cmd,rust=False):
 r=run(cmd,rust);assert r.returncode==0,(cmd,r.stderr[-2500:]);return r.stdout
def java(tool,ref,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',ref,*args])
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def snap():return {str(p):sha(p) for p in O.rglob('*') if p.is_file()}
guards=[]
def reject(name,cmd):
 before=snap();r=run(cmd,True);assert r.returncode==2 and not r.stdout and snap()==before,(name,r.returncode,r.stderr);guards.append({'case':name,'error':r.stderr.strip()})
reports=[]
for count in [3,4,5]:
 for contributors in [1,2]:
  case=f'n{count}_c{contributors}';d=O/case;d.mkdir();rng=random.Random(710701);genome=''.join(rng.choice('ACGT') for _ in range(1600));write_reference(d/'ref.fa',[('chr1',genome)]);ref=d/'ref.fa'
  text=ref.read_text();ref.write_text(text.replace(text.splitlines()[0],'>chr1',1));fai=(d/'ref.fa.fai').read_text().split('\t');fai[2]='6';(d/'ref.fa.fai').write_text('\t'.join(fai))
  bams=[];sources=[];original=[];sample_reports=[]
  for i in range(count):
   name=['Z','M','H','D','A'][i];reads=[]
   spans=[(360,650),(380,630)] if i<contributors else [[(300,750)],[(290,780)],[(280,760)],[(295,770)]][i-contributors]
   amounts=([9,6] if i==0 else [5,8]) if i<contributors else [[3,0],[8,0],[12,0],[20,0]][i-contributors]
   for start,end in spans:
    for allele,n in enumerate(amounts):
     for j in range(n):
      seq=list(genome[start:end])
      if allele:seq[499-start]='ACGT'[('ACGT'.index(seq[499-start])+1)%4]
      b=bytearray(record(name=f'r{len(reads):03}',pos=start,seq=''.join(seq),cigar=((end-start,0),),qual=bytes([40]*len(seq)),flag=16 if i<contributors and j%3==0 else 0));b[13]=40 if i%2==0 else 60;reads.append(bytes(b))
   h=header(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:{name}\tPL:ILLUMINA\n',refs=(('chr1',1600),));bam=d/(name+'.bam');bam.write_bytes(bgzf(h+b''.join(reads),47));pysam.index(str(bam));bams.append(bam)
   g=d/(name+'.rust.g.vcf');j=d/(name+'.original.g.vcf');java('HaplotypeCaller',ref,'-I',bam,'-L',IV,'-ERC','GVCF','-O',j)
   ok([SNP,bam,ref,IV,g] if i<contributors else [EX,'reference',ref,bam,IV,g],True);assert rows(g)==rows(j),(case,name,rows(g),rows(j));sources.append(g);original.append(j)
   with pysam.VariantFile(str(g)) as reader:assert len(list(reader))==len(rows(j))
   sample_reports.append({'sample':name,'contributor':i<contributors,'depth':len(reads),'mapq':40 if i%2==0 else 60,'rows':rows(g),'bam_sha256':sha(bam),'original_sha256':sha(j)})
  hashes={str(p):sha(p) for p in [ref,*bams,*sources,*original]}
  def compare(order):
   key=''.join(map(str,order));m=d/(key+'.original.merge.vcf');j=d/(key+'.original.joint.vcf');rm=d/(key+'.rust.merge.vcf');rj=d/(key+'.rust.joint.vcf')
   java('CombineGVCFs',ref,*[x for i in order for x in ['-V',original[i]]],'-O',m);java('GenotypeGVCFs',ref,'-V',m,'-O',j)
   for mode,out in [('merge',rm),('joint',rj)]:ok([EX,mode,ref,out,*[sources[i] for i in order]],True)
   assert rows(rm)==rows(m),(case,key,'merge',rows(rm),rows(m));assert rows(rj)==rows(j),(case,key,'joint',rows(rj),rows(j))
   with pysam.VariantFile(str(rj)) as reader:assert len(list(reader))==1 and list(reader.header.samples)==sorted(x['sample'] for x in sample_reports)
   return {'order':order,'merged_rows':rows(rm),'final_rows':rows(rj)}
  orders=[list(range(count)),list(reversed(range(count))),list(range(1,count))+[0]]
  with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:comparisons=list(pool.map(compare,orders))
  out=d/'direct.vcf';ok([EX,'bam',ref,out,IV,'--contributors',contributors,*bams],True);assert rows(out)==comparisons[0]['final_rows']
  if contributors==2:
   default=d/'default.vcf';ok([EX,'bam',ref,default,IV,bams[1],bams[0],*bams[2:]],True);assert rows(default)==rows(out)
  assert hashes=={str(p):sha(p) for p in [ref,*bams,*sources,*original]}
  for mode in ['merge','joint','bam']:
   tail=[IV,'--contributors',contributors,*bams] if mode=='bam' else sources
   existing=d/(mode+'existing.vcf');existing.write_text('keep\n');reject(case+mode+'existing',[EX,mode,ref,existing,*tail])
   side=d/(mode+'side.vcf');pathlib.Path(str(side)+'.idx').write_text('keep\n');reject(case+mode+'side',[EX,mode,ref,side,*tail])
   reject(case+mode+'missingparent',[EX,mode,ref,d/'absent'/'new.vcf',*tail])
  bad=d/'late-bad.g.vcf';bad.write_text(sources[-1].read_text().replace('ID=PL,Number=G','ID=PL,Number=R'))
  for mode in ['merge','joint']:
   for exists in [False,True]:
    dest=d/(mode+str(exists)+'bad.vcf')
    if exists:dest.write_text('keep\n')
    reject(case+mode+'bad'+str(exists),[EX,mode,ref,dest,*sources[:-1],bad])
  truncated=d/'late-bad.bam';truncated.write_bytes(bams[-1].read_bytes()[:90]);reject(case+'late-bam',[EX,'bam',ref,d/'late.vcf',IV,'--contributors',contributors,*bams[:-1],truncated])
  reject(case+'wrong-bam-role',[EX,'bam',ref,d/'role.vcf',IV,'--contributors',contributors,*bams[:-1],bams[0]])
  reports.append({'case':case,'count':count,'contributors':contributors,'samples':sample_reports,'comparisons':comparisons,'direct_rows':rows(out),'hashes':hashes});print(case,'full pipeline exact',flush=True)
# Cardinality, unsupported roles and mixed sources must remain fail-closed.
d=O/'n5_c2';ref=d/'ref.fa';sources=[d/(n+'.rust.g.vcf') for n in ['Z','M','H','D','A']];bams=[d/(n+'.bam') for n in ['Z','M','H','D','A']]
for n in [0,2,6]:reject('count'+str(n),[EX,'joint',ref,O/('count'+str(n)+'.vcf'),*(sources+[sources[-1]])[:n]])
for n in [0,3,6]:reject('contributors'+str(n),[EX,'bam',ref,O/('contributors'+str(n)+'.vcf'),IV,'--contributors',n,*bams])
reject('zero_contributors',[EX,'joint',ref,O/'zero.vcf',*sources[2:]])
third=O/'third-snp.g.vcf';third.write_text(sources[0].read_text().replace('\tZ\n','\tX\n'));reject('three_contributors',[EX,'joint',ref,O/'three.vcf',*sources[:2],third,*sources[3:]])
reject('mixed_original',[EX,'joint',ref,O/'mixed.vcf',*sources[:-1],d/'A.original.g.vcf'])
reject('duplicate_samples',[EX,'joint',ref,O/'duplicate.vcf',*sources[:-1],sources[-2]])
# Previous exact three-sample two-contributor files, all six orders, unchanged.
previous=json.loads((a.previous/'results.json').read_text());regression=[]
for f in previous['families']:
 d=a.previous.resolve()/f['case'];ref=pathlib.Path(next(x for x in f['inputs'] if x.endswith('ref.fa')));src=[d/f'sample{i}.g.vcf' for i in range(3)]
 for i,expected in enumerate(f['orders']):
  for mode,key in [('merge','merged_rows'),('joint','final_rows')]:
   dest=O/(f['case']+str(i)+mode+'.vcf');ok([EX,mode,ref,dest,*[src[j] for j in expected['order']]],True);assert rows(dest)==expected[key];regression.append({'case':f['case'],'order':expected['order'],'mode':mode,'exact':True})
(O/'results.json').write_text(json.dumps({'jar_sha256':pin,'families':reports,'guards':guards,'previous_regression':regression,'scope':'same-ALT single-SNP 3-5 samples; one or two explicit contributors, no runtime fallback'},indent=2)+'\n');print('PASS',len(reports),'families',sum(len(x['comparisons']) for x in reports),'orders',len(guards),'guards',len(regression),'previous checks')
