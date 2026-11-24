#!/usr/bin/env python3
"""Same-BAM pure Rust joint workflow; pinned Java only supplies independent oracles."""
import argparse,pathlib,json,subprocess,hashlib,random,itertools,concurrent.futures
import pysam
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--boundary',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);F=a.boundary.resolve()
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==pin
EX=R/'target/debug/examples/rust_joint_dev';SNP=R/'target/debug/examples/isolated_snp_gvcf_dev';OLD=R/'target/debug/examples/native_cohort_many_dev';REF=R/'target/debug/examples/reference_only_bam_dev';IV='chr1:301-750'
def run(cmd,rust=False):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env={'PATH':''} if rust else None,timeout=180)
def ok(cmd,rust=False):
 r=run(cmd,rust);assert r.returncode==0,(cmd,r.stderr[-2500:]);return r.stdout
def java(tool,ref,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',ref,*args])
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def snapshot():return {str(p):digest(p) for p in O.rglob('*') if p.is_file()}
guards=[]
def reject(name,args):
 before=snapshot();r=run(args,True);assert r.returncode==2 and not r.stdout and snapshot()==before,(name,r.returncode,r.stderr);guards.append({'case':name,'error':r.stderr.strip()})
families=[('original_edge',F/'ref.fa',[F/(n+'.bam') for n in 'ABC'])]
for case,counts,depth,padded in [('asymmetric',[(9,6),(3,8)],3,False),('padded',[(5,5),(7,7)],12,True)]:
 d=O/case;d.mkdir();rng=random.Random(710701);ref=''.join(rng.choice('ACGT') for _ in range(1600));write_reference(d/'ref.fa',[('chr1',ref)])
 # Native common reader requires a plain FASTA title. Keep FAI offset correct.
 text=(d/'ref.fa').read_text();old=text.splitlines()[0];(d/'ref.fa').write_text(text.replace(old,'>chr1',1));fai=(d/'ref.fa.fai').read_text().split('\t');fai[2]='6';(d/'ref.fa.fai').write_text('\t'.join(fai))
 for sample,name in enumerate(['Z','M','A']):
  reads=[];spans=[(290,780) if padded else (300,750)] if sample==2 else [(360,650),(380,630)]
  for start,end in spans:
   for allele,n in enumerate([depth,0] if sample==2 else counts[sample]):
    for i in range(n):
     seq=list(ref[start:end])
     if allele:seq[499-start]='ACGT'[('ACGT'.index(seq[499-start])+1)%4]
     b=bytearray(record(name=f'r{len(reads):03}',pos=start,seq=''.join(seq),cigar=((end-start,0),),qual=bytes([40]*len(seq)),flag=16 if sample!=2 and i%3==0 else 0));b[13]=40 if case=='asymmetric' else 60;reads.append(bytes(b))
  h=header(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:{name}\tPL:ILLUMINA\n',refs=(('chr1',1600),));bam=d/(name+'.bam');bam.write_bytes(bgzf(h+b''.join(reads),47));pysam.index(str(bam))
 families.append((case,d/'ref.fa',[d/(n+'.bam') for n in ['Z','M','A']]))
reports=[]
for case,ref,bams in families:
 d=O/case;d.mkdir(exist_ok=True);sources=[];original=[];samples=[];hashes={str(x):digest(x) for x in [ref,*bams]}
 for i,bam in enumerate(bams):
  g=d/f'sample{i}.g.vcf';j=d/f'original{i}.g.vcf';java('HaplotypeCaller',ref,'-I',bam,'-L',IV,'-ERC','GVCF','-O',j)
  ok([EX,'reference',ref,bam,IV,g] if i==2 else [SNP,bam,ref,IV,g],True);assert rows(g)==rows(j),(case,i,rows(g),rows(j))
  with pysam.VariantFile(str(g)) as reader:assert len(list(reader))==len(rows(j))
  sources.append(g);original.append(j);samples.append({'sample_index':i,'rows':rows(g),'bam_sha256':digest(bam)})
 print(case,'three whole gVCFs exact',flush=True)
 def order_check(order):
  key=''.join(map(str,order));m=d/(key+'.original.merge.vcf');j=d/(key+'.original.joint.vcf');rm=d/(key+'.rust.merge.vcf');rj=d/(key+'.rust.joint.vcf')
  java('CombineGVCFs',ref,*[x for i in order for x in ['-V',original[i]]],'-O',m);java('GenotypeGVCFs',ref,'-V',m,'-O',j)
  for mode,dest in [('merge',rm),('joint',rj)]:ok([EX,mode,ref,dest,*[sources[i] for i in order]],True)
  assert rows(rm)==rows(m),(case,key,'merge',rows(rm),rows(m));assert rows(rj)==rows(j),(case,key,'joint',rows(rj),rows(j))
  with pysam.VariantFile(str(rj)) as reader:assert len(list(reader))==1
  return {'order':list(order),'merged_rows':rows(rm),'final_rows':rows(rj)}
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:orders=list(pool.map(order_check,itertools.permutations(range(3))))
 out=d/'direct-bam.vcf';ok([EX,'bam',ref,out,IV,*bams],True);assert rows(out)==orders[0]['final_rows'];swapped=d/'swapped-bam.vcf';ok([EX,'bam',ref,swapped,IV,bams[1],bams[0],bams[2]],True);assert rows(swapped)==rows(out)
 assert hashes=={str(x):digest(x) for x in [ref,*bams]}
 reports.append({'case':case,'inputs':hashes,'samples':samples,'orders':orders,'direct_bam_rows':rows(out),'swapped_bam_exact':True})
 print(case,'six orderings and both direct BAM paths exact',flush=True)
# Every malformed input tested with missing and existing destinations, including bad third source.
d=O/'original_edge';sources=[d/f'sample{i}.g.vcf' for i in range(3)];text=sources[2].read_text();snp=sources[0].read_text()
mutations={
 'wrong_number':text.replace('ID=PL,Number=G','ID=PL,Number=R'),
 'wrong_type':text.replace('ID=DP,Number=1,Type=Integer','ID=DP,Number=1,Type=Float'),
 'duplicate':text.replace('##fileformat=VCFv4.2','##fileformat=VCFv4.2\n##fileformat=VCFv4.2'),
 'missing':text.replace(next(l+'\n' for l in text.splitlines() if l.startswith('##GVCFBlock0-1=')),''),
 'wrong_contig':text.replace('length=1600','length=1601'),
 'unknown':text.replace('source=gatk-rust-reference-only-development','source=unknown'),
 'fake_gatk':text.replace('##source=','##GATKCommandLine=<ID=HaplotypeCaller>\n##source='),
 'mixed_source':text.replace('##source=','##source=HaplotypeCaller\n##source='),
 'data_bad':text.replace('0/0:8:0:8:0,0,0','0/0:8:0:8:0,1,0'),
 'flat_middle':text.replace('0/0:8:24:8:0,24,358','0/0:8:0:8:0,0,0'),
 'late_junk':text+'chr1\t751\tbroken\n',
 'wrong_sample':text.replace('\tC\n','\tA\n'),
 'wrong_producer_records':snp.replace('\tA\n','\tC\n').replace(next(l for l in snp.splitlines() if l.startswith('##source=')), '##source=gatk-rust-reference-only-development'),
}
for name,content in mutations.items():
 bad=O/(name+'.g.vcf');bad.write_text(content)
 for mode in ['merge','joint']:
  for existing in [False,True]:
   dest=O/(name+mode+str(existing)+'.vcf')
   if existing:dest.write_text('preserve\n')
   reject(name+mode+str(existing),[EX,mode,F/'ref.fa',dest,*sources[:2],bad])
# Valid producer roles with malformed SNP last, to exercise record checks rather than role rejection.
variant=next(l for l in snp.splitlines() if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>')
f=variant.split('\t');q=f.copy();q[5]='1.00'
snp_mutations={'qual_pl':snp.replace(variant,'\t'.join(q)),
 'missing_rank':snp.replace('BaseQRankSum=0.000;',''),
 'wrong_bq_rank':snp.replace('BaseQRankSum=0.000;','BaseQRankSum=1.000;'),
 'raw_mq':snp.replace('RAW_MQandDP=38400,24','RAW_MQandDP=38401,23'),
 'sb':snp.replace(':12,0,12,0',':11,0,12,0')}
for name,content in snp_mutations.items():
 bad=O/(name+'.g.vcf');bad.write_text(content)
 for mode in ['merge','joint']:
  for existing in [False,True]:
   dest=O/(name+mode+str(existing)+'.vcf')
   if existing:dest.write_text('preserve\n')
   reject(name+mode+str(existing),[EX,mode,F/'ref.fa',dest,sources[2],sources[1],bad])
bad=O/'bad_block_gq.g.vcf';bad.write_text(text.replace('0/0:8:24:8:0,24,358','0/0:8:25:8:0,24,358'));reject('bad_block_gq',[EX,'merge',F/'ref.fa',O/'bad_block_gq.vcf',*sources[:2],bad])
reject('old_native_flat_tail_still_rejected',[OLD,'joint-mixed',F/'ref.fa',O/'old-native-flat.vcf',*[F/(x+'.g.vcf') for x in 'ABC']])
# All-original and mixed-original are deliberately not accepted by the new schema.
for inputs,label in [([F/(x+'.g.vcf') for x in 'ABC'],'all_original'),([*sources[:2],F/'C.g.vcf'],'mixed_original'),([sources[0],sources[2],sources[2]],'two_references')]:reject(label,[EX,'joint',F/'ref.fa',O/(label+'.vcf'),*inputs])
reject('old_entry_still_rejects_rust',[OLD,'joint-mixed',F/'ref.fa',O/'old.vcf',*sources])
reject('old_reference_still_requires_MAPQ60',[REF,'blocks',F/'C.bam',F/'ref.fa','chr1',301,750,O/'oldref.vcf'])
for mode in ['merge','joint','bam']:
 tail=[IV,*[F/(x+'.bam') for x in 'ABC']] if mode=='bam' else sources
 existing=O/(mode+'existing.vcf');existing.write_text('preserve\n');reject(mode+'existing',[EX,mode,F/'ref.fa',existing,*tail])
 for sidecar in ['.idx','.tbi','.csi']:
  dest=O/(mode+sidecar+'.vcf');pathlib.Path(str(dest)+sidecar).write_text('preserve\n');reject(mode+sidecar,[EX,mode,F/'ref.fa',dest,*tail])
 reject(mode+'missingparent',[EX,mode,F/'ref.fa',O/'missingparent'/'new.vcf',*tail])
 reject(mode+'gz',[EX,mode,F/'ref.fa',O/(mode+'.vcf.gz'),*tail])
# Late bad BAM must not publish earlier per-sample computations.
reject('wrong_reference_role',[EX,'bam',F/'ref.fa',O/'badrole.vcf',IV,F/'A.bam',F/'B.bam',F/'A.bam'])
bad=O/'truncated.bam';bad.write_bytes((F/'C.bam').read_bytes()[:90]);reject('late_truncated_bam',[EX,'bam',F/'ref.fa',O/'truncated.vcf',IV,F/'A.bam',F/'B.bam',bad])
(O/'results.json').write_text(json.dumps({'jar_sha256':pin,'families':reports,'guards':guards,'scope':'three Rust-produced files and direct BAM; pure Rust runtime; truthful strict schemas, full row comparisons, no header equality claim'},indent=2)+'\n');print('PASS',len(reports),'families',sum(len(x['orders']) for x in reports),'orders',len(guards),'guards')
