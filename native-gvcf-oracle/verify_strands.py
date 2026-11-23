#!/usr/bin/env python3
"""Independently generate ordinary synthetic strand mixtures, then compare native merge."""
import argparse,decimal,hashlib,json,pathlib,random,subprocess,sys
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'scripts'))
from bam_fixtures import bgzf,header,record
from fasta_fixtures import write_reference
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);p.add_argument('--prepare-only',action='store_true');p.add_argument('--verify-prepared',action='store_true');p.add_argument('--extend-prepared',action='store_true');a=p.parse_args()
assert not(a.prepare_only and a.verify_prepared)
O=a.out.resolve();J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PY=R/'upstream/csi-oracle-venv/bin/python';EX=R/'target/debug/examples/native_combine_gvcfs_dev'
PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
cases=[('forward',0,0),('mixed',3,10),('balanced',6,6),('flipped_all',3,10),('flipped_reference',3,10)]
def run(cmd,cwd,env=None):return subprocess.run(list(map(str,cmd)),cwd=cwd,env=env,capture_output=True,text=True,timeout=120)
def ok(cmd,d,label,env=None):
 r=run(cmd,d,env);(d/(label+'.stderr')).write_text(r.stderr);assert r.returncode==0,(label,r.stderr[-4000:]);return r.stdout

def java(tool,d,label,*args):return ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R','ref.fa',*args],d,label)
def rows(path):return [l for l in path.read_text().splitlines() if not l.startswith('#')]
def parse(line):
 f=line.split('\t');info=dict(v.split('=',1) for v in f[7].split(';')) if f[7]!='.' else {}
 return dict(base=f[:7],info=info,format=f[8],samples=[dict(zip(f[8].split(':'),s.split(':'))) for s in f[9:]])
def numeric(info):return {k:tuple(decimal.Decimal(n) for n in v.split(',')) for k,v in info.items()}
def snp(path):return next(parse(l) for l in rows(path) if l.split('\t')[4]!='<NON_REF>')
def hashes(d):return {n:hashlib.sha256((d/n).read_bytes()).hexdigest() for n in ['ref.fa','A.bam','B.bam','A.g.vcf','B.g.vcf','original.g.vcf','original.vcf']}
if not a.verify_prepared:
 if a.extend_prepared:
  manifest=json.loads((O/'prepared.json').read_text())
  for label in manifest:assert hashes(O/label)==manifest[label]['hashes']
 else:
  O.mkdir(parents=True,exist_ok=False);manifest={}
 rng=random.Random(128019);genome=''.join(rng.choice('ACGT') for _ in range(900));pos=451;alt='ACGT'[('ACGT'.index(genome[pos-1])+1)%4]
 for label,ref_reverse,alt_reverse in cases:
  if label in manifest:continue
  d=O/label;d.mkdir();write_reference(d/'ref.fa',[('chr1',genome)],width=60)
  (d/'ref.fa').write_bytes((d/'ref.fa').read_bytes().replace(b'>chr1 synthetic\n',b'>chr1\n',1));(d/'ref.fa.fai').write_text((d/'ref.fa.fai').read_text().replace('\t16\t','\t6\t',1))
  planned={}
  for sample,start in [('A',310),('B',360)]:
   h=header(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:900\n@RG\tID:r\tSM:{sample}\tPL:ILLUMINA\n',refs=(('chr1',900),));records=[];counts=[0,0,0,0]
   for offset in range(12):
    for allele in range(2):
     i=start+offset;seq=list(genome[i:i+185]);is_alt=sample=='A' and allele==1
     if is_alt:seq[pos-1-i]=alt
     reverse=(offset<(alt_reverse if allele else ref_reverse)) if sample=='A' else (label!='forward' and allele==1)
     if label=='flipped_all' or (label=='flipped_reference' and sample=='B'):reverse=not reverse
     counts[(2 if is_alt else 0)+int(reverse)]+=1
     # SAM/BAM SEQ is stored in aligned orientation even when flag16 is set.
     records.append(record(name=f'r{len(records):03}',flag=16 if reverse else 0,pos=i,seq=''.join(seq),cigar=((len(seq),0),),qual=bytes([40]*len(seq))))
   planned[sample]=counts;(d/(sample+'.bam')).write_bytes(bgzf(h+b''.join(records)))
   ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',sample+'.bam'],d,sample+'-index')
   java('HaplotypeCaller',d,sample,'-ERC','GVCF','-I',sample+'.bam','-L','chr1:300-560','-O',sample+'.g.vcf')
  java('CombineGVCFs',d,'original-combine','-V','A.g.vcf','-V','B.g.vcf','-O','original.g.vcf')
  java('GenotypeGVCFs',d,'original-genotype','-V','original.g.vcf','-O','original.vcf')
  observed=snp(d/'A.g.vcf')['samples'][0]['SB'];assert list(map(int,observed.split(',')))==planned['A'],(label,observed,planned)
  manifest[label]=dict(hashes=hashes(d),planned_bam_strands=planned,producer_sb=observed,original_final=snp(d/'original.vcf'))
 (O/'prepared.json').write_text(json.dumps(manifest,indent=2)+'\n')
else:manifest=json.loads((O/'prepared.json').read_text())
for label,_,_ in cases:assert hashes(O/label)==manifest[label]['hashes'],'prepared oracle changed'
if a.prepare_only:
 print(json.dumps({k:dict(sb=v['producer_sb'],FS=v['original_final']['info']['FS'],SOR=v['original_final']['info']['SOR']) for k,v in manifest.items()},indent=2));sys.exit()
report=[]
for label,_,_ in cases:
 d=O/label;before=hashes(d)
 ok([EX,'ref.fa','A.g.vcf','B.g.vcf','rust.g.vcf'],d,'rust',{'PATH':''})
 ok([EX,'ref.fa','B.g.vcf','A.g.vcf','reverse.g.vcf'],d,'reverse',{'PATH':''});assert (d/'rust.g.vcf').read_bytes()==(d/'reverse.g.vcf').read_bytes()
 rr,gr=rows(d/'rust.g.vcf'),rows(d/'original.g.vcf');assert len(rr)==len(gr)
 for x,y in zip(rr,gr):
  rx,gy=parse(x),parse(y);assert rx['base']==gy['base'] and rx['format']==gy['format'] and rx['samples']==gy['samples'] and numeric(rx['info'])==numeric(gy['info']),(label,rx,gy)
 middle=snp(d/'rust.g.vcf');assert middle['samples'][0]['SB']==manifest[label]['producer_sb']==snp(d/'original.g.vcf')['samples'][0]['SB']
 java('GenotypeGVCFs',d,'rust-genotype','-V','rust.g.vcf','-O','rust.vcf')
 assert rows(d/'rust.vcf')==rows(d/'original.vcf') and len(rows(d/'rust.vcf'))==1,(label,rows(d/'rust.vcf'),rows(d/'original.vcf'))
 assert hashes(d)==before
 report.append(dict(case=label,input_hashes=before,bam_strands=manifest[label]['planned_bam_strands'],producer_sb=manifest[label]['producer_sb'],merged_sb=middle['samples'][0]['SB'],merged_records=len(rr),final_row=rows(d/'rust.vcf')[0],FS=snp(d/'rust.vcf')['info']['FS'],SOR=snp(d/'rust.vcf')['info']['SOR'],reverse_order_exact=True))
# Direction reversals must preserve the correct intermediate order, not merely final scores.
mixed=next(c for c in report if c['case']=='mixed')
for label in ['flipped_all','flipped_reference']:
 c=next(c for c in report if c['case']==label);assert c['final_row']==mixed['final_row'],(label,c,mixed)
 if label=='flipped_all':
  sb=list(map(int,mixed['merged_sb'].split(',')));assert c['merged_sb']==','.join(map(str,[sb[1],sb[0],sb[3],sb[2]]))
 else:assert rows(O/label/'rust.g.vcf')==rows(O/'mixed/rust.g.vcf')
for label,_,_ in cases:assert 'SB' not in snp(O/label/'rust.g.vcf')['samples'][1],label
# Negative copied inputs remain outside the same contract; never alter producer files.
d=O/'mixed';t=(d/'A.g.vcf').read_text();sb=manifest['mixed']['producer_sb'];v=sb.split(',');bad=','.join([str(int(v[0])+1),*v[1:]])
mutations={'inconsistent_sb':t.replace(':'+sb,':'+bad),'missing_sb':t.replace(':PL:SB',':PL').replace(':'+sb,''),'extra_sb_count':t.replace(':'+sb,':'+sb+',0'),'negative_sb':t.replace(':'+sb,':-1,'+','.join(v[1:])),'phasing':t.replace('0/1:','0|1:'),'unknown_annotation':t.replace('BaseQRankSum=','Unknown=1;BaseQRankSum='),'wrong_gq':t.replace(':24:99:',':24:100:')}
for label,text in mutations.items():
 path=d/(label+'.g.vcf');path.write_text(text);dest=d/(label+'.out.g.vcf');snapshot=set(d.iterdir());r=run([EX,'ref.fa',path,'B.g.vcf',dest],d,{'PATH':''});assert r.returncode==2 and not r.stdout and not dest.exists() and set(d.iterdir())==snapshot,(label,r)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,synthetic_only=True,cases=report,rejected=list(mutations),comparison='All intermediate fields (INFO numeric spelling normalized exactly) and complete final VCF data rows'),indent=2)+'\n')
print('5 independently generated strand cases: complete intermediate and final row parity; 7 out-of-scope refusals')
