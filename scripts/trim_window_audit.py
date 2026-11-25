#!/usr/bin/env python3
"""Large synthetic sparse-window reorder with original complete-output comparison."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--before',type=pathlib.Path,required=True,help='Baseline binary from main 3f3ab6f');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)]
def call(e,args):return subprocess.run((J if e=='original' else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=120,**({} if e=='original' else {'env':{'PATH':''}}))
def ok(e,args):
 q=call(e,args);assert q.returncode==0,(e,args,q.stderr);return q
flags=['-OVI','false','--add-output-vcf-command-line','false'];h='##fileformat=VCFv4.2\n##contig=<ID=chr2,length=500000>\n##contig=<ID=chr1,length=500000>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AN','1','Integer'),('AF','A','Float'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer'),('FT','1','String')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
import sys,time

def row(chrom,pos,id,ref,alt):return f'{chrom}\t{pos}\t{id}\t{ref}\t{alt}\t30\tPASS\tAC=1,1;AN=6;AF=0.167,0.167;DP=60\tGT:AD:DP:GQ:PL:FT\t0/2:8,3,9:20:37:60,40,20,30,10,0:PASS\t0/0:20,0,0:20:40:0,20,40,60,80,100:PASS\t0/0:20,0,0:20:40:0,20,40,60,80,100:PASS\n'
s=O/'large.vcf';total=0
with s.open('w') as f:
 f.write(h)
 for chrom,groups in [('chr2',12000),('chr1',12001)]:
  for i in range(groups):
   b=1+i*40;id=chrom+'_'+str(i);rows=[row(chrom,b,id+'s','A'+'C'*20,'A,'+'A'+'C'*19+'T'),row(chrom,b+1,id+'b','C','G,T'),row(chrom,b+20,id+'t0','C','A,G'),row(chrom,b+20,id+'t1','C','A,T'),row(chrom,b+21,id+'a','A','C,G')];f.writelines(rows);total+=len(rows)
assert total==120005
ref=O/'ref.fa';seq=('A'+'C'*20+'A'*19)*12500;ref.write_text('>chr2\n'+seq+'\n>chr1\n'+seq+'\n');(O/'ref.fa.fai').write_text('chr2\t500000\t6\t500000\t500001\nchr1\t500000\t500013\t500000\t500001\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr2\tLN:500000\n@SQ\tSN:chr1\tLN:500000\n')
small=O/'small.vcf'
with s.open() as inp,small.open('w') as out:
 count=0
 for line in inp:
  if not line.startswith('#'):count+=1
  if count>50000:break
  out.write(line)
measurements=[]
for label,binary in [('before',a.before.resolve()),('window',E)]:
 for size,source in [('small',small),('large',s)]:
  out=O/(label+'-'+size+'.vcf');m=O/(label+'-'+size+'.metrics.json');args=[str(binary),'SelectVariants','-V',str(source),'-O',str(out),'-sn','A','-sn','C','--remove-unused-alternates','true',*flags];q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(m),*args],capture_output=True,text=True,timeout=180);data=json.loads(m.read_text());assert (q.returncode==0)==(label=='window' or size=='small');measurements.append({'label':label,'size':size,**data})
  if q.returncode:assert not out.exists() and '100000' in data['stderr']
assert (O/'before-small.vcf').read_bytes()==(O/'window-small.vcf').read_bytes()
original=O/'original.vcf.gz';started=time.monotonic();ok('original',['SelectVariants','-V',s,'-O',original,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);oracle_seconds=time.monotonic()-started;actual=(O/'window-large.vcf').read_bytes();expected=gzip.decompress(original.read_bytes());assert actual==expected;assert sum(not x.startswith(b'#') for x in actual.splitlines())==total
ok('original',['IndexFeatureFile','-I',original]);rustz=O/'window.vcf.gz';ok('rust',['SelectVariants','-V',s,'-O',rustz,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);assert gzip.decompress(rustz.read_bytes())==expected;ok('rust',['IndexFeatureFile','-I',rustz]);queries=[]
for region in ['chr2:1-22','chr2:479900-480000','chr1:1-22','chr1:480001-480022']:
 qs=[]
 for label,source in [('rust',rustz),('original',original)]:
  out=O/(label+'-'+region.replace(':','_')+'.query.vcf');ok('original',['SelectVariants','-V',source,'-O',out,'-L',region,*flags]);qs.append(out.read_bytes())
 assert qs[0]==qs[1];queries.append(region)
fields=sum((['-F',x] for x in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF']),[])+sum((['-GF',x] for x in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA','--show-filtered'];table=O/'original.tsv';ok('original',['ValidateVariants','-V',original,'-R',ref]);ok('original',['VariantsToTable','-V',original,'-O',table,*fields]);out=O/'workflow';args=['RustVcfWorkflow','-V',s,'-O',out,'--sample','A','--sample','C','--reference',ref,'--remove-unused-alternates','true','--show-filtered'];ok('rust',args);assert gzip.decompress((out/'selected.vcf.gz').read_bytes())==expected and (out/'alleles.tsv').read_bytes()==table.read_bytes();ok('original',['ValidateVariants','-V',out/'selected.vcf.gz','-R',ref]);before={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()};assert call('rust',args).returncode!=0;assert before=={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()}
# Error only in the last input row: no prefix can be published.
late=O/'late.vcf';late.write_bytes(s.read_bytes()+row('chr1',480040,'bad','A','C,G').replace('60,40,20,30,10,0','60,40').encode());guards=[]
for old in [False,True]:
 dest=O/('bad'+str(old)+'.vcf')
 if old:dest.write_text('previous')
 q=call('rust',['SelectVariants','-V',late,'-O',dest,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);assert q.returncode!=0 and (dest.read_text()=='previous' if old else not dest.exists());guards.append({'existing':old,'exit':q.returncode})
dest=O/'bad-workflow';q=call('rust',['RustVcfWorkflow','-V',late,'-O',dest,'--sample','A','--sample','C','--remove-unused-alternates','true']);assert q.returncode!=0 and not dest.exists() and not list(O.glob('.gatk-workflow-stage-*'))
# Actual large concurrent publishers must produce a complete oracle-equivalent winner.
dest=O/'race';raceargs=[x if x!=out else dest for x in args]
with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:call('rust',raceargs),range(2)))
assert sorted(q.returncode for q in qs)==[0,2] and not list(O.glob('.gatk-workflow-stage-*'));assert gzip.decompress((dest/'selected.vcf.gz').read_bytes())==expected and (dest/'alleles.tsv').read_bytes()==table.read_bytes()
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'records':total,'input_bytes':s.stat().st_size,'output_bytes':len(actual),'complete_vcf_sha256':hashlib.sha256(actual).hexdigest(),'complete_vcf_exact':True,'original_seconds':oracle_seconds,'measurements':measurements,'tabix_queries':queries,'complete_workflow_vcf_tsv_exact':True,'late_guards':guards,'late_workflow_cleanup':True,'large_concurrent_publish_exact':True},indent=2)+'\n');print('PASS',total,'records; full original VCF/TSV; 4 Tabix queries; late failure and large race')
