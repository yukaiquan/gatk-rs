#!/usr/bin/env python3
"""Large validation streaming; original success/failure and unchanged table limits."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,shutil,subprocess,sys
from bam_fixtures import block,bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--baseline',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();B=a.baseline.resolve();O=a.out.resolve();O.mkdir(parents=True);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)]
def run(args,original=False):return subprocess.run((J if original else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=180,**({} if original else {'env':{'PATH':''}}))
def ok(args,original=False):
 q=run(args,original);assert q.returncode==0,q.stderr;return q
s=O/'large.vcf.gz';shutil.copyfile(B/'large.vcf.gz',s);shutil.copyfile(B/'large.vcf.gz.tbi',pathlib.Path(str(s)+'.tbi'))
ref=O/'ref.fa';ref.write_text('>chr1\n'+'A'*1000000+'\n');(O/'ref.fa.fai').write_text('chr1\t1000000\t6\t1000000\t1000001\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000000\n')
args=['ValidateVariants','-V',s,'-R',ref];ok(args,True);metrics=O/'metrics.json';q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(metrics),str(E),*map(str,args)],capture_output=True,text=True,timeout=180);assert q.returncode==0,q.stderr;assert 'Validated REF/ALLELES/CHR_COUNTS' in json.loads(metrics.read_text())['stderr']
raw=s.read_bytes();last=gzip.decompress(raw).splitlines()[-1].decode().split('\t');cases=[]
for name,column,value in [('late-AC',7,'AC=99;AF=0.250;AN=4;DP=40'),('late-REF',3,'T')]:
 cols=last.copy();cols[1]='250001';cols[column]=value;path=O/(name+'.vcf.gz');path.write_bytes(raw[:-28]+block(('\t'.join(cols)+'\n').encode())+block(b''));ok(['IndexFeatureFile','-I',path]);results=[]
 for original in [False,True]:
  q=run(['ValidateVariants','-V',path,'-R',ref],original);assert q.returncode!=0 and (original or 'Validated ' not in q.stderr);results.append(q.returncode)
 cases.append({'case':name,'rust_original_exits':results})
for name,data,index in [('tail-crc',raw[:-8]+bytes([raw[-8]^1])+raw[-7:],pathlib.Path(str(s)+'.tbi').read_bytes()),('bad-index',raw,b'not-a-tabix-index')]:
 path=O/(name+'.vcf.gz');path.write_bytes(data);pathlib.Path(str(path)+'.tbi').write_bytes(index);q=run(['ValidateVariants','-V',path,'-R',ref]);assert q.returncode!=0 and 'Validated ' not in q.stderr;oracle=run(['ValidateVariants','-V',path,'-R',ref],True);cases.append({'case':name,'rust_original_exits':[q.returncode,oracle.returncode]})
# Resource guards do not create an output, even with unsupported -O.
with gzip.open(s,'rt') as f:
 header=[]
 for line in f:
  if line.startswith('#'):header.append(line)
  else:sample=line;break
head=''.join(header)
for name,text in [('long-line',head+sample.replace(sample.split('\t')[2],'x'*(1024*1024))),('large-header',head.replace('#CHROM',('##comment='+('a'*1000)+'\n')*8400+'#CHROM')+sample)]:
 path=O/(name+'.vcf');path.write_text(text);q=run(['ValidateVariants','-V',path,'-R',ref]);assert q.returncode!=0 and 'Validated ' not in q.stderr;cases.append({'case':name,'rust_exit':q.returncode})
# Validator has no destination: concurrent readers are read-only, -O is rejected.
before={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [s,pathlib.Path(str(s)+'.tbi'),ref]}
with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:run(args),range(2)))
assert all(q.returncode==0 for q in qs);assert before=={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [s,pathlib.Path(str(s)+'.tbi'),ref]}
dest=O/'preserved.tsv';dest.write_text('existing');assert run([*args,'-O',dest]).returncode!=0 and dest.read_text()=='existing';absent=O/'absent.tsv';assert run([*args,'-O',absent]).returncode!=0 and not absent.exists()
# The next blockage is wide table output. Do not claim it is streamed.
fields=['-F','CHROM','-F','POS','-F','ID'];full=sum((['-F',f] for f in ['CHROM','POS','ID','REF','ALT','FILTER','AC','AN','AF','DP']),[])+sum((['-GF',f] for f in ['GT','AD','DP','GQ','PL']),[])
for label in ['rust','original']:
 out=O/(label+'.tsv');ok(['VariantsToTable','-V',s,'-O',out,*fields],label=='original')
assert (O/'rust.tsv').read_bytes()==(O/'original.tsv').read_bytes()
wide=O/'wide-original.tsv';ok(['VariantsToTable','-V',s,'-O',wide,*full],True);assert wide.stat().st_size>64*1024*1024
out=O/'wide-rust.tsv';q=run(['VariantsToTable','-V',s,'-O',out,*full]);assert q.returncode!=0 and '64 MiB' in q.stderr and not out.exists()
out.write_text('prior');q=run(['VariantsToTable','-V',s,'-O',out,*full]);assert q.returncode!=0 and out.read_text()=='prior'
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'source_decoded_bytes':77278621,'source_records':250000,'reference_alleles_counts_original_and_rust_success':True,'validation_metrics':json.loads(metrics.read_text()),'negative_cases':cases,'concurrent_validation_read_only':True,'unsupported_output_absent_or_preserved':True,'narrow_table_bytes':(O/'rust.tsv').stat().st_size,'narrow_table_complete_original_match':True,'wide_original_table_bytes':wide.stat().st_size,'wide_rust_table_still_rejects_64MiB':True,'wide_failure_absent_or_preserved':True},indent=2)+'\n');print('PASS large validation and exact narrow TSV; wide table remains blocked')
