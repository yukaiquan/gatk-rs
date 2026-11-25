#!/usr/bin/env python3
"""Honest hand-authored two-contig numeric gVCFs; never runs BAM/Caller."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();assert sha(J)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
seqs={name:''.join('ACGT'[(7*i+i//59+i//4096+i//16384+salt)%4] for i in range(length)) for name,length,salt in [('artificialA',24000,0),('artificialB',36000,2)]};ref=O/'ref.fa';data=bytearray();fai=[];dictionary=['@HD\tVN:1.6']
for name,seq in seqs.items():
 data.extend(('>'+name+'\n').encode());offset=len(data);newline=b'\n' if name=='artificialA' else b'\r\n'
 for i in range(0,len(seq),60):data.extend(seq[i:i+60].encode()+newline)
 fai.append(f'{name}\t{len(seq)}\t{offset}\t60\t{60+len(newline)}');dictionary.append(f'@SQ\tSN:{name}\tLN:{len(seq)}\tM5:{hashlib.md5(seq.encode()).hexdigest()}')
ref.write_bytes(data);pathlib.Path(str(ref)+'.fai').write_text('\n'.join(fai)+'\n');ref.with_suffix('.dict').write_text('\n'.join(dictionary)+'\n')
header='''##fileformat=VCFv4.2
##source=gatkrs-artificial-long-shard
##ALT=<ID=NON_REF,Description="Any unrepresented allele">
##INFO=<ID=END,Number=1,Type=Integer,Description="Block end">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depth">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum depth">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">
'''+''.join(f'##contig=<ID={n},length={len(s)}>\n' for n,s in seqs.items())
commands=[];cases=[]
def run(cmd):
 q=subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=120);commands.append({'argv':list(map(str,cmd)),'exit':q.returncode});assert q.returncode==0,q.stderr[-6000:]
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
for name,pos,depth in [('artificialA',20041,10),('artificialB',35941,14)]:
 d=O/name;d.mkdir();seq=seqs[name];base=lambda p:seq[p-1];alt=next(x for x in 'ACGT' if x!=base(pos))
 def block(start,end,dp):return f'{name}\t{start}\t.\t{base(start)}\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL\t0/0:{dp}:60:{dp}:0,60,600'
 paths=[]
 for sample in ['A','B']:
  if sample=='A':
   records=[block(pos-120,pos-1,depth),f'{name}\t{pos}\t.\t{base(pos)}\t{alt},<NON_REF>\t.\t.\tDP={depth}\tGT:AD:DP:GQ:PL\t0/1:{depth//2},{depth//2},0:{depth}:80:80,0,80,100,100,160',block(pos+1,pos+20,depth)]
  else:records=[block(pos-60,pos+59,12)]
  path=d/(sample+'.g.vcf');path.write_text(header+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+sample+'\n'+'\n'.join(records)+'\n');paths.append(path)
 for order,srcs in [('AB',paths),('BA',paths[::-1])]:
  merged=d/(order+'.merged.g.vcf');final=d/(order+'.final.vcf');prefix=['java','-XX:-UsePerfData','-Xmx512m','-jar',J]
  run(prefix+['CombineGVCFs','-R',ref,'-V',srcs[0],'-V',srcs[1],'-O',merged,'--create-output-variant-index','false'])
  run(prefix+['GenotypeGVCFs','-R',ref,'-V',merged,'-O',final,'--create-output-variant-index','false'])
  cases.append({'contig':name,'length':len(seq),'position':pos,'order':order,'nominal_window':[pos-20,pos+20],'source_hashes':{str(p):sha(p) for p in srcs},'merged_rows':rows(merged),'final_rows':rows(final)})
(O/'results.json').write_text(json.dumps({'source':'hand-authored gatkrs-artificial-long-shard, not HaplotypeCaller','jar_sha256':sha(J),'reference_sha256':sha(ref),'cases':cases,'commands':commands},indent=2)+'\n');print('PASS',len(cases),'fresh original merge/genotype pairs')
