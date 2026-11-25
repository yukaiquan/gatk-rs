#!/usr/bin/env python3
"""Confirm sample-width changes do not weaken streaming allocation bounds."""
import argparse,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True);E=R/'target/debug/gatk-rust'
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
columns='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n'
cases={'line':(h+columns+'chr1\t10\t'+'x'*(1024*1024)+'\tA\tC\t30\tPASS\t.\tGT\t0/1\t0/0\n',['-GF','GT'],'line exceeds 1 MiB'),'metadata':(h+('##note='+'x'*4096+'\n')*2048+columns,['-GF','GT'],'metadata exceeds 8 MiB'),'fields':(h+columns,['-GF','GT']*1025,'at most 1024 requested'),'expansion':(h+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(f'S{i:04d}'+'x'*128 for i in range(1024))+'\n',['-GF','GT']*1024,'expanded header exceeds 64 MiB')}
results=[]
for name,(content,opts,error) in cases.items():
 source=O/(name+'.vcf');source.write_text(content);dest=O/(name+'.tsv');q=subprocess.run([str(E),'VariantsToTable','-V',str(source),'-O',str(dest),*opts,'--rust-stream-output','true'],capture_output=True,text=True,env={'PATH':''},timeout=30);assert q.returncode and error in q.stderr and not dest.exists(),(name,q.stderr);results.append({'case':name,'exit':q.returncode,'error':q.stderr.strip()})
assert not list(O.glob('.gatk-select-stream-*'));(O/'results.json').write_text(json.dumps(results,indent=2)+'\n');print('PASS unchanged line, metadata, field and expanded-header budgets')
