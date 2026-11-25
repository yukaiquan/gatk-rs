#!/usr/bin/env python3
"""Recheck current binary against frozen actual original records; contig budgets."""
import argparse,gzip,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--baseline',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();B=a.baseline.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);d=json.loads((B/'results.json').read_text());E=R/'target/debug/gatk-rust';flags=['-OVI','false','--add-output-vcf-command-line','false']
def call(args):return subprocess.run([str(E),*map(str,args)],capture_output=True,text=True,env={'PATH':''},timeout=120)
for c in d['original']:
 out=O/(c['case']+'.vcf');q=call(['SelectVariants','-V',B/(c['case']+'.vcf'),'-O',out,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);assert q.returncode==0 and out.read_text()==c['original'],q.stderr
for name in ['cross','ties8','far']:
 out=O/(name+'-result');q=call(['RustVcfWorkflow','-V',B/(name+'.vcf.gz'),'-O',out,'--sample','A','--sample','C','--reference',B/'ref.fa','--remove-unused-alternates','true','--show-filtered']);assert q.returncode==0,q.stderr;assert gzip.decompress((out/'selected.vcf.gz').read_bytes())==gzip.decompress((B/(name+'.original.vcf.gz')).read_bytes());assert (out/'alleles.tsv').read_bytes()==(B/(name+'.original.tsv')).read_bytes()
budgets=[];base=(B/'cross.vcf').read_text()
for count in [10000,10001]:
 extras=''.join(f'##contig=<ID=extra{i},length=2000>\n' for i in range(count-2));f=O/(str(count)+'.vcf');f.write_text(base.replace('#CHROM',extras+'#CHROM'));out=O/(str(count)+'.out.vcf');q=call(['SelectVariants','-V',f,'-O',out,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);assert (q.returncode==0)==(count==10000)
 if count==10001:assert not out.exists() and '10000' in q.stderr
 budgets.append({'dictionary_contigs':count,'exit':q.returncode})
# The contig-block tracking cap is bounded before sorting, including re-entry.
f=O/'blocks.vcf';head,body=base.split('#CHROM',1);columns,records=body.split('\n',1);template=records.splitlines()[0].split('\t');rows=[]
for i in range(10001):
 row=template.copy();row[0]='chr2' if i%2==0 else 'chr1';rows.append('\t'.join(row))
f.write_text(head+'#CHROM'+columns+'\n'+'\n'.join(rows)+'\n');out=O/'blocks.out.vcf';q=call(['SelectVariants','-V',f,'-O',out,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);assert q.returncode!=0 and '10000 contig blocks' in q.stderr and not out.exists()
(O/'results.json').write_text(json.dumps({'latest_binary_complete_vcf':6,'latest_binary_workflows':3,'dictionary_budgets':budgets,'contig_block_limit_rejects':True},indent=2)+'\n');print('PASS final binary 6 VCF / 3 workflows; dictionary and contig-block budgets')
