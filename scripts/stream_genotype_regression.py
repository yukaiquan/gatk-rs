#!/usr/bin/env python3
"""Default genotype oracle replay and narrow streaming guards."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--baseline',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();B=a.baseline.resolve();O=a.out.resolve();O.mkdir(parents=True);E=R/'target/debug/gatk-rust';flags=['-OVI','false','--add-output-vcf-command-line','false']
def gp(pairs):return sum((['--genotype-filter-expression',e,'--genotype-filter-name',n] for e,n in pairs),[])
both=gp([('DP < 10','LowDP'),('GQ < 20','LowGQ')]);profiles=[('dp',gp([('DP < 10','LowDP')])),('gq',gp([('GQ < 20','LowGQ')])),('het',gp([('isHet == 1','Het')])),('both',both),('invert',both+['--invert-genotype-filter-expression','true']),('missing',both+['--missing-values-evaluate-as-failing','true'])]
def run(args):return subprocess.run([str(E),*map(str,args)],capture_output=True,text=True,env={'PATH':''})
checks=[]
for mode in ['plain','bgzf']:
 for name,opts in profiles:
  source=B/('input.vcf' if mode=='plain' else 'input.vcf.gz');out=O/(mode+'-'+name+'.vcf');q=run(['VariantFiltration','-V',source,'-O',out,*flags,*opts]);assert q.returncode==0,q.stderr;expected=B/(mode+'-'+name)/'original.vcf';assert out.read_bytes()==expected.read_bytes();checks.append(mode+'-'+name)
# Reject an overwide empty header before any record, and preserve old outputs.
head='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
src=O/'wide.vcf';src.write_text(head+'\t'.join('S'+str(i) for i in range(129))+'\n');out=O/'wide-out.vcf';q=run(['VariantFiltration','-V',src,'-O',out,*flags,*both,'--rust-stream-output','true']);assert q.returncode and '1-128' in q.stderr and not out.exists()
src=B/'workflow.vcf';out=O/'previous.vcf';out.write_text('previous');q=run(['VariantFiltration','-V',src,'-O',out,*flags,*both,'--rust-stream-output','true']);assert q.returncode and out.read_text()=='previous'
# A valid filtered source can fail downstream ALLELES after no-call. No directory leaks.
out=O/'no-alt';q=run(['RustVcfWorkflow','-V',B/'input.vcf','-O',out,'--sample','A','--sample','C',*both,'--set-filtered-gt-to-nocall','true','--rust-stream-output','true']);assert q.returncode and 'ALLELES' in q.stderr and not out.exists(),q.stderr
assert not list(O.glob('.gatk-workflow-stage-*')) and not list(O.glob('.gatk-select-stream-*'))
(O/'results.json').write_text(json.dumps({'default_original_cases':checks,'overwide_header_rejected':True,'existing_direct_output_preserved':True,'downstream_no_alt_failure_no_result':True},indent=2)+'\n');print('PASS 12 default original cases and stream width/existing/downstream guards')
