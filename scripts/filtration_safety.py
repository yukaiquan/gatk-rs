#!/usr/bin/env python3
"""Explicit scope rejection, corruption and atomic VCF output guarantees."""
import hashlib,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/filtration-safety';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
h='##fileformat=VCFv4.2\n##INFO=<ID=QD,Number=1,Type=Float,Description="QD">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n';record='1\t1\t.\tA\tG\t30\t.\tQD=1.0\n';source=w/'in.vcf';source.write_text(h+record)
flags=['-OVI','false','--add-output-vcf-command-line','false'];pair=['-filter','QD < 2.0','--filter-name','low'];report=[]
def run(name,args=None,path=source,code=2):
 out=w/(name+'.vcf');out.write_text('previous\n');p=subprocess.run([binary,'VariantFiltration','-V',str(path),'-O',str(out)]+(flags+pair if args is None else args),capture_output=True,timeout=60);good=p.returncode==code and out.read_text()=='previous\n' and not list(w.glob('.gatk-rust-vcf-*.tmp'));report.append(dict(case=name,exit=p.returncode,**{'pass':good}));print(name,good,flush=True)
for name,expr in [('compound','QD < 2.0 || QUAL < 30.0'),('integer','QD < 2'),('equal','QD == 2.0'),('unknown','vc.foo() < 2.0'),('no_spaces','QD<2.0'),('injection','QD < 2.0\n'),('nonfinite','QD < NaN'),('subnormal','QD < 1.0e-320'),('long',' ' * 4097+'QD < 2.0')]:run(name,flags+['-filter',expr,'--filter-name','low'])
for name,badname in [('reserved','PASS'),('dot','.'),('quote','x"'),('separator','x;y'),('empty',''),('unicode','过滤'),('longname','x'*129)]:run(name,flags+['-filter','QD < 2.0','--filter-name',badname])
for name,args,code in [('missingpair',flags+['-filter','QD < 2.0'],2),('duplicate',flags+pair+pair,2),('missingflag',pair,1),('unknown_option',flags+pair+['--mask','foo'],1),('boolean',flags+pair+['-OVI','false'],1),('many',flags+sum((['-filter','QD < 2.0','--filter-name',f'f{i}'] for i in range(129)),[]),2)]:run(name,args,code=code)
for name,text,code in [('latebad',h+record+record.replace('QD=1.0','QD=bad'),3),('undeclaredfilter',h+record.replace('\t.\tQD','\tunknown\tQD'),2),('collidingfilter',h.replace('#CHROM','##FILTER=<ID=low,Description="old">\n#CHROM')+record,2),('duplicateheader',h.replace('#CHROM','##INFO=<ID=QD,Number=1,Type=Float,Description="other">\n#CHROM')+record,2),('badquote',h.replace('Description="QD"','Description="QD')+record,2),('wrongcolumns',h+record.replace('\tQD=1.0',''),3),('array',h+record.replace('QD=1.0','QD=1.0,2.0'),2)]:
 path=w/(name+'.input.vcf');path.write_text(text);run(name,path=path,code=code)
for suffix in ['.idx','.tbi','.csi']:
 name='sidecar'+suffix;out=w/(name+'.vcf');side=pathlib.Path(str(out)+suffix);side.write_text('index');run(name,code=1);assert side.read_text()=='index'
# Aliases must preserve the input as well.
for name in ['same','symlink','hardlink']:
 out=source if name=='same' else w/(name+'.vcf')
 if name!='same':
  out.unlink(missing_ok=True)
  if name=='symlink':out.symlink_to(source)
  else:out.hardlink_to(source)
 before=source.read_bytes();p=subprocess.run([binary,'VariantFiltration','-V',str(source),'-O',str(out)]+flags+pair,capture_output=True);good=p.returncode!=0 and source.read_bytes()==before;report.append(dict(case=name,exit=p.returncode,**{'pass':good}))
# >64 MiB staged output is rejected after otherwise valid records.
large=w/'large.input.vcf'
with large.open('w') as f:
 f.write(h)
 row=record.replace('\t.\tA','\t'+'x'*65536+'\tA')
 for i in range(1025):f.write(row)
run('large',path=large)
# Existing tests cover ordinary write/rename errors in the same shared publisher.
(root/'docs/filtration-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
