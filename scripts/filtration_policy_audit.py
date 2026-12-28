#!/usr/bin/env python3
"""Pinned original scalar filter policies, combination and standalone workflow audit."""
import argparse,concurrent.futures,gzip,hashlib,itertools,json,pathlib,subprocess
from lifted_limit import same_as_gatk
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
E=R/'target/debug/gatkrs';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';digest=hashlib.sha256(jar.read_bytes()).hexdigest();assert digest==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx256m','-jar',str(jar)]
flags=['-OVI','false','--add-output-vcf-command-line','false'];filters=['--filter-expression','QD < 2.0','--filter-name','lowQD','--filter-expression','FS > 60.0','--filter-name','highFS']
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n##FILTER=<ID=old,Description="old">\n##INFO=<ID=QD,Number=1,Type=Float,Description="QD">\n##INFO=<ID=FS,Number=1,Type=Float,Description="FS">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
s=O/'input.vcf';s.write_text(h+''.join(f'chr1\t{i+1}\t.\tA\tC\t30\t{f}\t{v}\n' for i,(f,v) in enumerate(itertools.product(['.','PASS','old'],['FS=70.0;QD=1.0','FS=60.0;QD=2.0','.','QD=3.0']))));z=O/'input.vcf.gz';z.write_bytes(bgzf(s.read_bytes(),43))
def call(engine,args):return subprocess.run((J if engine=='original' else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=120,**({} if engine=='original' else {'env':{'PATH':''}}))
q=call('rust',['IndexFeatureFile','-I',z]);assert q.returncode==0,q.stderr
policies=['--invalidate-previous-filters','--missing-values-evaluate-as-failing','--invert-filter-expression']
def text(path):return gzip.decompress(path.read_bytes()).decode() if path.suffix=='.gz' else path.read_text()
def split(data):return sorted(l for l in data.splitlines() if l.startswith('##')),[l for l in data.splitlines() if not l.startswith('##')]
def compare(job):
 mode,bits=job;key=mode+''.join(map(str,bits));extra=sum(([f,str(bool(b)).lower()] for f,b in zip(policies,bits)),[]);outs=[]
 for engine in ['original','rust']:
  out=O/(key+'.'+engine+'.vcf.gz');q=call(engine,['VariantFiltration','-V',s if mode=='plain' else z,'-O',out,*flags,*filters,*extra]);assert q.returncode==0,(key,engine,q.stderr);outs.append(split(text(out)))
 assert outs[0]==outs[1],key
 # Original ordered metadata may differ; records and metadata definitions must match exactly.
 return {'case':key,'exact_records':True,'metadata_multiset_exact':True,'filters':[l.split('\t')[6] for l in outs[1][1][1:]]}
with concurrent.futures.ThreadPoolExecutor(3) as pool:results=list(pool.map(compare,itertools.product(['plain','bgzf'],itertools.product([0,1],repeat=3))))
# Bare booleans, plus absence of every policy, must agree with explicit values.
for name,extra,equivalent in [('bare',policies,'plain111'),('default',[],'plain000')]:
 outs=[]
 for engine in ['original','rust']:
  out=O/(name+'.'+engine+'.vcf');q=call(engine,['VariantFiltration','-V',s,'-O',out,*flags,*filters,*extra]);assert q.returncode==0,q.stderr;outs.append(split(text(out)))
 assert outs[0]==outs[1]==split(text(O/(equivalent+'.rust.vcf.gz')))
 results.append({'case':name,'exact_records':True,'metadata_multiset_exact':True})
# Invalid annotations remain errors, including inversion/missing-fail; late errors preserve prior output.
guards=[]
for name,value in [('dot','.'),('text','bad'),('array','1.0,2.0'),('nan','NaN')]:
 bad=O/(name+'.input.vcf');bad.write_text(s.read_text()+f'chr1\t99\t.\tA\tC\t30\tPASS\tQD={value}\n')
 for existing in [False,True]:
  out=O/(name+str(existing)+'.vcf.gz')
  if existing:out.write_bytes(b'previous')
  q=call('rust',['VariantFiltration','-V',bad,'-O',out,*flags,*filters,*policies]);assert same_as_gatk(jar,q.args,out) if q.returncode==0 else (out.read_bytes()==b'previous' if existing else not out.exists());assert not list(O.glob('.gatk-rust-vcf-*.tmp'));guards.append({'case':name,'existing':existing,'exit':q.returncode})
for name,extra in [('two-fields',['--filter-expression','QD < 2.0 || FS > QD','--filter-name','two-fields']),('duplicate',['--invalidate-previous-filters','true','--invalidate-previous-filters','false']),('bad_boolean',['--invert-filter-expression','perhaps'])]:
 out=O/(name+'.vcf');q=call('rust',['VariantFiltration','-V',s,'-O',out,*flags,*filters,*extra]);assert q.returncode!=0 and not out.exists();guards.append({'case':name,'exit':q.returncode})
# No Java/Python fallback: Rust filter -> index -> validate -> table, compared with original stages.
tables=[]
for engine in ['original','rust']:
 filtered=O/(engine+'.workflow.vcf.gz');table=O/(engine+'.workflow.tsv')
 for args in [['VariantFiltration','-V',z,'-O',filtered,*flags,*filters,*policies],['IndexFeatureFile','-I',filtered],['ValidateVariants','-V',filtered,'-Xtype','REF','-Xtype','IDS'],['VariantsToTable','-V',filtered,'-O',table,'-F','CHROM','-F','POS','-F','FILTER','--show-filtered']]:
  q=call(engine,args);assert q.returncode==0,(engine,args,q.stderr)
 # Multi-tag table order is an existing independent table difference; compare exact records above,
 # then compare table cells as unordered filter sets rather than claiming byte-identical TSV.
 rows=[l.split('\t') for l in table.read_text().splitlines()]
 for row in rows[1:]:row[2]=sorted(row[2].split(','))
 tables.append(rows)
assert tables[0]==tables[1]
(O/'results.json').write_text(json.dumps({'jar_sha256':digest,'cases':results,'guards':guards,'workflow_table_filter_set_equal':True,'header_order_not_claimed':True},indent=2)+'\n');print('PASS',len(results),'original comparisons',len(guards),'guards and workflow')
