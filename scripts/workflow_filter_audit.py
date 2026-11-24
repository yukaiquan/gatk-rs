#!/usr/bin/env python3
"""Actual filtered workflow against pinned GATK; exact equality and known differences separate."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';digest=hashlib.sha256(jar.read_bytes()).hexdigest();assert digest==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx256m','-jar',str(jar)]
def call(engine,args):return subprocess.run((J if engine=='original' else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=120,**({} if engine=='original' else {'env':{'PATH':''}}))
def ok(engine,args):
 q=call(engine,args);assert q.returncode==0,(engine,args,q.stderr);return q
s=O/'input.vcf';s.write_bytes((R/'tests/fixtures/workflow-demo/cohort.vcf').read_bytes());z=O/'input.vcf.gz';z.write_bytes(bgzf(s.read_bytes(),73))
for f in [s,z]:ok('original',['IndexFeatureFile','-I',f])
flags=['-OVI','false','--add-output-vcf-command-line','false']
def pair(names):return ['--filter-expression','QUAL < 40.0','--filter-name',names[0],'--filter-expression','DP > 40.0','--filter-name',names[1]]
profiles=[('default',pair(['a','b']),False),('shown',pair(['a','b']),True),('clear-shown',pair(['a','b'])+['--invalidate-previous-filters','true'],True),('clear-invert',pair(['a','b'])+['--invalidate-previous-filters','true','--invert-filter-expression','true','--missing-values-evaluate-as-failing','true'],True),('hash-order',pair(['lowQD','highFS']),True)]
fields=sum((['-F',x] for x in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF']),[])+sum((['-GF',x] for x in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA']
def canonical_table(data):
 rows=[l.split('\t') for l in data.splitlines()]
 for row in rows[1:]:row[4]=sorted(row[4].split(','))
 return rows
def compare(job):
 mode,profile=job;name,filters,show=profile;d=O/(mode+'-'+name);d.mkdir();source=s if mode=='plain' else z;unfiltered=d/'selected.vcf';filtered=d/'original.vcf.gz';table=d/'original.tsv'
 for args in [['SelectVariants','-V',source,'-O',unfiltered,'-sn','z','-sn','a','-L','chr2:8-21','-L','chr1:9-30',*flags],['VariantFiltration','-V',unfiltered,'-O',filtered,*flags,*filters],['IndexFeatureFile','-I',filtered],['ValidateVariants','-V',filtered,'-Xtype','REF','-Xtype','IDS'],['VariantsToTable','-V',filtered,'-O',table,*fields,*(['--show-filtered'] if show else [])]]:ok('original',args)
 out=d/'result';args=['RustVcfWorkflow','-V',source,'-O',out,'--sample','z','--sample','a','--interval','chr2:8-21','--interval','chr1:9-30',*filters,*(['--show-filtered'] if show else [])];q=ok('rust',args);assert q.stdout==str(out)+'\n'
 left=gzip.decompress(filtered.read_bytes());right=gzip.decompress((out/'selected.vcf.gz').read_bytes());assert left==right,(name,'complete VCF mismatch')
 l=table.read_text();r=(out/'alleles.tsv').read_text();assert canonical_table(l)==canonical_table(r)
 exact=l==r
 if name not in ('hash-order','shown'):assert exact,(name,'unexpected TSV difference')
 else:assert not exact,'counterexample must distinguish ordering'
 ok('rust',['ValidateVariants','-V',out/'selected.vcf.gz','-Xtype','REF','-Xtype','IDS'])
 assert {x.name for x in out.iterdir()}=={'selected.vcf.gz','selected.vcf.gz.tbi','alleles.tsv','run.txt'}
 return {'case':mode+'-'+name,'complete_vcf_exact':True,'tsv_exact':exact,'tsv_filter_sets_equal':True,'original_tsv':l,'rust_tsv':r}
with concurrent.futures.ThreadPoolExecutor(3) as pool:results=list(pool.map(compare,[(m,p) for m in ['plain','bgzf'] for p in profiles]))
guards=[]
for name,extra in [('compound',['--filter-expression','QUAL < 40.0 || DP > 40.0','--filter-name','x']),('missing-name',['--filter-expression','QUAL < 40.0']),('orphan-policy',['--invert-filter-expression','true']),('duplicate-policy',pair(['a','b'])+['--invert-filter-expression','true','--invert-filter-expression','false']),('collision',pair(['LowQ','b']))]:
 for existing in [False,True]:
  d=O/(name+str(existing));d.mkdir();out=d/'result'
  if existing:out.mkdir();(out/'old').write_text('keep')
  q=call('rust',['RustVcfWorkflow','-V',z,'-O',out,'--sample','z','--sample','a',*extra]);assert q.returncode!=0 and not q.stdout
  assert not list(d.glob('.gatk-workflow-stage-*'))
  if existing:assert [f.name for f in out.iterdir()]==['old'] and (out/'old').read_text()=='keep'
  else:assert not out.exists()
  guards.append({'case':name,'existing':existing,'exit':q.returncode})
# A late filter-only malformed annotation must abort after successful selection.
bad=O/'bad.vcf';bad.write_text(s.read_text().replace('chr1\t30\trs30\tA\tC,G\t30','chr1\t30\trs30\tA\tC,G\tNaN'))
q=call('rust',['RustVcfWorkflow','-V',bad,'-O',O/'bad-result','--sample','a','--sample','z',*pair(['a','b'])]);assert q.returncode!=0 and not (O/'bad-result').exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':'late-invalid-QUAL','exit':q.returncode})
races=[]
for i in range(6):
 d=O/('race-'+str(i));d.mkdir();out=d/'result';args=['RustVcfWorkflow','-V',z,'-O',out,'--sample','a','--sample','z',*pair(['a','b'])]
 with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:call('rust',args),range(2)))
 assert sorted(q.returncode for q in qs)==[0,2];assert not list(d.glob('.gatk-workflow-stage-*'));assert (out/'selected.vcf.gz.tbi').exists();before={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()};assert call('rust',args).returncode==2;assert before=={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()};races.append({'case':i,'one_winner':True,'existing_preserved':True})
(O/'results.json').write_text(json.dumps({'jar_sha256':digest,'cases':results,'guards':guards,'races':races,'runtime_PATH':''},indent=2)+'\n');print('PASS',len(results),'complete VCF comparisons;',sum(x['tsv_exact'] for x in results),'exact TSV;',len(guards),'guards;',len(races),'races')
