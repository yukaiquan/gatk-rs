#!/usr/bin/env python3
"""Synthetic bounded genotype filtration and SelectVariants FT/no-call original chains."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess
from lifted_limit import same_as_gatk
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);E=R/'target/debug/gatkrs';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';digest=hashlib.sha256(jar.read_bytes()).hexdigest();assert digest==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx256m','-jar',str(jar)]
def call(engine,args):return subprocess.run((J if engine=='original' else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=120,**({} if engine=='original' else {'env':{'PATH':''}}))
def ok(engine,args):
 q=call(engine,args);assert q.returncode==0,(engine,args,q.stderr);return q
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n'+''.join(f'##FORMAT=<ID={k},Number=1,Type={t},Description="{k}">\n' for k,t in [('GT','String'),('DP','Integer'),('GQ','Integer'),('FT','String')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
rows=[('0/1:5:10:Old','0/0:20:40:PASS','1/1:.:.:.'),('0/.:.:.:.','./.:0:0:Old','0|1:10:20:.'),('0/1:20:40:Old','0/0:20:40:PASS','0/0:20:40:.'),('./1:5:10:oldA;oldB','.:.:.:.','0/0'),('0/0:.:.:.','0/1:.:.:.','1/1:.:.:.'),('./.:.:.:.','./.:.:.:.','./.:.:.:.')]
s=O/'input.vcf';s.write_text(h+''.join(f'chr1\t{i+1}\t.\tA\tC\t30\t.\t.\tGT:DP:GQ:FT\t'+'\t'.join(row)+'\n' for i,row in enumerate(rows)));z=O/'input.vcf.gz';z.write_bytes(bgzf(s.read_bytes(),71));ok('original',['IndexFeatureFile','-I',z])
flags=['-OVI','false','--add-output-vcf-command-line','false']
def pairs(expressions):return sum((['--genotype-filter-expression',e,'--genotype-filter-name',n] for e,n in expressions),[])
profiles=[('dp',pairs([('DP < 10','LowDP')])),('gq',pairs([('GQ < 20','LowGQ')])),('het',pairs([('isHet == 1','Het')])),('both',pairs([('DP < 10','LowDP'),('GQ < 20','LowGQ')])),('missing',pairs([('DP < 10','LowDP')])+['--missing-values-evaluate-as-failing','true']),('invert',pairs([('DP < 10','LowDP')])+['--invert-genotype-filter-expression','true']),('clear',pairs([('DP < 10','LowDP')])+['--invalidate-previous-filters','true']),('site',pairs([('GQ <= 20','LowGQ')])+['--filter-expression','QUAL >= 30.0','--filter-name','Site'])]
def compare(job):
 mode,profile=job;name,extra=profile;d=O/(mode+'-'+name);d.mkdir();outputs=[]
 for engine in ['original','rust']:
  out=d/(engine+'.vcf');ok(engine,['VariantFiltration','-V',s if mode=='plain' else z,'-O',out,*flags,*extra]);outputs.append(out.read_text())
 assert outputs[0]==outputs[1],(mode,name,outputs)
 return {'case':mode+'-'+name,'complete_vcf_exact':True}
with concurrent.futures.ThreadPoolExecutor(3) as pool:results=list(pool.map(compare,[(m,p) for m in ['plain','bgzf'] for p in profiles]))
# Missing genotype DP falls back to INFO/DP, unlike missing GQ (-1).
for depth in [5,99]:
 text=s.read_text().replace('#CHROM','##INFO=<ID=DP,Number=1,Type=Integer,Description="depth">\n#CHROM').replace('\t.\t.\tGT:',f'\t.\tDP={depth}\tGT:')
 for mode in ['plain','bgzf']:
  f=O/('fallback-'+str(depth)+('.vcf' if mode=='plain' else '.vcf.gz'))
  if mode=='plain':f.write_text(text)
  else:f.write_bytes(bgzf(text.encode(),71));ok('original',['IndexFeatureFile','-I',f])
  outputs=[]
  for engine in ['original','rust']:
   out=O/(f.name+'.'+engine+'.vcf');ok(engine,['VariantFiltration','-V',f,'-O',out,*flags,*profiles[3][1]]);outputs.append(out.read_text())
  assert outputs[0]==outputs[1],('fallback',depth,mode,outputs)
  results.append({'case':'fallback-'+str(depth)+'-'+mode,'complete_vcf_exact':True})
chains=[]
chain_input=O/'chain-input.vcf';chain_input.write_text(s.read_text().replace('\t.:.:.:.','\t./.:.:.:.'))
for nocall in [False,True]:
 outputs=[]
 for engine in ['original','rust']:
  source=O/(engine+'-chain-filtered-'+str(nocall)+'.vcf');ok(engine,['VariantFiltration','-V',chain_input,'-O',source,*flags,*profiles[3][1]]);out=O/(engine+'-subset-'+str(nocall)+'.vcf');table=out.with_suffix('.tsv')
  ok(engine,['SelectVariants','-V',source,'-O',out,'-sn','A','-sn','C',*flags,*(['--set-filtered-gt-to-nocall','true'] if nocall else [])]);ok(engine,['VariantsToTable','-V',out,'-O',table,'-F','POS','-F','AC','-F','AN','-F','AF','-F','DP','-GF','GT','-GF','DP','-GF','GQ','-GF','FT']);outputs.append((out.read_text(),table.read_text()))
 assert outputs[0]==outputs[1],('chain',nocall,outputs);chains.append({'nocall':nocall,'complete_vcf_tsv_exact':True})
guards=[]
for name,extra,text in [('compound',pairs([('DP < 10 || GQ < 20','x')]),s.read_text()),('unknownGT',pairs([('GT == 1','x')]),s.read_text()),('float',pairs([('DP < 10.0','x')]),s.read_text()),('unpaired',['--genotype-filter-expression','DP < 10'],s.read_text()),('latebad',profiles[0][1],s.read_text()+'chr1\t99\t.\tA\tC\t30\t.\t.\tGT:DP:GQ:FT\t0/1:bad:20:.\t0/0:10:20:.\t0/0:10:20:.\n'),('highGQ',profiles[1][1],s.read_text().replace('20:40','20:100')),('extraFORMAT',profiles[0][1],s.read_text().replace('ID=GQ,Number=1','ID=AD,Number=R')),('multiallelic',profiles[0][1],s.read_text().replace('\tA\tC\t','\tA\tC,G\t')),('badInfoDP',profiles[0][1],s.read_text().replace('#CHROM','##INFO=<ID=DP,Number=1,Type=Integer,Description="DP">\n#CHROM').replace('\t.\t.\tGT:','\t.\tDP=.\tGT:'))]:
 source=O/(name+'.input.vcf');source.write_text(text)
 for existing in [False,True]:
  out=O/(name+str(existing)+'.vcf')
  if existing:out.write_text('previous')
  q=call('rust',['VariantFiltration','-V',source,'-O',out,*flags,*extra]);assert same_as_gatk(jar,q.args,out) if q.returncode==0 else (out.read_text()=='previous' if existing else not out.exists());assert not list(O.glob('.gatk-rust-vcf-*.tmp'));guards.append({'case':name,'existing':existing,'exit':q.returncode})
(O/'results.json').write_text(json.dumps({'jar_sha256':digest,'cases':results,'chains':chains,'guards':guards},indent=2)+'\n');print('PASS',len(results),'exact original VCF;',len(chains),'exact FT/no-call chains;',len(guards),'guards')
