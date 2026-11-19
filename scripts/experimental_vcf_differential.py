#!/usr/bin/env python3
"""Synthetic prepared-read pipeline to VCF; original components and independent readers."""
import hashlib,json,pathlib,subprocess,sys
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/experimental-vcf';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-3000:]}')
 return p.stdout
sources=['ExperimentalVcfProbe','AssemblyPathsProbe','PairHMMProbe','CandidateEventsProbe','DiploidGenotypeProbe','LikelihoodPostprocessProbe']
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W]+[R/f'tests/oracles/{s}.java' for s in sources])
b=run([R/'scripts/cargo-local','build','--release','--locked','--examples','--message-format=json']);bins={x['target']['name']:x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable')};binary=bins['experimental_vcf']
def java(name):return ['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.'+name]
ref='AACGTTGCACTGATCGATGCTACGA';alts={'snp':ref[:11]+'A'+ref[12:],'insertion':ref[:11]+'AA'+ref[11:],'deletion':ref[:11]+ref[12:]}
def read(s):return '\t'.join([s,','.join(['30']*len(s)),','.join(['40']*len(s)),','.join(['40']*len(s)),','.join(['10']*len(s))])
def row(groups,m):return ','.join(map(str,groups))+'\t'+';'.join(','.join(map(str,r)) or '.' for r in m)
fixtures={};flows=0;tables=0;genotypes={};table_outputs={}
for kind,alt in alts.items():
 head=f'7\t{ref}\t{alt},{alt}\t0'
 graph=run(java('tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe'),head+'\n').strip()
 candidates=[s.rsplit(',',1)[0] for s in graph.split('\t')[2].split(';')]
 events=run(java('utils.haplotype.CandidateEventsProbe'),'\n'.join(f'syn\t101\t{ref}\t{c}' for c in candidates)+'\n').splitlines()
 groups=[0 if e=='.' else 1 for e in events];site=next(e for e in events if e!='.').split(',')
 reads=[read(ref),read(alt)]
 values=list(map(float,run(java('utils.pairhmm.PairHMMProbe'),'\n'.join(c+'\t'+r for c in candidates for r in reads)+'\n').splitlines()))
 raw=[values[2*i:2*i+2] for i in range(len(candidates))]
 for evidence,columns in [('reference',[0]),('alternate',[1]),('balanced',[0,1]),('no_evidence',[0,1])]:
  data='syn\t101\t'+head+'\n'+'\n'.join(reads[i] for i in columns)+'\n';matrix=[[r[i] for i in columns] for r in raw];args=['sample_A','1000']
  if evidence=='no_evidence':
   args+=['--fixed-postprocess','-3','true','0']
   post='\t'.join([str(candidates.index(ref)),'-3','true','0',','.join(str(len([ref,alt][i])) for i in columns),row(groups,matrix).split('\t')[1]])
   filtered=run(java('tools.walkers.haplotypecaller.LikelihoodPostprocessProbe'),post+'\n').strip().split('\t')[3]
   matrix=[[] if r=='.' else list(map(float,r.split(','))) for r in filtered.split(';')]
  expected=run(java('tools.walkers.genotyper.DiploidGenotypeProbe'),row(groups,matrix)+'\n').strip().split('\t')
  vcf=run([binary]+args,data);path=W/f'{kind}-{evidence}.vcf';path.write_text(vcf)
  decoded=run(java('utils.variant.ExperimentalVcfProbe')+[path]).strip().split('\t')
  assert decoded==site+['sample_A',expected[3],expected[2],'1000'],(decoded,site,expected)
  genotypes[decoded[6]]=genotypes.get(decoded[6],0)+1
  assert 'PASS' not in vcf and '##gatk_rust_scope=Experimental_' in vcf
  assert vcf.splitlines()[-1].split('\t')[5:9]==['.','.','.','GT:PL']
  flows+=1
  if evidence=='balanced':
   fixtures[kind]=(data,vcf)
   table=W/f'{kind}.table';run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'VariantsToTable','-V',path,'-O',table,'-F','CHROM','-F','POS','-F','REF','-F','ALT','-GF','GT','-GF','PL'])
   lines=table.read_text().splitlines();assert len(lines)==2
   fields=lines[1].split('\t');assert fields[:4]==[site[0],site[1],site[3],site[4]],lines
   assert fields[4]=='/'.join({"0":site[3],"1":site[4],".":"."}[g] for g in expected[3].split('/')) and fields[5]==expected[2],lines
   table_outputs[kind]=lines;tables+=1
# All failed computations must emit no header/record; metadata must not inject VCF lines.
data=fixtures['snp'][0]
bad=[(['bad\nsample','1000'],data),(['sample','124'],data),(['sample','0'],data),(['sample','2147483648'],data),(['.','1000'],data),(['sample','1000'],data.replace('syn\t101','syn\t0',1)),(['sample','1000'],data.replace(alts['snp']+','+alts['snp'],'.',1)),(['sample','1000'],data+'invalid\n'),(['sample','1000'],data.replace(ref[:11]+'A'+ref[12:],ref[:10]+'AA'+ref[12:])),(['sample','1000','--unknown'],data)]
for args,payload in bad:
 p=proc([binary]+args,payload);assert p.returncode==2 and not p.stdout,(args,p)
# Fixture publication only after all semantic/reader checks pass.
F=R/'tests/fixtures/experimental-vcf'
if '--write-fixtures' in sys.argv:F.mkdir(parents=True,exist_ok=True)
for kind,(data,vcf) in fixtures.items():
 for suffix,contents in [('input.tsv',data),('vcf',vcf)]:
  path=F/f'{kind}.{suffix}'
  if '--write-fixtures' in sys.argv:path.write_text(contents)
  else:assert path.read_text()==contents,path
summary={'stage':75,'original_component_vcf_flows':flows,'independent_HTSJDK_decodes':flows,'GATK_VariantsToTable_reads':tables,'genotype_distribution':genotypes,'failure_stdout_protection':len(bad),'fixtures':list(fixtures),'scope':'experimental prepared-string/read single-site VCF, original component fields only, no complete HaplotypeCaller comparison','original_tables':table_outputs}
(R/'docs/experimental-vcf-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
