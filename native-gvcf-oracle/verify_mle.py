#!/usr/bin/env python3
"""Separate AF counterexamples from the unchanged single-contributor native command profile."""
import argparse,hashlib,json,pathlib,random,subprocess,sys
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'joint-oracle'));from run import META,HASH
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==HASH
EX=R/'target/debug/examples/site_qual_dev';NATIVE=R/'target/debug/examples/native_joint_dev'
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),env=env,capture_output=True,text=True,timeout=120)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
seq='A'*100
(O/'ref.fa').write_text('>ctg\n'+seq+'\n');(O/'ref.fa.fai').write_text('ctg\t100\t5\t100\t101\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:ctg\tLN:100\n')
strong=[80,0,80,90,100,120];rows=[];cases=[]
for b in range(1,13):
 pl=[b,0,80,90,100,120];fields=['ctg',str(b+10),'.','A','T,<NON_REF>','.','.','.','GT:AD:DP:GQ:PL']
 fields += [f'0/1:6,6,0:12:{sorted(x[:3])[1]}:'+','.join(map(str,x)) for x in [strong,pl]]
 rows.append('\t'.join(fields));cases.append([strong,pl])
vcf=O/'counterexamples.g.vcf';vcf.write_text(META+'A\tB\n'+'\n'.join(rows)+'\n')
r=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'GenotypeGVCFs','-R',O/'ref.fa','-V',vcf,'-O',O/'original.vcf']);(O/'original.stderr').write_text(r.stderr);assert r.returncode==0,r.stderr[-3000:]
actual_rows=[l.split('\t') for l in (O/'original.vcf').read_text().splitlines() if not l.startswith('#')];assert len(actual_rows)==12
results=[]
for pls,f in zip(cases,actual_rows):
 info=dict(x.split('=',1) for x in f[7].split(';'));evidence=['12:'+','.join(map(str,pl)) for pl in pls]
 mle=int(ok([EX,'--mle',*evidence],{'PATH':''}).strip());reverse=int(ok([EX,'--mle',*evidence[::-1]],{'PATH':''}).strip())
 assert mle==reverse==int(info['MLEAC']);assert info['AC']=='2' and info['AF']=='0.500' and info['AN']=='4';assert float(info['MLEAF'])==mle/4
 results.append(dict(b_rr=pls[1][0],original_info=info,model_mleac=mle,model_mleaf=mle/4,samples=f[9:]))
assert (results[4]['model_mleac'],results[7]['model_mleac'])==(1,2)
# Direct AF oracle compares broader model-only cases without admitting new native inputs.
probe=O/'MleProbe.java';probe.write_text('''import java.io.*;import java.util.*;import htsjdk.variant.vcf.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;
class MleProbe {public static void main(String[] args){var c=AlleleFrequencyCalculator.makeCalculator(new GenotypeCalculationArgumentCollection());try(var r=new VCFFileReader(new File(args[0]),false)){for(var v:r)System.out.println(c.calculate(v).getAlleleCountAtMLE(v.getAlternateAllele(0)));}}}
''');ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,probe])
rng=random.Random(20261124);matrix=list(cases)
for _ in range(200):
 pair=[]
 for sample in range(2):
  pl=[rng.randrange(121) for _ in range(6)];m=min(pl);pair.append([x-m for x in pl])
 matrix.append(pair)
matrix += [[strong,[0]*6],[[0]*6,[0]*6],[strong,[0,30,300,30,300,300]]]
text=META+'A\tB\n'
for i,pair in enumerate(matrix):
 text+='\t'.join(['ctg',str(i+1),'.','A','T,<NON_REF>','.','.','.','GT:DP:PL']+['./.:12:'+','.join(map(str,pl)) for pl in pair])+'\n'
# Header length must cover the component matrix; no reference sequence is used by this API.
text=text.replace('length=100','length=1000');matrix_file=O/'matrix.g.vcf';matrix_file.write_text(text)
gold=list(map(int,ok(['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'MleProbe',matrix_file]).split()));assert len(gold)==len(matrix)
for pair,want in zip(matrix,gold):
 got=int(ok([EX,'--mle',*['12:'+','.join(map(str,x)) for x in pair]],{'PATH':''}));assert got==want,(pair,want,got)
# A coincident second contributor remains rejected at the actual native entry.
F=R/'tests/work/native-strands/forward';source=(F/'A.g.vcf').read_text();second=source.replace('\tA\n','\tB\n');(O/'second-native.g.vcf').write_text(second)
before=set(O.iterdir());r=run([NATIVE,F/'ref.fa',F/'A.g.vcf',O/'second-native.g.vcf',O/'unsupported.vcf'],{'PATH':''});assert r.returncode==2 and not r.stdout and set(O.iterdir())==before and 'exactly one SNP' in r.stderr,r.stderr
# Every original malformed diagnostic input still fails, without stdout.
for ev in ['12:1,1,1,1,1,1','12:0,1','1000001:0,1,2,3,4,5','12:0,10001,2,3,4,5']:
 r=run([EX,'--mle','12:80,0,80,90,100,120',ev],{'PATH':''});assert r.returncode==2 and not r.stdout
report=dict(jar_sha256=HASH,original_full_command_cases=results,component_matrix_count=len(matrix),component_matrix_sha256=hashlib.sha256(text.encode()).hexdigest(),native_two_contributor_refusal=r'Unchanged single-contributor bound; counterexamples are model diagnostic coverage, not newly accepted native VCF input',remaining_info=['AF','BaseQRankSum','ExcessHet','MQRankSum','ReadPosRankSum'])
(O/'verification.json').write_text(json.dumps(report,indent=2)+'\n');print(f'12 full-original-command counterexamples vs Rust model CLI; {len(matrix)} AF oracle cases; native boundary and 4 diagnostic refusals')
