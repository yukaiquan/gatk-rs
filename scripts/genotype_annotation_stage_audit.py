#!/usr/bin/env python3
"""Trace original regenotypeVC annotation inputs on approved frozen artificial files."""
import argparse,hashlib,json,os,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert sha(J)==PIN
frozen=json.loads((R/'docs/cohort-scale-diagnostic-results.json').read_text())
def ok(c,stdin=None,env=None):
 q=subprocess.run(list(map(str,c)),input=stdin,text=True,capture_output=True,timeout=120,env=env);assert q.returncode==0,(c,q.stderr[-5000:]);return q.stdout
(O/'StageProbe.java').write_text('''import java.util.*;import java.nio.file.*;import java.lang.reflect.*;import htsjdk.variant.variantcontext.*;import htsjdk.variant.vcf.*;import org.broadinstitute.hellbender.tools.walkers.*;import org.broadinstitute.hellbender.tools.walkers.annotator.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.*;import org.broadinstitute.hellbender.engine.*;import org.broadinstitute.hellbender.utils.*;import org.broadinstitute.hellbender.utils.genotyper.*;import org.broadinstitute.hellbender.utils.read.*;
class StageProbe {
static String gt(VariantContext vc,Genotype g){return String.join("/",g.getAlleles().stream().map(a->a.isNoCall()?".":Integer.toString(vc.getAlleles().indexOf(a))).toList());}
static void trace(String stage,VariantContext vc){System.out.println("STAGE\\t"+stage+"\\t"+vc.getAlleles());for(Genotype g:vc.getGenotypesOrderedByName())System.out.println("SAMPLE\\t"+stage+"\\t"+g.getSampleName()+"\\t"+gt(vc,g)+"\\t"+(g.hasGQ()?g.getGQ():".")+"\\t"+(g.hasPL()?Arrays.toString(g.getPL()).replace(" ",""):".")+"\\t"+(g.hasDP()?g.getDP():".")+"\\t"+(GenotypeUtils.isCalledAndDiploidWithLikelihoodsOrWithGQ(g)||GenotypeUtils.isDiploidWithLikelihoods(g)));}
static class Tap implements InfoFieldAnnotation {final InbreedingCoeff actual=new InbreedingCoeff();public List<String>getKeyNames(){return actual.getKeyNames();}public Map<String,Object>annotate(ReferenceContext r,VariantContext vc,AlleleLikelihoods<GATKRead,Allele> l){trace("annotation",vc);try{Method fm=PedigreeAnnotation.class.getDeclaredMethod("getFounderGenotypes",VariantContext.class);fm.setAccessible(true);var founders=(GenotypesContext)fm.invoke(actual,vc);System.out.println("FOUNDERS\\t"+String.join(",",new TreeSet<>(founders.getSampleNames()))+"\\t"+founders.stream().filter(g->GenotypeUtils.isCalledAndDiploidWithLikelihoodsOrWithGQ(g)||GenotypeUtils.isDiploidWithLikelihoods(g)).count());}catch(Exception e){throw new RuntimeException(e);}return actual.annotate(r,vc,l);}}
public static void main(String[] args)throws Exception{Locale.setDefault(Locale.US);for(String path:args){System.out.println("FILE\\t"+path);try(VCFFileReader reader=new VCFFileReader(Path.of(path),false)){var header=reader.getFileHeader();var ae=new VariantAnnotatorEngine(List.of(new Tap(),new ExcessHet(),new QualByDepth(),new ChromosomeCounts()),null,List.of(),false,false);var engine=new GenotypeGVCFsEngine(ae,new GenotypeCalculationArgumentCollection(),false,header,false);Field field=GenotypeGVCFsEngine.class.getDeclaredField("outputHeader");field.setAccessible(true);field.set(engine,header);Method m=GenotypeGVCFsEngine.class.getDeclaredMethod("regenotypeVC",VariantContext.class,ReferenceContext.class,FeatureContext.class,boolean.class);m.setAccessible(true);for(var vc:reader){if(vc.getStart()!=49)continue;trace("merged",vc);var out=(VariantContext)m.invoke(engine,vc,new ReferenceContext(),new FeatureContext(),false);trace("final",out);System.out.println("ROW\\t"+new VCFEncoder(header,true,true).encode(out));}}}}
}
''')
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,O/'StageProbe.java'])
rs='#[path='+json.dumps(str(R/'src/inbreeding_coeff.rs'))+'] mod ic;\n'+'''use std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let mut s=Vec::new();for t in l.split_whitespace(){let v:Vec<_>=t.split(':').collect();s.push(ic::Sample{call:match v[0]{"0/0"=>ic::Call::Reference,"0/1"=>ic::Call::Heterozygous,"1/1"=>ic::Call::Alternate,_=>ic::Call::Uncalled},gq:v[1].parse().ok(),pl:if v[2]=="."{None}else{Some(v[2].split(',').map(|x|x.parse().unwrap()).collect::<Vec<_>>().try_into().unwrap())}});}let a=ic::annotate(&s).unwrap();println!("{} {}",a.informative_samples,a.value.unwrap_or(".".into()));}}'''
(O/'probe.rs').write_text(rs);ok([R/'.cargo/bin/rustc','--edition=2024',O/'probe.rs','-o',O/'probe'],env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup')))
paths=[]
for case in frozen['cases']:
 d=R/'tests/work/cohort-scale-verified'/f'n{case["n"]}-k{case["contributors"]}';path=d/(case['order']+'.merged.g.vcf');rows=[l for l in path.read_text().splitlines() if not l.startswith('#')];assert rows==case['merged_rows'];paths.append(path)
trace=ok(['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'StageProbe',*paths]);(O/'trace.tsv').write_text(trace)
parsed=[]
for line in trace.splitlines():
 f=line.split('\t')
 if f[0]=='FILE':parsed.append(dict(path=f[1],stages={},rows=[]))
 elif f[0]=='STAGE':parsed[-1]['stages'][f[1]]=dict(alleles=f[2],samples=[])
 elif f[0]=='SAMPLE':parsed[-1]['stages'][f[1]]['samples'].append(dict(name=f[2],gt=f[3],gq=f[4],pl=f[5],dp=f[6],counts=f[7]))
 elif f[0]=='FOUNDERS':parsed[-1]['founders']=dict(names=f[1].split(','),usable=int(f[2]))
 elif f[0]=='ROW':parsed[-1]['rows'].append('\t'.join(f[1:]))
assert len(parsed)==len(frozen['cases'])
results=[]
for case,t in zip(frozen['cases'],parsed):
 assert t['rows']==case['final_rows'],(case['n'],t['rows'],case['final_rows'])
 stage=t['stages']['annotation'];final=t['stages']['final'];merged=t['stages']['merged'];assert stage['alleles']==final['alleles']=='[A*, C]'
 assert t['founders']==dict(names=[s['name'] for s in stage['samples']],usable=case['n']);assert stage['samples']==final['samples'];assert len(stage['samples'])==case['n'];assert all(s['gt']=='./.' and len(s['pl'].strip('[]').split(','))==6 for s in merged['samples'])
 assert all(s['counts']=='true' and len(s['pl'].strip('[]').split(','))==3 for s in stage['samples'])
 inp=' '.join(s['gt']+':'+s['gq']+':'+s['pl'].strip('[]') for s in stage['samples'])+'\n';got=ok([O/'probe'],inp,{'PATH':''}).strip();info=dict(x.split('=',1) for x in t['rows'][0].split('\t')[7].split(';'));assert got==str(case['n'])+' '+info.get('InbreedingCoeff','.')
 expected_keys={'AC','AF','AN','DP','ExcessHet','MLEAC','MLEAF','QD'}|({'InbreedingCoeff'} if case['n']>=10 else set());assert set(info)==expected_keys
 # Other INFO was independently calculated by the previous numerical audit,
 # not newly generated by a full Rust genotyping pipeline in this experiment.
 results.append(dict(n=case['n'],contributors=case['contributors'],order=case['order'],input_sha256=sha(pathlib.Path(t['path'])),stages=t['stages'],founders=t['founders'],original_final_rows=t['rows'],rust_ic=got,info=info,full_original_engine_row_matches_frozen=True))
report=dict(jar_sha256=PIN,frozen_sha256=sha(R/'docs/cohort-scale-diagnostic-results.json'),kernel_sha256=sha(R/'src/inbreeding_coeff.rs'),trace_sha256=sha(O/'trace.tsv'),cases=results,scope='Instrumented original engine regenotypeVC, no CLI traversal rerun; Rust computes IC from observed annotation-stage evidence only; no public admission')
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(results),'engine rows, annotation-stage traces and Rust IC comparisons')
