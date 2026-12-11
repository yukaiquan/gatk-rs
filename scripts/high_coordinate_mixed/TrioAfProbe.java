import java.io.File;
import java.util.*;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.utils.GenotypeUtils;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeCalculationArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;
class TrioAfProbe {
 public static void main(String[] args){
 var cfg=new GenotypeCalculationArgumentCollection();System.err.println("priors "+cfg.snpHeterozygosity+" "+cfg.indelHeterozygosity+" "+cfg.heterozygosityStandardDeviation);
 var calc=AlleleFrequencyCalculator.makeCalculator(cfg);
 for(String path:args)try(var reader=new VCFFileReader(new File(path),false)){
 for(var vc:reader){if(vc.getAlternateAlleles().stream().noneMatch(a->!a.isSymbolic()))continue;
 for(String mode:List.of("trim-all","trim-omit-dp0","trim-missing-dp0-pl")){
 var gs=new ArrayList<Genotype>();
 for(var g:vc.getGenotypes()){
  if(mode.equals("trim-omit-dp0")&&g.getDP()==0)continue;
  if(mode.equals("trim-missing-dp0-pl")&&g.getDP()==0)g=new GenotypeBuilder(g).noPL().make();
  gs.add(g);
 }
 var builder=new VariantContextBuilder(vc).genotypes(gs);
 if(mode.startsWith("trim-")){
 var keep=vc.getAlleles().stream().filter(x->!x.equals(Allele.NON_REF_ALLELE)).toList();
 int[] map=keep.stream().mapToInt(x->vc.getAlleleIndex(x)).toArray();var trimmed=new ArrayList<Genotype>();
 for(var g:gs){if(!g.hasPL()){trimmed.add(new GenotypeBuilder(g).noAD().make());continue;}int[] indices=org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeIndexCalculator.newToOldGenotypeMap(g.getPloidy(),map);int[] pl=Arrays.stream(indices).map(i->g.getPL()[i]).toArray();trimmed.add(new GenotypeBuilder(g).PL(pl).noAD().make());}
 builder.alleles(keep).genotypes(trimmed);
 }
 var v=builder.make();var r=calc.calculate(v);
 System.out.println(new File(path).getName()+"\t"+vc.getStart()+"\t"+mode+"\t"+(-10*r.log10ProbOnlyRefAlleleExists())+"\t"+Arrays.toString(r.getAlleleCountsOfMLE())+"\t"+gs.stream().map(g->g.getSampleName()+":"+GenotypeUtils.genotypeIsUsableForAFCalculation(g)).toList());
 }
 }
 }
 }
}
