import java.io.File;
import java.util.*;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeCalculationArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.AlleleFrequencyCalculator;
public class AfProbe {
 public static void main(String[] args) {
  var calc=AlleleFrequencyCalculator.makeCalculator(new GenotypeCalculationArgumentCollection());
  try(var reader=new VCFFileReader(new File(args[0]),false)) {
   for(var vc:reader) {
    var gs=new ArrayList<Genotype>();
    for(var g:vc.getGenotypes()) {var b=new GenotypeBuilder(g);if(g.hasPL()) b.PL(Arrays.copyOf(g.getPL(),3));gs.add(b.make());}
    var bi=new VariantContextBuilder(vc).alleles(vc.getAlleles().subList(0,2)).genotypes(gs).make();
    System.out.printf(Locale.ROOT,"%d\t%.12f\t%.12f\t%.12f%n",vc.getStart(),-10*calc.calculate(vc).log10ProbOnlyRefAlleleExists(),-10*calc.calculate(bi).log10ProbOnlyRefAlleleExists(),-10*calc.calculate(vc).getLog10PosteriorOfAlleleAbsent(vc.getAlternateAllele(0)));
   }
  }
 }
}
