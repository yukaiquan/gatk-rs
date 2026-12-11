import java.util.*;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeIndexCalculator;
import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;
class SelectionProbe {
 public static void main(String[] args){
 var alleles=List.of(Allele.create("A",true),Allele.create("C"),Allele.create("G"));
 for(String profile:List.of("both","first","none")){
 var gs=new ArrayList<Genotype>();int n=0;
 for(int p:new int[]{2,4,6}){int one=(!profile.equals("none")&&n==0)?p/2:0;int two=(profile.equals("both")&&n==1)?p/2:0;
 int[] pl=new int[GenotypeIndexCalculator.genotypeCount(p,3)];
 for(int c1=0;c1<=p;c1++)for(int c2=0;c2<=p-c1;c2++){int idx=GenotypeIndexCalculator.alleleCountsToIndex(0,p-c1-c2,1,c1,2,c2);pl[idx]=20*Math.abs(c1-one)+40*Math.abs(c2-two);}
 gs.add(new GenotypeBuilder("entry"+(n++),Collections.nCopies(p,Allele.NO_CALL)).PL(pl).make());}
 var vc=new VariantContextBuilder("numeric","nominal",1,1,alleles).genotypes(gs).make();var r=new AlleleFrequencyCalculator(10,.01,.00125,2).calculate(vc);
 for(double threshold:new double[]{0,30,1000}){var keep=new ArrayList<Integer>();for(int i=1;i<3;i++)if(r.passesThreshold(alleles.get(i),threshold))keep.add(i);
 System.out.println(profile+"\t"+(int)threshold+"\t"+r.getLog10PosteriorOfAlleleAbsent(alleles.get(1))+"\t"+r.getLog10PosteriorOfAlleleAbsent(alleles.get(2))+"\t"+keep);}
 }
 }
}
