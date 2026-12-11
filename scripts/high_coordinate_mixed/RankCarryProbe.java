import java.util.*;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.tools.walkers.annotator.*;
class RankCarryProbe {
 public static void main(String[] args){
 var r=Allele.create("A",true);var a=Allele.create("C");
 for(int p:new int[]{2,4,6}){
  var gt=new ArrayList<Allele>(Collections.nCopies(p,r));gt.set(p-1,a);
  var vc=new VariantContextBuilder("numeric","nominal",1,1,List.of(r,a)).genotypes(new GenotypeBuilder("n",gt).make()).make();
  for(RankSumTest annotation:List.of(new BaseQualityRankSumTest(),new MappingQualityRankSumTest(),new ReadPosRankSumTest())){
   var result=annotation.annotate(null,vc,null);if(!result.isEmpty())throw new IllegalStateException("unexpected recomputation");
   System.out.println(p+"\t"+annotation.getClass().getSimpleName()+"\tempty");
  }
 }
 }
}
