import java.util.*;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.tools.walkers.annotator.*;
class StrandProbe {
 public static void main(String[] args){
 int[][][] cases={ {null},{{0,0,0,0}},{{1,0,0,1}},{{2,0,0,1}},{{10,0,0,10}},{{8,7,8,7},{8,7,8,7}},{{1,0,0,1},{10,1,2,8}},{{50,0,0,50},{0,50,50,0}} };
 for(int k=0;k<cases.length;k++)for(boolean star:new boolean[]{false,true}){
  var r=Allele.create("A",true);var a=Allele.create("C");var gs=new ArrayList<Genotype>();int s=0;
  for(int[] counts:cases[k]){var b=new GenotypeBuilder("n"+(s++),Collections.nCopies(s==1?2:6,Allele.NO_CALL));if(counts!=null)b.attribute("SB",counts[0]+","+counts[1]+","+counts[2]+","+counts[3]);gs.add(b.make());}
  var vc=new VariantContextBuilder("numeric","nominal",1,1,star?List.of(r,a,Allele.SPAN_DEL):List.of(r,a)).genotypes(gs).make();
  var fs=new FisherStrand().annotate(null,vc,null);var sor=new StrandOddsRatio().annotate(null,vc,null);
  System.out.println(k+"\t"+star+"\t"+fs.getOrDefault("FS",".")+"\t"+sor.getOrDefault("SOR","."));
 }
 }
}
