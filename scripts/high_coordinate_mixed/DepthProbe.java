import java.util.*;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFsEngine;
class DepthProbe {
 public static void main(String[] args)throws Exception{
 var method=GenotypeGVCFsEngine.class.getDeclaredMethod("cleanupGenotypeAnnotations",VariantContext.class,boolean.class,boolean.class);method.setAccessible(true);
 for(int k=0;k<8;k++){
 var ref=Allele.create("A",true);var alt=Allele.create("C");
 var alleles=k==5?List.of(ref): k==6?List.of(ref,alt,Allele.SPAN_DEL):List.of(ref,alt);
 var b=new GenotypeBuilder("nominal",k==7?List.of(ref,alt):List.of(ref,ref));
 if(k!=3)b.DP(k==2?0:10);
 if(k==0)b.AD(new int[]{7,3});if(k==4)b.attribute("MIN_DP",4);
 var vc=new VariantContextBuilder("numeric","nominal",1,1,alleles).genotypes(b.make()).make();
 @SuppressWarnings("unchecked") var result=(List<Genotype>)method.invoke(null,vc,false,false);var g=result.get(0);
 System.out.println(k+"\t"+(g.hasDP()?g.getDP():".")+"\t"+(g.hasAD()?Arrays.toString(g.getAD()):"."));
 }
 }
}
