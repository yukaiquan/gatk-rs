// Numeric-only oracle, pinned GATK 4.7.0.0 Apache-2.0 API.
import java.util.*;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.tools.walkers.annotator.*;
class QualityProbe {
 public static void main(String[] args){
 var r=Allele.create("A",true);var a=Allele.create("C");
 for(int k=0;k<8;k++){
 var gs=new ArrayList<Genotype>();
 for(int i=0;i<(k==1||k==5||k==6?2:1);i++){
 int p=k==5?(i==0?4:6):2;
 var gt=new ArrayList<Allele>(Collections.nCopies(p,r));gt.set(p-1,k==7?Allele.SPAN_DEL:a);
 var b=new GenotypeBuilder("n"+i,gt).DP(100);
 if(k!=2)b.AD(k==3?new int[]{0,0}:k==1&&i==0?new int[]{9,1}:k==7?new int[]{8,0,2}:new int[]{8,2});
 b.PL(k==7?new int[]{80,100,200,0,200,80}:p==2?new int[]{80,0,80}:new int[p+1]);gs.add(b.make());
 }
 var vc=new VariantContextBuilder("numeric","nominal",1,1,k==7?List.of(r,a,Allele.SPAN_DEL):List.of(r,a)).genotypes(gs).log10PError(-10).make();
 var q=new QualByDepth().annotate(null,vc,null);var e=new ExcessHet().annotate(null,vc,null);
 System.out.println(k+"\t"+q.getOrDefault("QD",".")+"\t"+e.getOrDefault("ExcessHet","."));
 }
 var g=new GenotypeBuilder("high",List.of(r,a)).AD(new int[]{8,2}).PL(new int[]{80,0,80}).make();
 for(double qual:new double[]{349.9,350,350}) {
 var v=new VariantContextBuilder("numeric","nominal",1,1,List.of(r,a)).genotypes(g).log10PError(-qual/10).make();
 System.err.println("high-branch\t"+qual+"\t"+new QualByDepth().annotate(null,v,null));
 }
 }
}
