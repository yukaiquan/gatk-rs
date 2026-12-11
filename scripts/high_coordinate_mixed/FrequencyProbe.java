import java.util.*;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.tools.walkers.genotyper.*;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
class FrequencyProbe extends GenotypingEngine<StandardCallerArgumentCollection> {
 FrequencyProbe(){super(new StandardCallerArgumentCollection(),new IndexedSampleList("nominal"),false);}
 protected String callSourceString(){return "numeric";}
 protected boolean forceKeepAllele(Allele a){return false;}
 public static void main(String[] args)throws Exception{
 var method=GenotypingEngine.class.getDeclaredMethod("calculateMLEAlleleFrequencies",List.class,GenotypesContext.class);method.setAccessible(true);
 var labels=List.of(Allele.create("A",true),Allele.create("C"),Allele.SPAN_DEL);
 int[][][] cases={{{0,1},{-1,-1,-1,-1},{0,0,0,2,2,2}},{{0,-1},{-1,-1,-1,-1},{0,0,0,2,2,2}},{{0,1},{0,0,0,0},{0,0,0,2,2,2}}};
 for(int k=0;k<cases.length;k++){
 var gc=GenotypesContext.create();int n=0;
 for(var row:cases[k]){var alleles=new ArrayList<Allele>();for(int a:row)alleles.add(a<0?Allele.NO_CALL:labels.get(a));gc.add(new GenotypeBuilder("n"+(n++),alleles).make());}
 var counts=k==1?List.of(9,3):List.of(1,3);
 System.out.println(k+"\t"+gc.stream().flatMap(g->g.getAlleles().stream()).filter(Allele::isCalled).count()+"\t"+method.invoke(new FrequencyProbe(),counts,gc));
 }
 }
}
