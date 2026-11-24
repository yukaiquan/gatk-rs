package org.broadinstitute.hellbender.tools.walkers.genotyper;
import java.io.*;
import java.util.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.genotyper.*;
import org.broadinstitute.hellbender.utils.variant.*;
import htsjdk.variant.variantcontext.*;
/** Pinned original NON_REF augmentation and genotype APIs; test only. */
public class NonRefLikelihoodProbe {
 public static void main(String[] args)throws Exception {
  BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
  for(String line;(line=in.readLine())!=null;){
   String[] rows=line.split(";");int n=rows[0].split(",").length;
   List<Allele> alleles=Arrays.asList(Allele.create("A",true),Allele.create("C"));
   List<SimpleInterval> reads=new ArrayList<>();for(int i=0;i<n;i++)reads.add(new SimpleInterval("syn",i+1,i+1));
   AlleleLikelihoods<SimpleInterval,Allele> m=new AlleleLikelihoods<>(new IndexedSampleList("sample"),new IndexedAlleleList<>(alleles),Collections.singletonMap("sample",reads));
   for(int a=0;a<2;a++){String[] v=rows[a].split(",");for(int j=0;j<n;j++)m.sampleMatrix(0).set(a,j,Double.parseDouble(v[j]));}
   m.addNonReferenceAllele(Allele.NON_REF_ALLELE);
   StringJoiner nonref=new StringJoiner(",");for(int j=0;j<n;j++)nonref.add(Double.toString(m.sampleMatrix(0).get(2,j)));
   GenotypeLikelihoods gl=GenotypeLikelihoodCalculator.log10GenotypeLikelihoods(2,m.sampleMatrix(0));
   List<Allele> out=Arrays.asList(alleles.get(0),alleles.get(1),Allele.NON_REF_ALLELE);
   Genotype original=new GenotypeBuilder("sample",Arrays.asList(Allele.NO_CALL,Allele.NO_CALL)).make();GenotypeBuilder gb=new GenotypeBuilder(original);
   GATKVariantContextUtils.makeGenotypeCall(2,gb,GenotypeAssignmentMethod.USE_PLS_TO_ASSIGN,gl.getAsVector(),out,original,null);Genotype gt=gb.make();
   StringJoiner genotype=new StringJoiner("/");for(Allele a:gt.getAlleles())genotype.add(a.isNoCall()?".":Integer.toString(out.indexOf(a)));
   int[] ad=new int[3];for(AlleleLikelihoods<SimpleInterval,Allele>.BestAllele b:m.bestAllelesBreakingTies("sample")){if(b.isInformative())ad[out.indexOf(b.allele)]++;}
   StringJoiner pl=new StringJoiner(",");for(int v:gl.getAsPLs())pl.add(Integer.toString(v));
   int gq=GATKVariantContextUtils.calculateGQFromPLs(gl.getAsPLs());
   System.out.println(nonref+"\t"+pl+"\t"+genotype+"\t"+Math.min(gq,99)+"\t"+(gt.isCalled()?ad[0]+","+ad[1]+","+ad[2]:".")+"\t"+n);
  }
 }
}
