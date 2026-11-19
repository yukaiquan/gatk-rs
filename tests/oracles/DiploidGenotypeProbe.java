package org.broadinstitute.hellbender.tools.walkers.genotyper;
import java.io.*;
import java.util.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.utils.genotyper.*;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.variant.*;
/** Original max marginalization, diploid GL/PL and explicit USE_PLS_TO_ASSIGN. */
public final class DiploidGenotypeProbe {
 static double number(String s){return s.equals("-inf")?Double.NEGATIVE_INFINITY:Double.parseDouble(s);}
 static String values(double[] x){StringJoiner out=new StringJoiner(",");for(double v:x)out.add(Double.toString(v));return x.length==0?".":out.toString();}
 public static void main(String[] args)throws Exception{
  BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
  for(String line;(line=in.readLine())!=null;){
   String[] f=line.split("\t",-1),groups=f[0].split(","),rows=f[1].split(";");int n=rows[0].equals(".")?0:rows[0].split(",").length;
   List<Haplotype> haps=new ArrayList<>();for(int i=0;i<rows.length;i++){byte[] seq=new byte[6];int code=i;for(int j=0;j<6;j++){seq[j]=(byte)"ACGT".charAt(code%4);code/=4;}haps.add(new Haplotype(seq,i==0));}
   List<SimpleInterval> evidence=new ArrayList<>();for(int i=0;i<n;i++)evidence.add(new SimpleInterval("syn",i+1,i+1));
   AlleleLikelihoods<SimpleInterval,Haplotype> input=new AlleleLikelihoods<>(new IndexedSampleList("sample"),new IndexedAlleleList<>(haps),Collections.singletonMap("sample",evidence));
   for(int i=0;i<rows.length;i++)if(n>0){String[] v=rows[i].split(",");for(int j=0;j<n;j++)input.sampleMatrix(0).set(i,j,number(v[j]));}
   List<Allele> alleles=Arrays.asList(Allele.create("A",true),Allele.create("C",false));
   Map<Allele,List<Haplotype>> mapping=new LinkedHashMap<>();for(Allele a:alleles)mapping.put(a,new ArrayList<>());
   for(int i=0;i<groups.length;i++)mapping.get(alleles.get(Integer.parseInt(groups[i]))).add(haps.get(i));
   AlleleLikelihoods<SimpleInterval,Allele> result=input.marginalize(mapping);
   double[][] m=new double[2][n];for(int a=0;a<2;a++)for(int j=0;j<n;j++)m[a][j]=result.sampleMatrix(0).get(a,j);
   GenotypeLikelihoods gl=GenotypeLikelihoodCalculator.log10GenotypeLikelihoods(2,result.sampleMatrix(0));
   Genotype original=new GenotypeBuilder("sample",Arrays.asList(Allele.NO_CALL,Allele.NO_CALL)).make();
   GenotypeBuilder gb=new GenotypeBuilder(original);
   GATKVariantContextUtils.makeGenotypeCall(2,gb,GenotypeAssignmentMethod.USE_PLS_TO_ASSIGN,gl.getAsVector(),alleles,original,null);
   Genotype gt=gb.make();StringJoiner genotype=new StringJoiner("/");for(Allele a:gt.getAlleles())genotype.add(a.isNoCall()?".":Integer.toString(alleles.indexOf(a)));
   StringJoiner pl=new StringJoiner(",");for(int v:gl.getAsPLs())pl.add(Integer.toString(v));
   System.out.println(values(m[0])+";"+values(m[1])+"\t"+values(gl.getAsVector())+"\t"+pl+"\t"+genotype);
  }
 }
}
