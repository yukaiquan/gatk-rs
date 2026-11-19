package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;
import java.io.*;
import java.util.*;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.genotyper.*;
import org.broadinstitute.hellbender.utils.haplotype.*;
import org.broadinstitute.hellbender.utils.read.CigarUtils;
import org.broadinstitute.hellbender.utils.smithwaterman.*;
import org.broadinstitute.hellbender.utils.variant.*;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeLikelihoodCalculator;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeAssignmentMethod;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy;
/** Actual original EventMap -> merged alleles -> haplotype map -> max marginalization -> GL/PL/GT. */
public final class MultiSiteProbe {
 static String values(double[] a){StringJoiner j=new StringJoiner(",");for(double v:a)j.add(Double.toString(v));return j.toString();}
 public static void main(String[] args)throws Exception {
  BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
  for(String line;(line=in.readLine())!=null;) {
   String[] f=line.split("\t",-1),seqs=f[4].split(","),rows=f[5].split(";");byte[] ref=f[3].getBytes(java.nio.charset.StandardCharsets.US_ASCII);int start=Integer.parseInt(f[1]),n=rows[0].split(",").length;
   List<Haplotype> haps=new ArrayList<>();
   for(String seq:seqs){byte[] b=seq.getBytes(java.nio.charset.StandardCharsets.US_ASCII);Haplotype h=new Haplotype(b,seq.equals(f[3]));h.setCigar(CigarUtils.calculateCigar(ref,b,SmithWatermanJavaAligner.getInstance(),SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS,SWOverhangStrategy.SOFTCLIP));h.setAlignmentStartHapwrtRef(0);haps.add(h);}
   EventMap.buildEventMapsForHaplotypes(haps,ref,new SimpleInterval(f[0],start,start+ref.length-1),false,0);
   List<SimpleInterval> evidence=new ArrayList<>();for(int i=0;i<n;i++)evidence.add(new SimpleInterval(f[0],start,start));
   AlleleLikelihoods<SimpleInterval,Haplotype> input=new AlleleLikelihoods<>(new IndexedSampleList("sample"),new IndexedAlleleList<>(haps),Collections.singletonMap("sample",evidence));
   for(int i=0;i<rows.length;i++){String[] v=rows[i].split(",");for(int j=0;j<n;j++)input.sampleMatrix(0).set(i,j,Double.parseDouble(v[j]));}
   StringJoiner out=new StringJoiner("|");
   for(int pos:EventMap.getEventStartPositions(haps)) {
    VariantContext vc=AssemblyBasedCallerUtils.makeMergedVariantContext(AssemblyBasedCallerUtils.getVariantsFromActiveHaplotypes(pos,haps,true));
    Map<Allele,List<Haplotype>> mapping=AssemblyBasedCallerUtils.createAlleleMapper(vc,pos,haps,true);
    if(vc.getNAlleles()!=2 || !vc.isSNP())throw new IllegalArgumentException("oracle profile requires biallelic SNP subset");
    StringJoiner groups=new StringJoiner(",");for(Haplotype h:haps){int g=-1;for(int i=0;i<2;i++)if(mapping.get(vc.getAlleles().get(i)).contains(h)){if(g>=0)throw new IllegalStateException("ambiguous");g=i;}if(g<0)throw new IllegalStateException("missing");groups.add(Integer.toString(g));}
    AlleleLikelihoods<SimpleInterval,Allele> result=input.marginalize(mapping);double[][] m=new double[2][n];for(int i=0;i<2;i++)for(int j=0;j<n;j++)m[i][j]=result.sampleMatrix(0).get(i,j);
    GenotypeLikelihoods gl=GenotypeLikelihoodCalculator.log10GenotypeLikelihoods(2,result.sampleMatrix(0));Genotype original=new GenotypeBuilder("sample",Arrays.asList(Allele.NO_CALL,Allele.NO_CALL)).make();GenotypeBuilder gb=new GenotypeBuilder(original);
    GATKVariantContextUtils.makeGenotypeCall(2,gb,GenotypeAssignmentMethod.USE_PLS_TO_ASSIGN,gl.getAsVector(),vc.getAlleles(),original,null);
    StringJoiner gt=new StringJoiner("/");for(Allele a:gb.make().getAlleles())gt.add(a.isNoCall()?".":Integer.toString(vc.getAlleles().indexOf(a)));StringJoiner pl=new StringJoiner(",");for(int p:gl.getAsPLs())pl.add(Integer.toString(p));
    out.add(vc.getContig()+","+pos+","+vc.getEnd()+","+vc.getReference().getDisplayString()+","+vc.getAlternateAllele(0).getDisplayString()+"\t"+groups+"\t"+values(m[0])+";"+values(m[1])+"\t"+values(gl.getAsVector())+"\t"+pl+"\t"+gt);
   }
   System.out.println(out);
  }
 }
}
