package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;
import java.io.*;
import java.util.*;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.Genotype;
import org.broadinstitute.hellbender.tools.walkers.genotyper.MinimalGenotypingEngine;
import org.broadinstitute.hellbender.tools.walkers.genotyper.StandardCallerArgumentCollection;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
// Test adapter invokes original HTSJDK PL roundtrip and GATK posterior engine.
public final class ActivityPosteriorProbe {
 public static void main(String[] args)throws Exception {
  BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
  Map<Integer,MinimalGenotypingEngine> engines=new HashMap<>();
  for(String line;(line=in.readLine())!=null;){
   double[] gl=Arrays.stream(line.split(",",-1)).mapToDouble(Double::parseDouble).toArray();
   int ploidy=gl.length-1;
   MinimalGenotypingEngine engine=engines.computeIfAbsent(ploidy,p->{StandardCallerArgumentCollection c=new StandardCallerArgumentCollection();c.genotypeArgs.samplePloidy=p;return new MinimalGenotypingEngine(c,new IndexedSampleList("sample"));});
   Genotype g=new GenotypeBuilder("sample").PL(gl).make();
   double result=engine.calculateSingleSampleRefVsAnyActiveStateProfileValue(g.getLikelihoods().getAsVector());
   StringJoiner pls=new StringJoiner(",");for(int v:g.getPL())pls.add(Integer.toString(v));
   System.out.println(pls+"\t"+result);
  }
 }
}
