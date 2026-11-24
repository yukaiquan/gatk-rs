package org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading;
import java.io.*;
import java.util.*;
import java.nio.charset.StandardCharsets;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs.*;
public final class AssemblyPathsProbe {
 static String seq(byte[] b){return new String(b,StandardCharsets.US_ASCII);}
 public static void main(String[] args)throws Exception {
  BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
  for(String line;(line=in.readLine())!=null;){
   String[] f=line.split("\t",-1);ReadThreadingGraph g=new ReadThreadingGraph(Integer.parseInt(f[0]));
   g.addSequence("ref",f[1].getBytes(StandardCharsets.US_ASCII),true);
   if(!f[2].equals("."))for(String r:f[2].split(",",-1))g.addSequence("read",r.getBytes(StandardCharsets.US_ASCII),false);
   g.buildGraphIfNecessary();new LowWeightChainPruner<MultiDeBruijnVertex,MultiSampleEdge>(Integer.parseInt(f[3])).pruneLowWeightChains(g);
   if(args.length==1 && args[0].equals("tails"))g.recoverDanglingTails(Integer.parseInt(f[3]),4,false,org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanJavaAligner.getInstance(),org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAlignmentConstants.STANDARD_NGS);
   List<String> vertices=new ArrayList<>(),edges=new ArrayList<>(),paths=new ArrayList<>();
   for(MultiDeBruijnVertex v:g.vertexSet())vertices.add(seq(v.getSequence()));
   for(MultiSampleEdge e:g.edgeSet())edges.add(seq(g.getEdgeSource(e).getSequence())+","+seq(g.getEdgeTarget(e).getSequence())+","+e.getMultiplicity()+","+(e.isRef()?1:0));
   Collections.sort(vertices);Collections.sort(edges);
   GraphBasedKBestHaplotypeFinder<MultiDeBruijnVertex,MultiSampleEdge> finder=new GraphBasedKBestHaplotypeFinder<>(g,g.getReferenceSourceVertex(),g.getReferenceSinkVertex());
   for(KBestHaplotype<MultiDeBruijnVertex,MultiSampleEdge> p:finder.findBestHaplotypes(257))paths.add(seq(p.getBases())+","+p.score());
   System.out.println(String.join(",",vertices)+"\t"+String.join(";",edges)+"\t"+String.join(";",paths));
  }
 }
}
