package org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading;
import java.io.*;
import java.util.*;
import htsjdk.samtools.*;
import org.broadinstitute.hellbender.utils.read.*;
import org.broadinstitute.hellbender.utils.clipping.ReadClipper;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerArgumentCollection;
// Independently authored adapter; invokes pinned original methods without reimplementing them.
public final class LowQualityStagesProbe {
 public static void main(String[] args) throws Exception {
  System.out.println("DEFAULT_MIN_BQ\t"+new HaplotypeCallerArgumentCollection().minBaseQualityScore);
  BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
  for(String line;(line=in.readLine())!=null;){
   String[] f=line.split("\t");String ref=f[1],seq=f[2];byte[] q=new byte[seq.length()];String[] qs=f[3].split(",");for(int i=0;i<q.length;i++)q[i]=(byte)Integer.parseInt(qs[i]);
   SAMFileHeader header=new SAMFileHeader();header.addSequence(new SAMSequenceRecord("chr1",1000));SAMReadGroupRecord rg=new SAMReadGroupRecord("r");rg.setSample("synthetic");header.addReadGroup(rg);
   SAMRecord rec=new SAMRecord(header);rec.setReadName("read");rec.setReferenceName("chr1");rec.setAlignmentStart(11);rec.setCigarString(seq.length()+"M");rec.setReadString(seq);rec.setBaseQualities(q);rec.setMappingQuality(60);rec.setAttribute("RG","r");
   GATKRead read=new SAMRecordToGATKReadAdapter(rec);GATKRead clipped=ReadClipper.hardClipLowQualEnds(read,(byte)9);
   ReadThreadingGraph g=new ReadThreadingGraph(15,false,(byte)10,1,1);g.setThreadingStartOnlyAtExistingVertex(true);g.addSequence("ref",ref.getBytes(),true);g.addRead(read,header);
   List<AbstractReadThreadingGraph.SequenceForKmers> pending=new ArrayList<>();for(var list:g.pending.values())for(var s:list)if(!s.isRef)pending.add(s);
   StringJoiner spans=new StringJoiner(",");for(var s:pending)spans.add(s.start+":"+s.stop);
   g.buildGraphIfNecessary();StringJoiner starts=new StringJoiner(",");for(var s:pending)starts.add(Integer.toString(g.findStart(s)));
   System.out.println(f[0]+"\t"+clipped.getStart()+"\t"+clipped.getCigar()+"\t"+clipped.getLength()+"\t"+spans+"\t"+starts+"\t"+g.vertexSet().size()+"\t"+g.edgeSet().size());
  }
 }
}
