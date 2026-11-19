package org.broadinstitute.hellbender.utils.haplotype;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.StringJoiner;
import htsjdk.samtools.Cigar;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.read.CigarUtils;
import org.broadinstitute.hellbender.utils.smithwaterman.*;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy;
/** Thin adapter to original alignment and EventMap; no event algorithm duplicated. */
public final class CandidateEventsProbe {
 public static void main(String[] args)throws Exception {
  BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
  for(String line;(line=in.readLine())!=null;){
   String[] f=line.split("\t",-1);int start=Integer.parseInt(f[1]);byte[] r=f[2].getBytes(StandardCharsets.US_ASCII),a=f[3].getBytes(StandardCharsets.US_ASCII);
   Cigar c=CigarUtils.calculateCigar(r,a,SmithWatermanJavaAligner.getInstance(),SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS,SWOverhangStrategy.SOFTCLIP);
   if(c==null){System.out.println("NULL");continue;}
   Haplotype h=new Haplotype(a);h.setCigar(c);h.setAlignmentStartHapwrtRef(0);
   EventMap events=EventMap.fromHaplotype(h,r,new SimpleInterval(f[0],start,start+r.length-1),0);
   StringJoiner out=new StringJoiner(";");for(Event e:events.values())out.add(e.getContig()+","+e.getStart()+","+e.getEnd()+","+e.refAllele().getDisplayString()+","+e.altAllele().getDisplayString());
   System.out.println(events.isEmpty()?".":out.toString());
  }
 }
}
