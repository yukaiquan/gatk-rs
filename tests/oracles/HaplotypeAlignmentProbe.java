package org.broadinstitute.hellbender.utils.smithwaterman;
import java.io.*;
import java.nio.charset.StandardCharsets;
import htsjdk.samtools.Cigar;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy;
import org.broadinstitute.hellbender.utils.read.CigarUtils;
/** Calls pinned original implementations; no alignment algorithm in this adapter. */
public final class HaplotypeAlignmentProbe {
 public static void main(String[] args) throws Exception {
  BufferedReader in = new BufferedReader(new InputStreamReader(System.in));
  SmithWatermanAligner aligner = SmithWatermanJavaAligner.getInstance();
  for (String line; (line=in.readLine())!=null;) {
   String[] f=line.split("\t",-1);
   byte[] r=f[1].getBytes(StandardCharsets.US_ASCII), a=f[2].getBytes(StandardCharsets.US_ASCII);
   if(f[0].equals("caller")) {
    Cigar c=CigarUtils.calculateCigar(r,a,aligner,SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS,SWOverhangStrategy.SOFTCLIP);
    System.out.println(c==null?"NULL":"0\t"+c.toString());
   } else {
    SmithWatermanAlignment x=aligner.align(r,a,SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS,f[0].equals("indel")?SWOverhangStrategy.INDEL:SWOverhangStrategy.SOFTCLIP);
    System.out.println(x.getAlignmentOffset()+"\t"+x.getCigar());
   }
  }
 }
}
