import java.io.*;
import java.util.*;
import java.nio.charset.StandardCharsets;
import htsjdk.samtools.*;
import org.broadinstitute.hellbender.utils.read.*;
import org.broadinstitute.hellbender.utils.clipping.ReadClipper;
/** Original clipping methods, applied to independent BAM decoding at verified region windows. */
public final class ActivityAttachmentProbe {
 public static void main(String[] a) throws Exception {
  int left=Integer.parseInt(a[1]),right=Integer.parseInt(a[2]),trimLeft=Integer.parseInt(a[3]),trimRight=Integer.parseInt(a[4]);
  try(SamReader in=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT).open(new File(a[0]))) {
   List<GATKRead> attached=new ArrayList<>();
   for(SAMRecord record:in) {
    if(record.getReadUnmappedFlag()||record.isSecondaryAlignment()||record.getSupplementaryAlignmentFlag()||record.getReadFailsVendorQualityCheckFlag()||record.getDuplicateReadFlag())continue;
    if(record.getAlignmentStart()>right||record.getAlignmentEnd()<left)continue;
    GATKRead r=ReadClipper.hardClipToRegion(new SAMRecordToGATKReadAdapter(record),left,right);
    if(!r.isEmpty())attached.add(r);
   }
   attached.sort(new ReadCoordinateComparator(in.getFileHeader()));
   for(GATKRead r:attached)System.out.println("ATTACH\t"+r.getName()+"\t"+r.getStart()+"\t"+r.getCigar()+"\t"+new String(r.getBases(),StandardCharsets.US_ASCII));
   List<GATKRead> trimmed=new ArrayList<>();
   for(GATKRead r:attached) {GATKRead t=ReadClipper.hardClipToRegion(r,trimLeft,trimRight);if(!t.isEmpty())trimmed.add(t);}
   trimmed.sort(new ReadCoordinateComparator(in.getFileHeader()));
   for(GATKRead r:trimmed)System.out.println("TRIM\t"+r.getName()+"\t"+r.getStart()+"\t"+r.getCigar()+"\t"+new String(r.getBases(),StandardCharsets.US_ASCII));
  }
 }
}
