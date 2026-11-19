package org.broadinstitute.hellbender.utils.pairhmm;
import java.io.*;
import java.util.*;
import java.lang.reflect.Method;
import htsjdk.samtools.*;
import htsjdk.samtools.reference.*;
import org.broadinstitute.hellbender.utils.read.*;
import org.broadinstitute.hellbender.utils.fragments.*;
import org.broadinstitute.hellbender.utils.clipping.ReadClipper;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PairHMMLikelihoodCalculationEngine;
/** Independent HTSJDK BAM/FASTA decode and original ReadUtils/default quality capping. */
public final class PairedVcfInputProbe {
 static String q(byte[] v){StringJoiner j=new StringJoiner(",");for(byte x:v)j.add(Integer.toString(x&255));return j.toString();}
 public static void main(String[] args)throws Exception {
  String contig=args[2];int start=Integer.parseInt(args[3]),end=Integer.parseInt(args[4]);
  Method cap=PairHMMLikelihoodCalculationEngine.class.getDeclaredMethod("capMinimumReadQualities",GATKRead.class,byte[].class,byte[].class,byte[].class,byte.class,boolean.class);cap.setAccessible(true);
  try(SamReader reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT).open(new File(args[0]));ReferenceSequenceFile ref=ReferenceSequenceFileFactory.getReferenceSequenceFile(new File(args[1]))) {
   String bases=new String(ref.getSubsequenceAt(contig,start,end).getBases(),java.nio.charset.StandardCharsets.US_ASCII).toUpperCase(Locale.ROOT);
   String sample=reader.getFileHeader().getReadGroups().get(0).getSample();int length=reader.getFileHeader().getSequenceDictionary().getSequence(contig).getSequenceLength();
   List<String> segments=new ArrayList<>(),rows=new ArrayList<>();
   List<GATKRead> retained=new ArrayList<>();Map<String,List<GATKRead>> groups=new LinkedHashMap<>();
   for(SAMRecord rec:reader){
    if(rec.getReadUnmappedFlag() || rec.isSecondaryAlignment() || rec.getSupplementaryAlignmentFlag() || rec.getReadFailsVendorQualityCheckFlag() || rec.getDuplicateReadFlag() || !rec.getReferenceName().equals(contig) || rec.getAlignmentEnd()<start || rec.getAlignmentStart()>end || rec.getMappingQuality()<20 || rec.getMappingQuality()==255)continue;
    if(!rec.getReadPairedFlag() || (args.length==6 && (rec.getAlignmentStart()!=start || rec.getAlignmentEnd()!=end)))throw new IllegalArgumentException("outside paired adapter domain");
    GATKRead read=new SAMRecordToGATKReadAdapter(rec);
    if(args.length==7) {
     read=ReadClipper.hardClipLowQualEnds(ReadClipper.hardClipSoftClippedBases(read),(byte)17);
     GATKRead adapter=ReadClipper.hardClipAdaptorSequence(read);
     if(adapter.getStart()!=read.getStart() || !adapter.getCigar().equals(read.getCigar()) || !Arrays.equals(adapter.getBases(),read.getBases()))throw new IllegalArgumentException("adapter trimming outside scope");
     read=ReadClipper.hardClipToRegion(adapter,start,end);
    }
    retained.add(read);
   }
   if(args.length==7)retained.sort(new ReadCoordinateComparator(reader.getFileHeader()));
   for(GATKRead read:retained)groups.computeIfAbsent(read.getReadGroup(),x->new ArrayList<>()).add(read);
   for(List<GATKRead> list:groups.values()) {
    FragmentCollection<GATKRead> fragments=FragmentCollection.create(list);
    if(!fragments.getSingletonReads().isEmpty())throw new IllegalArgumentException("complete selected pairs required");
    for(var pair:fragments.getOverlappingPairs())FragmentUtils.adjustQualsOfOverlappingPairedFragments(pair,true,OptionalInt.empty(),OptionalInt.empty());
   }
   for(GATKRead read:retained){
    byte[] b=read.getBaseQualities(),i=ReadUtils.getBaseInsertionQualities(read),d=ReadUtils.getBaseDeletionQualities(read),g=new byte[b.length];Arrays.fill(g,(byte)10);
    cap.invoke(null,read,b,i,d,(byte)18,false);
    String seq=new String(read.getBases(),java.nio.charset.StandardCharsets.US_ASCII);segments.add(seq);rows.add(seq+"\t"+q(b)+"\t"+q(i)+"\t"+q(d)+"\t"+q(g));
   }
   System.out.println(sample+"\t"+length);
   System.out.println(contig+"\t"+start+"\t"+args[5]+"\t"+bases+"\t"+String.join(",",segments)+"\t0");
   for(String row:rows)System.out.println(row);
  }
 }
}
