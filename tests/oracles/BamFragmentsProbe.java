package org.broadinstitute.hellbender.utils.fragments;
import java.io.*;import java.util.*;
import htsjdk.samtools.*;
import org.broadinstitute.hellbender.utils.read.*;
public final class BamFragmentsProbe {
 public static void main(String[] args)throws Exception {
  int start=Integer.parseInt(args[2]),end=Integer.parseInt(args[3]);Map<String,List<GATKRead>> groups=new TreeMap<>();
  try(SamReader reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(new File(args[0]))) {
   for(SAMRecord r:reader){if(r.getReadUnmappedFlag()||r.isSecondaryAlignment()||r.getSupplementaryAlignmentFlag()||r.getDuplicateReadFlag()||r.getReadFailsVendorQualityCheckFlag())continue;
    if(!r.getReferenceName().equals(args[1])||r.getAlignmentStart()>end||r.getAlignmentEnd()<start)continue;
    groups.computeIfAbsent(args.length==5?"raw":r.getStringAttribute("RG"),k->new ArrayList<>()).add(new SAMRecordToGATKReadAdapter(r));
   }
  }
  List<String> out=new ArrayList<>();
  for(List<GATKRead> reads:groups.values()){
   FragmentCollection<GATKRead> f=FragmentCollection.create(reads);
   for(var p:f.getOverlappingPairs()){var a=p.getLeft();var b=p.getRight();out.add("P\t"+a.getReadGroup()+"\t"+a.getName()+"\t"+a.getStart()+"\t"+b.getStart());}
   for(var r:f.getSingletonReads())out.add("S\t"+r.getReadGroup()+"\t"+r.getName()+"\t"+(r.isFirstOfPair()?1:2)+"\t"+r.getStart());
  }
  Collections.sort(out);for(String s:out)System.out.println(s);
 }
}
