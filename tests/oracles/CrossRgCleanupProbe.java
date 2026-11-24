package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;
import java.io.*;import java.util.*;
import htsjdk.samtools.*;import htsjdk.variant.variantcontext.GenotypeLikelihoods;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.fragments.FragmentCollection;
import org.broadinstitute.hellbender.utils.pileup.ReadPileup;
import org.broadinstitute.hellbender.utils.read.*;
/** Calls only pinned original methods; never writes a BAM or VCF. */
public final class CrossRgCleanupProbe {
 static String key(GATKRead r){return r.getReadGroup()+":"+r.getName()+":"+(r.isFirstOfPair()?1:2)+":"+r.getStart();}
 static void evidence(String tag,List<GATKRead> all,SAMFileHeader h,String sample,int pos,byte ref){
  List<GATKRead> reads=new ArrayList<>();List<Integer> offsets=new ArrayList<>();Map<Integer,Integer> qs=new TreeMap<>();
  for(GATKRead r:all)if(r.getStart()<=pos && r.getEnd()>=pos){reads.add(r);int o=pos-r.getStart();offsets.add(o);qs.merge((int)r.getBaseQuality(o),1,Integer::sum);}
  ReferenceConfidenceModel model=new ReferenceConfidenceModel(new IndexedSampleList(sample),h,10,0,(byte)30,true,false);
  RefVsAnyResult v=(RefVsAnyResult)model.calcGenotypeLikelihoodsOfRefVsAny(2,new ReadPileup(new SimpleInterval("chr1",pos,pos),reads,offsets),ref,(byte)10,null,false);
  System.out.println(tag+"\t"+qs+"\t"+Arrays.toString(GenotypeLikelihoods.fromLog10Likelihoods(v.genotypeLikelihoods).getAsPLs()));
 }
 public static void main(String[] a)throws Exception{
  try(SamReader reader=SamReaderFactory.makeDefault().open(new File(a[0]))){SAMFileHeader h=reader.getFileHeader();String sample=h.getReadGroups().get(0).getSample();List<GATKRead> reads=new ArrayList<>();for(SAMRecord r:reader)reads.add(new SAMRecordToGATKReadAdapter(r));reads.sort(new ReadCoordinateComparator(h));
   for(var pair:FragmentCollection.create(reads).getOverlappingPairs())System.out.println("PAIR\t"+key(pair.getLeft())+"\t"+key(pair.getRight()));
   int pos=Integer.parseInt(a[1]);byte ref=(byte)a[2].charAt(0);evidence("BEFORE",reads,h,sample,pos,ref);
   AssemblyBasedCallerUtils.cleanOverlappingReadPairs(reads,new IndexedSampleList(sample),h,true,OptionalInt.empty(),OptionalInt.empty());evidence("AFTER",reads,h,sample,pos,ref);
  }
 }
}
