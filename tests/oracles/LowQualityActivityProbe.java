package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;
import java.io.*;
import java.util.*;
import htsjdk.samtools.*;
import htsjdk.samtools.reference.*;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.read.*;
import org.broadinstitute.hellbender.utils.pileup.*;
import org.broadinstitute.hellbender.utils.locusiterator.AlignmentStateMachine;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.tools.walkers.genotyper.*;
/** Original CIGAR state machine, reference-vs-any model and activity posterior. */
public final class LowQualityActivityProbe {
 public static void main(String[] args)throws Exception {
  try(SamReader bam=SamReaderFactory.makeDefault().open(new File(args[0]));ReferenceSequenceFile fa=ReferenceSequenceFileFactory.getReferenceSequenceFile(new File(args[1]))) {
   byte[] ref=fa.getSequence("chr1").getBases();List<List<PileupElement>> pile=new ArrayList<>();for(int i=0;i<ref.length;i++)pile.add(new ArrayList<>());
   for(SAMRecord r:bam) {
    if(r.getReadUnmappedFlag()||r.isSecondaryAlignment()||r.getSupplementaryAlignmentFlag()||r.getReadFailsVendorQualityCheckFlag()||r.getDuplicateReadFlag())continue;
    AlignmentStateMachine machine=new AlignmentStateMachine(new SAMRecordToGATKReadAdapter(r));
    while(machine.stepForwardOnGenome()!=null)pile.get(machine.getGenomePosition()-1).add(machine.makePileupElement());
   }
   ReferenceConfidenceModel model=new ReferenceConfidenceModel(new IndexedSampleList("sample_A"),bam.getFileHeader(),10,0,new HaplotypeCallerArgumentCollection().refModelDelQual,true,false);
   MinimalGenotypingEngine engine=new MinimalGenotypingEngine(new StandardCallerArgumentCollection(),new IndexedSampleList("sample_A"));
   for(int i=0;i<ref.length;i++) {
    RefVsAnyResult result=(RefVsAnyResult)model.calcGenotypeLikelihoodsOfRefVsAny(2,new ReadPileup(new SimpleInterval("chr1",i+1,i+1),pile.get(i)),ref[i],Byte.parseByte(args[2]),null,false);
    double probability=engine.calculateSingleSampleRefVsAnyActiveStateProfileValue(new GenotypeBuilder("sample_A").PL(result.genotypeLikelihoods).make().getLikelihoods().getAsVector());
    System.out.println((i+1)+"\t"+probability);
   }
  }
 }
}
