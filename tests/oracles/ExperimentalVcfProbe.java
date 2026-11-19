package org.broadinstitute.hellbender.utils.variant;
import java.io.File;
import java.util.*;
import htsjdk.variant.vcf.*;
import htsjdk.variant.variantcontext.*;
/** Decode experimental files with original bundled HTSJDK; do not parse VCF manually. */
public final class ExperimentalVcfProbe {
 public static void main(String[] args)throws Exception {
  try(VCFFileReader reader=new VCFFileReader(new File(args[0]),false)) {
   VCFHeader h=reader.getFileHeader();
   if(h.getNGenotypeSamples()!=1 || h.getFormatHeaderLines().size()!=2 || h.getFormatHeaderLine("GT")==null || h.getFormatHeaderLine("PL")==null || h.getOtherHeaderLine("gatk_rust_scope")==null)throw new IllegalStateException("unexpected headers");
   int count=0;
   for(VariantContext v:reader){
    if(v.hasLog10PError() || v.filtersWereApplied() || !v.getAttributes().isEmpty() || v.hasID() || v.getNAlleles()!=2)throw new IllegalStateException("invented annotations");
    Genotype g=v.getGenotype(0);if(g.hasGQ() || g.hasDP() || g.hasAD() || !g.getExtendedAttributes().isEmpty() || g.isPhased() || g.getPloidy()!=2)throw new IllegalStateException("invented genotype annotations");
    StringJoiner gt=new StringJoiner("/");for(Allele a:g.getAlleles())gt.add(a.isNoCall()?".":Integer.toString(v.getAlleleIndex(a)));
    StringJoiner pl=new StringJoiner(",");for(int p:g.getPL())pl.add(Integer.toString(p));
    System.out.println(v.getContig()+"\t"+v.getStart()+"\t"+v.getEnd()+"\t"+v.getReference().getDisplayString()+"\t"+v.getAlternateAllele(0).getDisplayString()+"\t"+g.getSampleName()+"\t"+gt+"\t"+pl+"\t"+h.getSequenceDictionary().getSequence(v.getContig()).getSequenceLength());count++;
   }
   if(count!=1)throw new IllegalStateException("one site required");
  }
 }
}
