import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import htsjdk.samtools.*;
import htsjdk.variant.variantcontext.Allele;
import org.broadinstitute.hellbender.engine.*;
import org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyRegionTrimmer;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.reference.ReferenceBases;
/** Thin original-method adapter: no repeat or trimming arithmetic implemented here. */
public final class CoreBoundaryWindowProbe {
 public static void main(String[] args) throws Exception {
  BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
  for(String line;(line=in.readLine())!=null;) {
   String[] f=line.split("\t"); byte[] genome=f[0].getBytes(StandardCharsets.US_ASCII);
   SAMSequenceDictionary dict=new SAMSequenceDictionary(List.of(new SAMSequenceRecord("chr1",genome.length)));
   SAMFileHeader header=new SAMFileHeader(dict);
   SimpleInterval all=new SimpleInterval("chr1",1,genome.length);
   SimpleInterval core=new SimpleInterval("chr1",Integer.parseInt(f[1]),Integer.parseInt(f[2]));
   SimpleInterval padded=new SimpleInterval("chr1",Integer.parseInt(f[3]),Integer.parseInt(f[4]));
   SortedSet<Event> events=new TreeSet<>(Comparator.comparingInt(Event::getStart).thenComparing(e->e.altAllele().getDisplayString()));
   for(String item:f[5].split(";")) {String[] e=item.split(",");events.add(new Event("chr1",Integer.parseInt(e[0]),Allele.create(e[1],true),Allele.create(e[2],false)));}
   try(ReferenceMemorySource source=new ReferenceMemorySource(new ReferenceBases(genome,all),dict)) {
    var result=new AssemblyRegionTrimmer(new AssemblyRegionArgumentCollection(),dict).trim(
     new AssemblyRegion(core,padded,true,header),events,new ReferenceContext(source,all));
    if (!result.isVariationPresent()) { System.out.println("NO_VARIATION"); continue; }
    SimpleInterval span=result.getVariantRegion().getPaddedSpan();
    System.out.println(result.getVariantRegion().getSpan().getStart()+"\t"+result.getVariantRegion().getSpan().getEnd()+"\t"+span.getStart()+"\t"+span.getEnd());
   }
  }
 }
}
