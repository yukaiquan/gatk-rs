import java.io.File;
import htsjdk.variant.vcf.*;
import htsjdk.variant.variantcontext.*;
import htsjdk.variant.variantcontext.writer.IntGenotypeFieldAccessors;
public class GqEncodingProbe {
 public static void main(String[] args) {
  try(var r=new VCFFileReader(new File(args[0]),false)) {
   for(var vc:r) if(vc.getAlternateAlleles().size()==2) {
    for(int requested:new int[]{99,100,465}) {
     var g=new GenotypeBuilder(vc.getGenotype(0)).GQ(requested).make();
     var changed=new VariantContextBuilder(vc).genotypes(g).make();
     var row=new VCFEncoder(r.getFileHeader(),false,false).encode(changed).split("\t");
     var keys=row[8].split(":");var values=row[9].split(":");String encoded="";
     for(int i=0;i<keys.length;i++)if(keys[i].equals("GQ"))encoded=values[i];
     System.out.println(requested+"\t"+g.getGQ()+"\t"+new IntGenotypeFieldAccessors.GQAccessor().getValue(g)+"\t"+encoded);
    }
   }
  }
 }
}
