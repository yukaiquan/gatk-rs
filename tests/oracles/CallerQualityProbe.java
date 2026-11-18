package org.broadinstitute.hellbender.utils.pairhmm;
import java.io.*;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import htsjdk.samtools.SAMRecord;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PairHMMLikelihoodCalculationEngine;
// Independent adapter: reflection invokes the original private capping implementation.
public final class CallerQualityProbe {
    static byte[] qualities(String s) {
        String[] a=s.split(",",-1); byte[] q=new byte[a.length];
        for(int i=0;i<a.length;i++) q[i]=(byte)Integer.parseInt(a[i]);
        return q;
    }
    static String format(byte[] a) {
        StringBuilder b=new StringBuilder();for(byte x:a){if(b.length()>0)b.append(',');b.append(x&255);}return b.toString();
    }
    public static void main(String[] args) throws Exception {
        Method cap=PairHMMLikelihoodCalculationEngine.class.getDeclaredMethod("capMinimumReadQualities",GATKRead.class,byte[].class,byte[].class,byte[].class,byte.class,boolean.class);
        cap.setAccessible(true);
        BufferedReader in=new BufferedReader(new InputStreamReader(System.in,StandardCharsets.US_ASCII));
        for(String line;(line=in.readLine())!=null;) {
            String[] f=line.split("\t",-1);byte[] h=f[0].getBytes(StandardCharsets.US_ASCII),r=f[1].getBytes(StandardCharsets.US_ASCII);
            byte[] b=qualities(f[2]),i=qualities(f[3]),d=qualities(f[4]),g=new byte[r.length];java.util.Arrays.fill(g,(byte)Integer.parseInt(f[8]));
            SAMRecord rec=new SAMRecord(null);rec.setReadBases(r);rec.setBaseQualities(b.clone());rec.setMappingQuality(Integer.parseInt(f[5]));
            cap.invoke(null,new SAMRecordToGATKReadAdapter(rec),b,i,d,(byte)Integer.parseInt(f[6]),!Boolean.parseBoolean(f[7]));
            try(Log10PairHMM hmm=new Log10PairHMM(true)) {
                hmm.initialize(r.length,h.length);
                double p=hmm.computeReadLikelihoodGivenHaplotypeLog10(h,r,b,i,d,g,true,null);
                System.out.println(format(b)+"\t"+format(i)+"\t"+format(d)+"\t"+format(g)+"\t"+p);
            }
        }
    }
}
