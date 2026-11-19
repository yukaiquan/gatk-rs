package org.broadinstitute.hellbender.utils.pairhmm;
import java.io.*;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import htsjdk.samtools.SAMRecord;
import org.broadinstitute.hellbender.utils.read.*;
import org.broadinstitute.hellbender.utils.clipping.ReadClipper;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PairHMMLikelihoodCalculationEngine;
// Test adapter delegates clipping, quality capping and likelihoods to the pinned JAR.
public final class ReadClippingProbe {
    static int regionStart=0,regionEnd=0;
    static String evaluate(String[] f,boolean reverse,Method cap) throws Exception {
        SAMRecord rec=new SAMRecord(null);rec.setReferenceName("chr1");rec.setAlignmentStart(Integer.parseInt(f[1]));rec.setCigarString(f[0]);rec.setReadBases(f[2].getBytes(StandardCharsets.US_ASCII));rec.setBaseQualities(CallerQualityProbe.qualities(f[3]));rec.setMappingQuality(Integer.parseInt(f[6]));rec.setReadNegativeStrandFlag(reverse);
        GATKRead read=new SAMRecordToGATKReadAdapter(rec);ReadUtils.setInsertionBaseQualities(read,CallerQualityProbe.qualities(f[4]));ReadUtils.setDeletionBaseQualities(read,CallerQualityProbe.qualities(f[5]));
        GATKRead clipped=regionStart==0 ? ReadClipper.hardClipSoftClippedBases(read) : ReadClipper.hardClipToRegion(read,regionStart,regionEnd);
        byte[] r=clipped.getBases(),b=clipped.getBaseQualities(),i=ReadUtils.getBaseInsertionQualities(clipped),d=ReadUtils.getBaseDeletionQualities(clipped);
        String before=clipped.getStart()+"\t"+clipped.getCigar()+"\t"+new String(r,StandardCharsets.US_ASCII)+"\t"+CallerQualityProbe.format(b)+"\t"+CallerQualityProbe.format(i)+"\t"+CallerQualityProbe.format(d)+"\t";
        cap.invoke(null,clipped,b,i,d,(byte)18,false);
        byte[] h=f[7].getBytes(StandardCharsets.US_ASCII),g=new byte[r.length];java.util.Arrays.fill(g,(byte)10);
        try(Log10PairHMM hmm=new Log10PairHMM(true)) {
            hmm.initialize(r.length,h.length);double p=hmm.computeReadLikelihoodGivenHaplotypeLog10(h,r,b,i,d,g,true,null);
            return before+CallerQualityProbe.format(b)+"\t"+CallerQualityProbe.format(i)+"\t"+CallerQualityProbe.format(d)+"\t"+p;
        }
    }
    public static void main(String[] args)throws Exception {
        if(args.length==2){regionStart=Integer.parseInt(args[0]);regionEnd=Integer.parseInt(args[1]);}
        Method cap=PairHMMLikelihoodCalculationEngine.class.getDeclaredMethod("capMinimumReadQualities",GATKRead.class,byte[].class,byte[].class,byte[].class,byte.class,boolean.class);cap.setAccessible(true);
        BufferedReader in=new BufferedReader(new InputStreamReader(System.in,StandardCharsets.US_ASCII));
        for(String line;(line=in.readLine())!=null;) {
            String[] f=line.split("\t",-1);String forward=evaluate(f,false,cap),reverse=evaluate(f,true,cap);
            if(!forward.equals(reverse))throw new IllegalStateException("unexpected strand difference");System.out.println(forward);
        }
    }
}
