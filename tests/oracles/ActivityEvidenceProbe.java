package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import htsjdk.samtools.*;
import htsjdk.samtools.reference.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.pileup.ReadPileup;
import org.broadinstitute.hellbender.utils.read.*;
public final class ActivityEvidenceProbe {
    static String evaluate(SAMFileHeader h,List<GATKRead> reads,List<Integer> offsets,int pos,byte ref,int ploidy,int minq) {
        ReferenceConfidenceModel model=new ReferenceConfidenceModel(new IndexedSampleList("sample"),h,10,0,(byte)30,true,false);
        RefVsAnyResult r=(RefVsAnyResult)model.calcGenotypeLikelihoodsOfRefVsAny(ploidy,new ReadPileup(new SimpleInterval("chr1",pos,pos),reads,offsets),ref,(byte)minq,null,false);
        StringJoiner gl=new StringJoiner(",");for(double x:r.genotypeLikelihoods)gl.add(Double.toString(x));return r.refDepth+"\t"+r.nonRefDepth+"\t"+gl;
    }
    public static void main(String[] args)throws Exception {
        if(args.length==2 || (args.length==3 && args[2].equals("whole"))) {
            try(SamReader bam=SamReaderFactory.makeDefault().open(new File(args[0]));ReferenceSequenceFile fasta=ReferenceSequenceFileFactory.getReferenceSequenceFile(new File(args[1]))) {
                byte[] ref=fasta.getSequence("chr1").getBases();List<GATKRead> all=new ArrayList<>();
                for(SAMRecord rec:bam){if(rec.getReadUnmappedFlag() || rec.getCigar().numCigarElements()!=1 || rec.getCigar().getCigarElement(0).getOperator()!=CigarOperator.M || (rec.getFlags()!=0 && rec.getFlags()!=16))throw new IllegalArgumentException("M-only mapped synthetic fixture required");all.add(new SAMRecordToGATKReadAdapter(rec));}
                for(int pos=1;pos<=(args.length==3?ref.length:80);pos++){List<GATKRead> reads=new ArrayList<>();List<Integer> offsets=new ArrayList<>();for(GATKRead read:all)if(read.getStart()<=pos && read.getEnd()>=pos){reads.add(read);offsets.add(pos-read.getStart());}System.out.println(evaluate(bam.getFileHeader(),reads,offsets,pos,ref[pos-1],2,args.length==3?18:20));}
            }return;
        }
        BufferedReader in=new BufferedReader(new InputStreamReader(System.in));SAMFileHeader h=new SAMFileHeader();h.addSequence(new SAMSequenceRecord("chr1",1000));
        for(String line;(line=in.readLine())!=null;) {
            String[] f=line.split("\t",-1);String bases=f[1].equals(".")?"":f[1];String[] qs=f[2].split(",");List<GATKRead> reads=new ArrayList<>();List<Integer> offsets=new ArrayList<>();
            for(int i=0;i<bases.length();i++){SAMRecord rec=new SAMRecord(h);rec.setReferenceName("chr1");rec.setAlignmentStart(10);rec.setCigarString("1M");rec.setReadBases(new byte[]{(byte)bases.charAt(i)});rec.setBaseQualities(new byte[]{(byte)Integer.parseInt(qs[i])});reads.add(new SAMRecordToGATKReadAdapter(rec));offsets.add(0);}
            System.out.println(evaluate(h,reads,offsets,10,(byte)f[0].charAt(0),Integer.parseInt(f[3]),Integer.parseInt(f[4])));
        }
    }
}
