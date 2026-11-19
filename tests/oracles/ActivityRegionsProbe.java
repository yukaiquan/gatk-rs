package org.broadinstitute.hellbender.utils.activityprofile;
import java.io.*;
import htsjdk.samtools.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
// Test adapter delegates smoothing, forced partitioning and padding to original GATK.
public final class ActivityRegionsProbe {
    public static void main(String[] args)throws Exception {
        BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
        for(String line;(line=in.readLine())!=null;) {
            String[] f=line.split("\t",-1);int start=Integer.parseInt(f[0]),length=Integer.parseInt(f[1]);
            SAMFileHeader header=new SAMFileHeader();header.addSequence(new SAMSequenceRecord("chr1",length));
            BandPassActivityProfile p=new BandPassActivityProfile(0,Double.parseDouble(f[5]),Integer.parseInt(f[2]),Double.parseDouble(f[3]),Boolean.parseBoolean(f[4]),header);
            String[] probs=f[9].split(",",-1);for(int i=0;i<probs.length;i++)p.add(new ActivityProfileState(new SimpleInterval("chr1",start+i,start+i),Double.parseDouble(probs[i])));
            StringBuilder out=new StringBuilder();
            for(AssemblyRegion r:p.popReadyAssemblyRegions(Integer.parseInt(f[8]),Integer.parseInt(f[6]),Integer.parseInt(f[7]),true)) {
                if(out.length()>0)out.append(';');out.append(r.getStart()).append(',').append(r.getEnd()).append(',').append(r.getPaddedSpan().getStart()).append(',').append(r.getPaddedSpan().getEnd()).append(',').append(r.isActive()?1:0);
            }
            if(!p.isEmpty())throw new IllegalStateException("forced flush left states");System.out.println(out);
        }
    }
}
