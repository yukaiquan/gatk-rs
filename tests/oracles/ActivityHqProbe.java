package org.broadinstitute.hellbender.utils.activityprofile;
import java.io.*;
import htsjdk.samtools.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
// Adapter uses original profile construction, kernel selection and state accumulation.
public final class ActivityHqProbe {
    static String values(double[] a){StringBuilder b=new StringBuilder();for(double v:a){if(b.length()>0)b.append(',');b.append(v);}return b.toString();}
    public static void main(String[] args)throws Exception {
        BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
        for(String line;(line=in.readLine())!=null;) {
            String[] f=line.split("\t",-1);int start=Integer.parseInt(f[0]),length=Integer.parseInt(f[1]);double threshold=Double.parseDouble(f[5]);
            SAMFileHeader header=new SAMFileHeader();header.addSequence(new SAMSequenceRecord("chr1",length));
            BandPassActivityProfile p=new BandPassActivityProfile(Integer.parseInt(f[7]),threshold,Integer.parseInt(f[2]),Double.parseDouble(f[3]),Boolean.parseBoolean(f[4]),header);
            String[] probs=f[6].split(",",-1), clips=f[8].split(",",-1);
            for(int i=0;i<probs.length;i++)p.add(clips[i].equals(".") ? new ActivityProfileState(new SimpleInterval("chr1",start+i,start+i),Double.parseDouble(probs[i])) : new ActivityProfileState(new SimpleInterval("chr1",start+i,start+i),Double.parseDouble(probs[i]),ActivityProfileState.Type.HIGH_QUALITY_SOFT_CLIPS,Double.valueOf(clips[i])));
            double[] result=p.getProbabilitiesAsArray();StringBuilder active=new StringBuilder();for(double v:result)active.append(v>threshold?'1':'0');
            String prefix=p.getFilteredSize()+"\t"+values(p.getKernel())+"\t"+values(result)+"\t"+active;
            StringBuilder regions=new StringBuilder();
            for(var r:p.popReadyAssemblyRegions(3,2,5,true)){if(regions.length()>0)regions.append(';');regions.append(r.getStart()).append(',').append(r.getEnd()).append(',').append(r.getPaddedSpan().getStart()).append(',').append(r.getPaddedSpan().getEnd()).append(',').append(r.isActive()?1:0);}
            System.out.println(prefix+"\t"+regions);
        }
    }
}
