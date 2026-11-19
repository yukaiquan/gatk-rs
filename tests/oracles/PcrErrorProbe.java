package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;
import java.io.*;
import java.util.*;
import org.broadinstitute.hellbender.utils.pairhmm.PairHMM;
import org.broadinstitute.gatk.nativebindings.pairhmm.PairHMMNativeArguments;
/** Thin invocation of original repeat finder and PCR modifier, without reimplementation. */
public final class PcrErrorProbe {
 static byte[] q(String s){String[] f=s.split(",");byte[] q=new byte[f.length];for(int i=0;i<f.length;i++)q[i]=(byte)Integer.parseInt(f[i]);return q;}
 static String values(byte[] q){StringJoiner j=new StringJoiner(",");for(byte b:q)j.add(Integer.toString(b&255));return j.toString();}
 public static void main(String[] args)throws Exception {
  Map<String,PairHMMLikelihoodCalculationEngine> engines=new HashMap<>();
  for(var model:PairHMMLikelihoodCalculationEngine.PCRErrorModel.values())engines.put(model.name(),new PairHMMLikelihoodCalculationEngine((byte)10,null,new PairHMMNativeArguments(),PairHMM.Implementation.EXACT,-4.5,model));
  BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
  for(String line;(line=in.readLine())!=null;){
   String[] f=line.split("\t",-1);byte[] read=f[1].getBytes(java.nio.charset.StandardCharsets.US_ASCII),i=q(f[2]),d=q(f[3]);
   engines.get(f[0]).applyPCRErrorModel(read,i,d);StringJoiner units=new StringJoiner(",");
   for(int p=0;p<read.length;p++){var r=ReadLikelihoodCalculationEngine.findTandemRepeatUnits(read,p);units.add(new String(r.getLeft(),java.nio.charset.StandardCharsets.US_ASCII)+":"+r.getRight());}
   System.out.println(units+"\t"+values(i)+"\t"+values(d));
  }
  for(var engine:engines.values())engine.close();
 }
}
