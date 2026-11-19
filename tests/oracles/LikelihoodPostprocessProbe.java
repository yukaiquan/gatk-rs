package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;
import java.io.*;
import java.util.*;
import htsjdk.samtools.*;
import org.broadinstitute.hellbender.utils.genotyper.*;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.*;
public final class LikelihoodPostprocessProbe {
 static double number(String s){return s.equals("-inf")?Double.NEGATIVE_INFINITY:Double.parseDouble(s);}
 static String matrix(AlleleLikelihoods<GATKRead,Haplotype> x,int count){
  List<String> rows=new ArrayList<>();for(int a=0;a<count;a++){StringJoiner row=new StringJoiner(",");for(int j=0;j<x.sampleEvidence(0).size();j++)row.add(Double.toString(x.sampleMatrix(0).get(a,j)));rows.add(x.sampleEvidence(0).isEmpty()?".":row.toString());}return String.join(";",rows);
 }
 static final ReadLikelihoodCalculationEngine ENGINE=new ReadLikelihoodCalculationEngine(){
  public AlleleLikelihoods<GATKRead,Haplotype> computeReadLikelihoods(List<Haplotype> h,SAMFileHeader header,SampleList s,Map<String,List<GATKRead>> r,boolean f){throw new UnsupportedOperationException("adapter uses original default filter only");}
  public void close(){}
 };
 public static void main(String[] args)throws Exception {
  BufferedReader in=new BufferedReader(new InputStreamReader(System.in));
  for(String line;(line=in.readLine())!=null;){
   String[] f=line.split("\t",-1);int ref=Integer.parseInt(f[0]);String[] rows=f[5].split(";",-1);List<Haplotype> haps=new ArrayList<>();
   for(int i=0;i<rows.length;i++){byte[] seq=new byte[6];int code=i;for(int j=0;j<6;j++){seq[j]=(byte)"ACGT".charAt(code%4);code/=4;}haps.add(new Haplotype(seq,i==ref));}
   List<GATKRead> reads=new ArrayList<>();
   if(!f[4].equals(".")){String[] lens=f[4].split(",");for(int j=0;j<lens.length;j++){
    int length=Integer.parseInt(lens[j]);SAMRecord rec=new SAMRecord(new SAMFileHeader());rec.setReadName(Integer.toString(j));byte[] bases=new byte[args.length==0?7:length];Arrays.fill(bases,(byte)'A');rec.setReadBases(bases);rec.setBaseQualities(new byte[bases.length]);GATKRead read=new SAMRecordToGATKReadAdapter(rec);
    if(args.length==0)read.setTransientAttribute(PairHMMLikelihoodCalculationEngine.HMM_BASE_QUALITIES_TAG,new byte[length]);reads.add(read);
   }}
   AlleleLikelihoods<GATKRead,Haplotype> result=new AlleleLikelihoods<>(new IndexedSampleList("sample"),new IndexedAlleleList<>(haps),Collections.singletonMap("sample",reads));
   for(int a=0;a<rows.length;a++)if(!rows[a].equals(".")){String[] vals=rows[a].split(",");for(int j=0;j<vals.length;j++)result.sampleMatrix(0).set(a,j,number(vals[j]));}
   result.normalizeLikelihoods(number(f[1]),Boolean.parseBoolean(f[2]));String normalized=matrix(result,haps.size());
   ENGINE.filterPoorlyModeledEvidence(result,false,Double.parseDouble(f[3]),1.0);
   List<String> keep=new ArrayList<>(),drop=new ArrayList<>();Set<String> retained=new HashSet<>();for(GATKRead r:result.sampleEvidence(0)){keep.add(r.getName());retained.add(r.getName());}
   for(int j=0;j<reads.size();j++)if(!retained.contains(Integer.toString(j)))drop.add(Integer.toString(j));
   System.out.println((keep.isEmpty()?".":String.join(",",keep))+"\t"+(drop.isEmpty()?".":String.join(",",drop))+"\t"+normalized+"\t"+matrix(result,haps.size()));
  }
 }
}
