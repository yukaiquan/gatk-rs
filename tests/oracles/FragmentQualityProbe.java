package org.broadinstitute.hellbender.utils.fragments;
import java.io.*;
import java.util.*;
import htsjdk.samtools.SAMRecord;
import org.apache.commons.lang3.tuple.Pair;
import org.broadinstitute.hellbender.utils.read.*;
public final class FragmentQualityProbe {
 static byte[] q(String s){String[] f=s.split(",");byte[] a=new byte[f.length];for(int i=0;i<a.length;i++)a[i]=Byte.parseByte(f[i]);return a;}
 static String fmt(byte[] a){StringJoiner j=new StringJoiner(",");for(byte v:a)j.add(Byte.toString(v));return j.toString();}
 static GATKRead read(String[] f,int o,boolean reverse){SAMRecord r=new SAMRecord(null);r.setReadName(f[o]);r.setReferenceName(f[o+1]);r.setAlignmentStart(Integer.parseInt(f[o+2]));r.setCigarString(f[o+3]);r.setReadString(f[o+4]);r.setBaseQualities(q(f[o+5]));r.setReadPairedFlag(true);r.setFirstOfPairFlag(o==0);r.setSecondOfPairFlag(o!=0);r.setReadNegativeStrandFlag(reverse);GATKRead g=new SAMRecordToGATKReadAdapter(r);ReadUtils.setInsertionBaseQualities(g,q(f[o+6]));ReadUtils.setDeletionBaseQualities(g,q(f[o+7]));return g;}
 static OptionalInt cap(String s){return s.equals(".")?OptionalInt.empty():OptionalInt.of(Integer.parseInt(s));}
 static String evaluate(String[] f,boolean reverse){GATKRead a=read(f,0,reverse),b=read(f,8,!reverse);FragmentUtils.adjustQualsOfOverlappingPairedFragments(Pair.of(a,b),Boolean.parseBoolean(f[16]),cap(f[17]),cap(f[18]));return String.join("\t",fmt(a.getBaseQualities()),fmt(ReadUtils.getBaseInsertionQualities(a)),fmt(ReadUtils.getBaseDeletionQualities(a)),fmt(b.getBaseQualities()),fmt(ReadUtils.getBaseInsertionQualities(b)),fmt(ReadUtils.getBaseDeletionQualities(b)));}
 public static void main(String[] args)throws Exception{BufferedReader in=new BufferedReader(new InputStreamReader(System.in));for(String l;(l=in.readLine())!=null;){String[] f=l.split("\t");String a=evaluate(f,false);if(!a.equals(evaluate(f,true)))throw new IllegalStateException("strand discrepancy");System.out.println(a);}}
}
