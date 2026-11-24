import java.io.*;
import java.util.*;
import org.broadinstitute.hellbender.utils.MannWhitneyU;
public class RankSumProbe {
 public static void main(String[] args) throws Exception {
  var reader=new BufferedReader(new InputStreamReader(System.in));
  for(String line;(line=reader.readLine())!=null;) {
   var fields=line.split(";");
   double[] a=Arrays.stream(fields[0].split(",")).mapToDouble(Double::parseDouble).toArray();
   double[] b=Arrays.stream(fields[1].split(",")).mapToDouble(Double::parseDouble).toArray();
   System.out.printf(Locale.ROOT,"%.12f%n",new MannWhitneyU().test(a,b,MannWhitneyU.TestType.FIRST_DOMINATES).getZ());
  }
 }
}
