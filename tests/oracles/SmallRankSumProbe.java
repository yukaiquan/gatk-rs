import java.util.*;
import org.broadinstitute.hellbender.utils.MannWhitneyU;
public class SmallRankSumProbe {
 public static void main(String[] args) {
  double[][][] cases={{{0,0,0,0,0,0,0,0,0},{1,1,1,1,1,1,1,1,1}},{{1,2},{3,4}},{{1,3},{2,4}},{{1,1},{1,2}},{{40,40},{40,40}},{{3,4},{1,2}},{{},{1,2}},{{1},{1}},{{1},{2,3,4}},{{1,2,3},{2,2}},{{1,1,2,3,5,8,13,21,34},{2,3,5,7,11,13,17,19,23}}};
  for(var c:cases) {var r=new MannWhitneyU().test(c[0],c[1],MannWhitneyU.TestType.FIRST_DOMINATES);System.out.println(Arrays.toString(c[0])+";"+Arrays.toString(c[1])+";"+r.getU()+";"+r.getP()+";"+r.getZ());}
 }
}
