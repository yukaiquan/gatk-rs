import java.util.*;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.tools.walkers.genotyper.AlleleSubsettingUtils;

public class StarProbe {
    public static void main(String[] args) {
        var ref = Allele.create("A", true);
        var alt = Allele.create("C");
        var star = Allele.SPAN_DEL;
        var nonRef = Allele.NON_REF_ALLELE;
        var source = List.of(ref, star, star, nonRef);
        var target = List.of(ref, alt, star, nonRef);
        int[][] sizes = {{2, 10, 2, 5}, {4, 35, 4, 14}, {6, 84, 6, 27}};
        int[] originalAD = {30, 20, 2, 0};
        for (int[] spec : sizes) {
            int p = spec[0];
            for (String profile : List.of("second_wins", "first_wins", "tie", "ad_only", "max_sentinel")) {
                var builder = new GenotypeBuilder("artificial", Collections.nCopies(p, Allele.NO_CALL)).AD(originalAD);
                if (!profile.equals("ad_only")) {
                    int[] pl = new int[spec[1]];
                    Arrays.fill(pl, 70);
                    pl[spec[2]] = switch (profile) {
                        case "second_wins" -> 40;
                        case "max_sentinel" -> Integer.MAX_VALUE;
                        default -> 0;
                    };
                    pl[spec[3]] = switch (profile) {
                        case "first_wins" -> 40;
                        case "max_sentinel" -> Integer.MAX_VALUE;
                        default -> 0;
                    };
                    builder.PL(pl);
                }
                int selected = switch (profile) {
                    case "second_wins" -> 2;
                    case "max_sentinel" -> 3;
                    default -> 1;
                };
                int[] mapping = AlleleSubsettingUtils.getIndexesOfRelevantAllelesForGVCF(source, target, 1, builder.make(), false);
                int[] ad = AlleleSubsettingUtils.generateAD(originalAD, mapping);
                if (!Arrays.equals(mapping, new int[]{0, 3, selected, 3}) ||
                    !Arrays.equals(ad, new int[]{30, 0, originalAD[selected], 0})) {
                    throw new AssertionError("Mismatch at " + p + " " + profile + " " + Arrays.toString(mapping) + " " + Arrays.toString(ad));
                }
                System.out.printf("%d %s %s %s%n", p, profile, Arrays.toString(mapping), Arrays.toString(ad));
            }
        }
    }
}
