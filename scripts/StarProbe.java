import java.util.*;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.tools.walkers.genotyper.AlleleSubsettingUtils;

import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeIndexCalculator;

public class StarProbe {
    static void emit(int p, String name, int[] map, int[] ad, int[] pl) {
        int[] projected = pl == null ? null :
            Arrays.stream(GenotypeIndexCalculator.newToOldGenotypeMap(p, map))
                .map(index -> pl[index]).toArray();
        System.out.printf("%d %s %s %s %s%n", p, name, Arrays.toString(map),
            Arrays.toString(ad), Arrays.toString(projected));
    }

    static void emitSample(int p, String name, List<Allele> source, List<Allele> target, int[] ad, int[] pl) {
        var g = new GenotypeBuilder("artificial", Collections.nCopies(p, Allele.NO_CALL))
            .AD(ad).PL(pl).make();
        int[] map = AlleleSubsettingUtils.getIndexesOfRelevantAllelesForGVCF(source, target, 1, g, false);
        emit(p, name, map, AlleleSubsettingUtils.generateAD(ad, map), pl);
    }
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
                int[] pl = null;
                if (!profile.equals("ad_only")) {
                    pl = new int[spec[1]];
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
                emit(p, profile, mapping, ad, pl);
            }
            int[] a = new int[spec[1]];
            Arrays.setAll(a, i -> 70 + i);
            int[] b = a.clone();
            int[] raw = a.clone();
            a[spec[2]] = 0;
            a[spec[3]] = 40;
            b[spec[2]] = 40;
            b[spec[3]] = 0;
            raw[1] = 0;
            raw[spec[2]] = raw[spec[3]] = Integer.MAX_VALUE;
            int[] adB = {30, 21, 3, 0};
            emitSample(p, "AB_A", source, target, originalAD, a);
            emitSample(p, "AB_B", source, target, adB, b);
            emitSample(p, "BA_B", source, target, adB, b);
            emitSample(p, "BA_A", source, target, originalAD, a);
            emitSample(p, "discarded_zero", source, target, originalAD, raw);
        }
    }
}
