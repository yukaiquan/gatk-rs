package org.broadinstitute.hellbender.utils.pairhmm;

import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;

// Independent test adapter. Package placement accesses the upstream test-visible API.
// All numerical work is performed by the original pinned JAR, not this adapter.
public final class PairHMMProbe {
    static byte[] qualities(String text) {
        String[] values = text.split(",", -1);
        byte[] result = new byte[values.length];
        for (int i = 0; i < values.length; i++) {
            int value = Integer.parseInt(values[i]);
            if (value < 0 || value > 255) throw new IllegalArgumentException("quality range");
            result[i] = (byte) value;
        }
        return result;
    }
    public static void main(String[] args) throws Exception {
        BufferedReader input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
        for (String line; (line = input.readLine()) != null;) {
            String[] f = line.split("\t", -1);
            try {
                if (f.length != 6) throw new IllegalArgumentException("six columns required");
                byte[] hap = f[0].getBytes(StandardCharsets.US_ASCII);
                byte[] read = f[1].getBytes(StandardCharsets.US_ASCII);
                try (Log10PairHMM hmm = new Log10PairHMM(true)) {
                    hmm.initialize(read.length, hap.length);
                    double value = hmm.computeReadLikelihoodGivenHaplotypeLog10(hap, read,
                        qualities(f[2]), qualities(f[3]), qualities(f[4]), qualities(f[5]), true, null);
                    System.out.println(Double.toString(value));
                }
            } catch (Exception e) {
                System.out.println("ERROR:" + e.getClass().getSimpleName());
            }
        }
    }
}
