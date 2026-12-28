"""For audits that list input the native tools once refused.

SelectVariants and VariantFiltration accept more since docs/JOINT-VCF-FILTERING.md. A
guard may now find that a command works; then its output has to be GATK's.
"""
import gzip, pathlib, subprocess, tempfile


def same_as_gatk(jar, command, output):
    """Run `command` (its first item is the native program) with the GATK jar and compare
    the uncompressed `output`, header included. Raises if GATK fails or differs."""
    with tempfile.TemporaryDirectory() as work:
        theirs = pathlib.Path(work, "gatk.vcf")
        arguments = [str(theirs) if str(a) == str(output) else str(a) for a in command[1:]]
        p = subprocess.run(["java", "-XX:-UsePerfData", "-jar", str(jar), *arguments],
                           capture_output=True, text=True)
        error = [x for x in p.stderr.splitlines() if "ERROR" in x or "xception" in x]
        assert p.returncode == 0, ("only GATK stops", command[1:], error[:3])
        opened = gzip.open if str(output).endswith(".gz") else open
        with opened(output, "rt") as f:
            want, got = theirs.read_text(), f.read()
        assert want == got, ("differs from GATK", command[1:], [
            x for x in zip(want.splitlines(), got.splitlines()) if x[0] != x[1]][:2])
    return True
