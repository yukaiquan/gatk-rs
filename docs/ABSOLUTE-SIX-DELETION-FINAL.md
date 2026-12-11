# Isolated six-ploid absolute deletion final stage

This development example accepts the previously verified artificial single nonrepeat
one-base deletion plus covered-reference pair, both six-ploid. Public commands,
scientific formulae, thresholds and other admission profiles are unchanged.

It opens the persisted Rust merge, snapshots its bounded bytes, opens one audited
FASTA/FAI/dictionary/M5 session, then replays both original BAM/CSI Caller products
and the merge using that same session. Exact equality is required. The parser and
AF/allele selection/conditional genotype/annotation renderer consume the captured
persisted merge, not Broad or regenerated inference input. The merge and reference
are checked again before no-clobber publication. Only plain VCF is added here.

## Reproduce

Set `CARGO_HOME` and `RUSTUP_HOME` to the existing offline toolchain, and `FIXTURE`,
`DELETION`, `BASELINE`, `MERGE`, `GATK_JAR`, `PYTHON` to the preserved local fixture,
prior deletion oracle, pair baseline, Rust merge directory, pinned 4.7.0.0 jar and
Python with pysam. Fixture construction and provenance are described in
[the merge stage](ABSOLUTE-SIX-DELETION-MERGE.md).
No raw BAM or reference is included in the patch.

```sh
cargo build --offline --locked --examples
"$PYTHON" scripts/high_coordinate_mixed/check_absolute_six_deletion_final.py \
  --fixture "$FIXTURE" --deletion "$DELETION" --baseline "$BASELINE" \
  --merge "$MERGE" --jar "$GATK_JAR" \
  --binary target/debug/examples/check_absolute_six_deletion_final_dev \
  --output "$NEW_RESULT_DIRECTORY"
```

The script hash-checks its locked oracle/reference inputs, runs Broad Genotype on
independently generated Broad merges, and runs Rust with an empty PATH. It does
not feed those Broad merges/finals to Rust. It reads the actual Rust Caller/merge
products from the previous stage; the Rust final entry recomputes their binding
from the original artificial BAMs. This is not a new all-command cold launch.

Direct example syntax:

```text
check_absolute_six_deletion_final_dev REF CONTIG START END \
  deletion BAM GVCF reference BAM GVCF MERGED NEW_OUTPUT
```

Product triples may be reversed. Sample identity is taken from validated content,
not argument position. The existing merge contract and exact replay reject altered
source, PL, late blocks, wrong original BAM, wrong product and wrong window.

## Verified boundary

Both argument orders produce one final TG→T deletion record at the original
absolute coordinate. The covered `*` row in the merge is validated but not emitted
as an independent final variant. All data fields match the independent Broad
final, after ignoring INFO key order only. The deletion sample has three alternate
copies; the reference sample contributes six reference copies: AC=3, AN=12,
AF=MLEAF=0.250, MLEAC=3, QUAL=506.36. These values are observations, not constants
in the Rust implementation. Both final PL vectors contain seven entries.

The output is checked with HTSlib. This stage does not generate or claim final
BGZF/CSI support, arbitrary deletion lengths, repeated contexts, additional
variants, arbitrary cohorts, or production/real-sample compatibility.

The subsequent [native bundle stage](ABSOLUTE-SIX-DELETION-FINAL-CSI.md) adds an
explicit output option; the plain-stage observations above remain unchanged.
