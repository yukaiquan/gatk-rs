# CSI capacity follows index structure

Only explicit `--rust-index-format CSI` replaces the fixed 1,000,000-record gate. TBI retains its existing record limit. Command spelling remains `gatkrs`.

```sh
gatkrs IndexFeatureFile -I long.vcf.gz --rust-index-format CSI
```

The old gate rejected 1,000,001 records even when 999,999 and 1,000,000 records both produced a 2,080-byte CSI. [Before](csi-capacity-before.json) was measured on the f1d9e8e baseline before rebuilding; [after](csi-capacity-after.json) uses the same compressed sources. All three now succeed with a 2,080-byte index, about 9 MiB peak RSS and 3.6–3.9 seconds in this debug-build test.

## Limits and accounting

CSI charges allocation-relevant structure before adding it: a 56-byte fixed serialized header/trailer, four bytes plus the terminated name per reference, 16 bytes per bin, and 16 bytes per newly retained chunk. Extending an adjacent chunk costs no new chunk. Limits are 64 MiB serialized bytes, 1,000,000 bins and 2,000,000 chunks, matching the structural reader's bounds. This is not a 64 MiB RSS promise: container capacities, tree nodes, compression and serialized-output storage add overhead. No index optimization or new bin-merging algorithm is introduced.

Independent work/input bounds remain: CSI source snapshot at most 16 GiB compressed, traversal at most 64 GiB decoded, individual physical lines at most 1 MiB, 100,000 observed references, 8 MiB total names and 1–1024 bytes/name. The input byte limits are checked during reading, not inferred from compressibility or record counts. Small injected limits exercise exact-boundary acceptance and cleanup in unit tests; this run did not allocate actual 16/64 GiB inputs. The limits bound total input, not wall-clock duration. Existing signed-32-bit coordinate and format limits remain.

Generated output remains private until the full source is parsed, the index is written/synced and its compressed snapshot is compared against the current source. Linux no-replace publication and ordinary-error cleanup are unchanged. Other workflow stage budgets are not removed, and this milestone does not claim a million-record full workflow acceptance run.

## Capacity and counterexamples

The [structural acceptance](csi-capacity-structure.json) uses 1,000,005 ordinary synthetic VCF records, including 2^29 boundaries, a REF span crossing 2^30, a 70,000-character cross-block ID, same-position records and a 1.5-billion-coordinate tail. The native index has 65 bins/65 chunks and 2,144 decoded bytes. This run measured 3.72 seconds and 9,216 KiB peak RSS. Native and independently generated HTSlib CSI are queried with explicit index paths; six region queries include empty/middle/tail cases and a full-contig query whose count and full record-stream SHA256 match all 1,000,005 input records.

A separate alternating leaf/ancestor-bin input retains one chunk per record. Exactly 2,000,000 chunks succeeds, producing 32,000,096 serialized bytes, with 50,820 KiB peak RSS and 9.81 seconds. Its full HTSlib query matches all records by count and SHA256. At 2,000,001 chunks the builder rejects before publication; measured RSS is 35,452 KiB. A late malformed record after the previous million-record gate rejects with no artifact. A low-coordinate 1,000,001-record default TBI request still rejects. These fixtures demonstrate why record count alone is not a memory model; they are not whole-genome performance estimates.

The earlier CSI generation and full workflow audits were rerun, including original low-coordinate comparisons, CSI-only scans, ambiguity, CRC errors, output failure and races. Cargo all-target: 493 passed, 6 ignored; Clippy and formatting passed. The audit's final-report variable collision was corrected and the complete structural audit rerun before recording this evidence.

```sh
upstream/csi-oracle-venv/bin/python scripts/csi_capacity_audit.py --out tests/work/cap-after --phase after
upstream/csi-oracle-venv/bin/python scripts/csi_structure_audit.py --baseline tests/work/cap-after --out tests/work/structure-new
```

For old-boundary reproduction, pass an independently built f1d9e8e binary via `--binary /path/to/old/gatkrs --phase before`, with a fresh output directory. Only abstract nonpathogenic synthetic inputs were used. No new dependency or copied upstream implementation is introduced; existing licenses and CSI provenance apply.
