# Private source repository handoff

The user requested publication to their newly created private repository on 2026-11-18. No destination URL has yet been supplied and this local project has no configured Git remote. The connected GitHub identity is yukaiquan; repository lookup did not identify a GATK destination. No remote push or repository creation has been performed. Once the exact destination is supplied, verify private visibility and existing history before a normal non-force push or review branch.

This source tree retains the fixed GATK root Apache-2.0 LICENSE verbatim (compared to upstream/LICENSE.TXT), the project NOTICE, upstream attribution/source hashes and third-party notice texts. The notice-manifest.json hashes were verified for the retained oracle notices. Cargo dependency versions and notices are unchanged by the INFO and genotype increments.

Tracked files exclude upstream/, target/, .cargo/, .rustup/ and tests/work/. Thus official GATK binaries, downloaded upstream implementations, external genomic fixtures and locally generated work products are not part of this source publication. Newly authored synthetic fixture descriptions and actual differential result reports are included. No complete GATK-distribution or dataset license audit is claimed; see DEPENDENCIES-AND-LICENSES.md for component-specific scope and unresolved broader redistribution review.

The implementation is independent and partial. Preserve compatibility caveats and the distinction from an official Broad Institute release in any private repository README or later distribution.

Current delegated scope (2026-11-18): continue local development and commits only, with no repository lookup, creation or push required for this stage. Remote publication is deferred and does not block local compatibility work. The earlier handoff history above is retained for traceability.
