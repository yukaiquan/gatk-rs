#!/usr/bin/env python3
"""Reconcile the pinned live JAR help with real Rust dispatch; --check detects drift.

No guessed fixed-width columns: long Picard/Spark names abut colored descriptions.
Profiles are curated subset contracts, not a claim to enumerate every option.
No runtime caller path is changed by this audit.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
ANSI = re.compile(r'\x1b\[[0-9;]*m')
EXAMPLES = {
    'HaplotypeCaller': ['examples/bounded_caller_dev.rs', 'examples/isolated_snp_gvcf_dev.rs', 'examples/rust_joint_dev.rs'],
    'CombineGVCFs': ['examples/combine_gvcfs_dev.rs', 'examples/native_combine_gvcfs_dev.rs'],
    'GenotypeGVCFs': ['examples/native_joint_profiles_dev.rs', 'examples/native_many_joint_dev.rs', 'examples/merged_genotype_dev.rs'],
}

def digest(data):
    return hashlib.sha256(data).hexdigest()

def parse_help(text):
    rows = []
    category = None
    for line in text.splitlines():
        plain = ANSI.sub('', line)
        if re.match(r'^[A-Za-z].*?:', plain):
            category = plain.split(':', 1)[0]
        match = re.search(r'\x1b\[32m    ([A-Za-z][A-Za-z0-9_]*)\b', line)
        if not match:
            continue
        if not category or '\x1b[36m' not in line:
            raise ValueError('unrecognized tool help layout')
        name = match[1]
        prefix, description = line.split('\x1b[36m', 1)
        rows.append({'tool': name, 'origin': 'Picard' if '(Picard)' in prefix else 'GATK',
                     'category': category, 'description': ANSI.sub('', description).strip(),
                     'upstream_markers': [flag.lower() for flag in ['BETA', 'EXPERIMENTAL'] if f'({flag} Tool)' in prefix],
                     'spark_named': 'Spark' in name})
    if not rows or len({r['tool'] for r in rows}) != len(rows):
        raise ValueError('empty or duplicate command catalog')
    return sorted(rows, key=lambda r: r['tool'])

def dispatch(text):
    # Inspect the run function, excluding help strings, option parsers and tests.
    body = text.split('fn run(args: Vec<String>)', 1)[1]
    body = body[:body.index('    let mut input:')]
    named = re.findall(r'if args\[0\] == "(\w+)" \{\s*(?:if general_cli::wants_general\([^{]*\{[^}]*\}\s*)?return (\w+)::run\(&args\[1\.\.\]\);\s*\}', body)
    fallback = re.search(r'if args\[0\] != "(\w+)" \{\s*return Err\(Failure::cli\(format!\(\s*"unsupported tool:', body)
    if not fallback or len(named) != len(set(n for n, _ in named)):
        raise ValueError('unrecognized dispatcher; audit parser before regenerating')
    return dict([(n, f'src/{m}.rs') for n, m in named] + [(fallback[1], 'src/main.rs')])

def self_test():
    prefix = '\x1b[31mGroup: details\x1b[0m\n'
    sample = prefix + '\x1b[32m    RevertOriginalBaseQualitiesAndAddMateCigar (Picard)\x1b[36mDescription\x1b[0m\n'
    sample += '\x1b[32m    DiscoverVariantsFromContigAlignmentsSAMSpark \x1b[31m(BETA Tool) \x1b[36mOther\x1b[0m\n'
    rows = parse_help(sample)
    assert len(rows) == 2 and rows[0]['spark_named'] and rows[0]['upstream_markers'] == ['beta']
    assert rows[1]['origin'] == 'Picard'
    try:
        parse_help(sample + sample)
    except ValueError:
        pass
    else:
        raise AssertionError('duplicate catalog accepted')
    source = (ROOT / 'src/main.rs').read_text()
    actual = dispatch(source)
    changed = source.replace('if args[0] == "Pileup"', 'if args[0] == "NewCommand"')
    assert 'NewCommand' in dispatch(changed) and dispatch(changed) != actual
    assert actual['HaplotypeCaller'] == 'src/haplotype_caller.rs' and 'RustVcfWorkflow' in actual

def render(jar):
    lock = json.loads((ROOT / 'docs/upstream-lock.json').read_text())
    jar_sha = digest(jar.read_bytes())
    if jar_sha != lock['local_jar_sha256']:
        raise ValueError('JAR hash differs from pinned lock')
    p = subprocess.run(['java', '-XX:-UsePerfData', '-jar', str(jar), '--help'], capture_output=True, text=True, check=False)
    if p.returncode != 0:
        raise ValueError(f'original --help failed: {p.returncode}')
    raw = p.stdout + p.stderr
    rows = parse_help(raw)
    profiles = json.loads((ROOT / 'docs/command-capabilities.json').read_text())
    actual = dispatch((ROOT / 'src/main.rs').read_text())
    if set(profiles) != set(actual):
        raise ValueError(f'profile/dispatch drift: {set(profiles) ^ set(actual)}')
    for name, profile in profiles.items():
        assert profile['source'] == actual[name], name
        for path in [profile['source']] + profile['evidence']:
            assert (ROOT / path).is_file(), path
    upstream = {r['tool'] for r in rows}
    if set(actual) - upstream != {'RustVcfWorkflow', 'RustRegionBatch'}:
        raise ValueError('unreviewed Rust extension or upstream catalog drift')
    for row in rows:
        name = row['tool']
        row['public_rust_cli'] = name in actual
        row['status'] = ('public_experimental' if profiles[name].get('experimental_public') else 'public_partial') if name in actual else ('experimental_not_public' if name in EXAMPLES else 'not_implemented')
        if name in actual:
            row['capabilities'] = profiles[name]
        else:
            row['missing_public_surface'] = 'Entire upstream command and parameter surface; no same-name gatkrs dispatch.'
        row['experimental_examples'] = EXAMPLES.get(name, [])
        for path in row['experimental_examples']:
            assert (ROOT / path).is_file(), path
    counts = {key: sum(r['status'] == key for r in rows) for key in ['public_partial', 'public_experimental', 'experimental_not_public', 'not_implemented']}
    matrix = {'baseline': lock, 'scope': 'Visible pinned JAR --help commands, including bundled Picard; excludes hidden APIs. Entry counts are not completion percentages.',
              'counts': {'upstream_visible': len(rows), **counts, 'fully_implemented': 0, 'rust_only_public': len(set(actual) - upstream)},
              'evidence_policy': 'Curated partial contracts link recorded evidence, not a claim all historical suites were rerun in this audit. Missing-option lists are material examples, not exhaustive CLI grammar equivalence. Source changes require regeneration and manual profile review.',
              'source_sha256': {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in sorted((ROOT/'src').rglob('*.rs'))},
              'profiles_sha256': digest((ROOT/'docs/command-capabilities.json').read_bytes()),
              'commands': rows, 'rust_extensions': [{'tool': n, 'status': 'rust_extension_experimental' if profiles[n].get('experimental_public') else 'rust_extension_partial', 'capabilities': profiles[n]} for n in sorted(set(actual) - upstream)]}
    text = '# Whole-project command coverage audit\n\n'
    text += f'Pinned GATK 4.7.0.0 live help contains **{len(rows)}** distinct commands, including Picard. Actual Rust dispatch exposes **{counts["public_partial"]} partial same-name commands** and **{counts["public_experimental"]} explicitly experimental same-name commands** plus **RustVcfWorkflow** and **RustRegionBatch**, Rust-only extensions. **Zero** are classified fully implemented. These counts are not an overall completion percentage.\n\n'
    text += 'The former 308-entry catalog missed four long names because column spacing is not fixed: CollectWgsMetricsWithNonZeroCoverage, RevertOriginalBaseQualitiesAndAddMateCigar, UmiAwareMarkDuplicatesWithMateCigar, DiscoverVariantsFromContigAlignmentsSAMSpark. The new parser uses the original colored field delimiters, not a name-width or multi-space assumption. Picard origin, category, beta/experimental markers and Spark-named status are retained per row. Spark-named is a label, not a claim to classify every dependency on Spark.\n\n'
    text += '[Machine-readable matrix](command-coverage.json) contains every command; [flat inventory](tool-inventory.json) is generated from the same rows. [Editable partial contracts](command-capabilities.json) list known capabilities, missing parameters/formats, differences, Rust extensions and evidence for every real entrance. No entry is promoted by the existence of a module, probe or passing subset.\n\n'
    text += '| Public command | Verified bounded capability | Material gaps | Evidence |\n|---|---|---|---|\n'
    for name in sorted(actual):
        p = profiles[name]
        evidence = '; '.join(f'[{Path(f).name}]({"../" if not f.startswith("docs/") else ""}{f if not f.startswith("docs/") else f[5:]})' for f in p['evidence'])
        text += f'| {name} | {" ".join(p["verified_capabilities"])} | {" ".join(p["missing_parameters_or_semantics"] + p["unsupported_formats_or_domains"])} | {evidence} |\n'
    text += '\n## Unimplemented and experimental surface\n\n'
    text += f'Of the upstream catalog, {counts["not_implemented"]} commands have no public implementation and no mapped replacement example. The three core commands have explicitly experimental opt-in public contracts; their bounded examples are not general replacements. Paired and multi-site caller integrations remain closed. All other Picard/Spark/CNV/BQSR/somatic/cloud/distributed paths remain unimplemented unless the matrix explicitly marks an entrance.\n\n'
    text += 'The matrix distinguishes public experimental admission from partial ordinary commands. It reconciles current contracts; older milestone evidence is historical and is not rewritten. Format/parameter gaps and stricter failures remain even for public commands. HaplotypeCaller, CombineGVCFs and GenotypeGVCFs require explicit experimental opt-in and are not general replacements. CSI generation/full scans are not VCF indexed seeking or complete freshness verification.\n\n'
    text += '## Reproduce and prevent drift\n\n```sh\npython3 scripts/command_inventory.py --self-test\npython3 scripts/command_inventory.py --check\n# After reviewing a real change to dispatch or contracts:\npython3 scripts/command_inventory.py\n```\n\nThe script verifies the original JAR SHA-256, executes its help, parses actual Rust dispatch, checks evidence paths and hashes all Rust sources. `--check` fails on changed catalog, dispatch, contracts or sources. Review and update the contracts before regenerating; this check cannot prove semantic completeness. It needs Java only to inspect the independent reference JAR, not to run gatkrs.\n'
    return {'docs/command-coverage.json': json.dumps(matrix, indent=2, ensure_ascii=False)+'\n',
            'docs/tool-inventory.json': json.dumps(rows, indent=2, ensure_ascii=False)+'\n',
            'docs/TOOL-INVENTORY.md': text,
            'docs/gatk-4.7.0.0-visible-help.txt': ANSI.sub('',raw)}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', type=Path, default=ROOT/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar')
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--self-test', action='store_true')
    args = parser.parse_args()
    self_test()
    if args.self_test:
        print('parser/dispatcher counterexamples passed')
        return
    outputs = render(args.jar.resolve())
    drift = []
    for path, content in outputs.items():
        dest = ROOT / path
        if args.check:
            if not dest.exists() or dest.read_text() != content:
                drift.append(path)
        else:
            dest.write_text(content)
    if drift:
        raise SystemExit('coverage drift: ' + ', '.join(drift))
    print('inventory checked' if args.check else 'inventory generated')

if __name__ == '__main__':
    main()
