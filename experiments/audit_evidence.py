"""Independently verify bundled SPAdes FASTA against archived CSV metrics.
No SPAdes execution is required. This verifies artifacts, not historical timing.
"""
import csv
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / 'results' / 'presentation'


def records(name):
    with (P / name).open(newline='', encoding='utf-8') as handle:
        return list(csv.DictReader(handle))


def rc(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def fasta(archive, path):
    return [''.join(chunk.splitlines()[1:]).upper()
            for chunk in archive.read(path).decode('ascii').split('>')[1:]]


def canonical(seqs):
    # Sorted multiset, preserving duplicate contigs; orientation normalized.
    return '\n'.join(sorted(min(s, rc(s)) for s in seqs))


def kmers(s, k):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def check_output(archive, prefix, row):
    method = 'spades_21_33_55' if 'multi-k' in row['method'] else 'spades_55'
    seqs = fasta(archive, f'{prefix}/{method}/contigs.fasta')
    dna, = fasta(archive, f'{prefix}/reference.fasta')
    longest = max(seqs, key=len, default='')
    assert int(row['exact']) == int(longest in (dna, rc(dna))), prefix
    assert int(row['contigs']) == len(seqs), prefix
    assert int(row['longest_bp']) == len(longest), prefix
    if row.get('total_contig_bp'):
        assert int(row['total_contig_bp']) == sum(map(len, seqs)), prefix
    if row.get('contig_set_sha256'):
        assert row['contig_set_sha256'] == hashlib.sha256(canonical(seqs).encode()).hexdigest(), prefix
    return canonical(seqs)


def audit():
    repeat = records('spades_repeat.csv')
    coverage = records('spades_coverage.csv')
    assert len(repeat) == 175 and all(row['status'] == 'ok' for row in repeat)
    assert len(coverage) == 150
    pairs = {}
    repeat_ok = coverage_ok = missing_checked = shared = 0
    seen = set()
    with ZipFile(P / 'matched_fasta.zip') as archive:
        for row in repeat:
            if not row['method'].startswith('SPAdes'):
                continue
            prefix = f"full_run/repeat_{row['repeat_bp']}_seed_{row['seed']}"
            pairs.setdefault(prefix, []).append(check_output(archive, prefix, row))
            repeat_ok += 1
        same_repeat = sum(len(v) == 2 and v[0] == v[1] for v in pairs.values())
        pairs = {}
        for row in coverage:
            cov, rep, seed = (row[k] for k in ('coverage_x', 'repeat_bp', 'seed'))
            prefix = f'coverage_run/cov_{cov}_rep_{rep}_seed_{seed}'
            if prefix not in seen:
                dna, = fasta(archive, f'{prefix}/reference.fasta')
                reads = fasta(archive, f'{prefix}/reads.fasta')
                assert len(dna) == 1000 and len(reads) == int(cov) * 10
                assert all(len(r) == 100 for r in reads)
                for k in (21, 33, 55):
                    observed = set().union(*(kmers(r, k) for r in reads))
                    actual = len(kmers(dna, k) - observed)
                    for matched in coverage:
                        if all(matched[key] == row[key] for key in ('coverage_x', 'repeat_bp', 'seed')):
                            assert int(matched[f'missing_k{k}']) == actual, prefix
                    missing_checked += 1
                if cov == '20':
                    original = f'full_run/repeat_{rep}_seed_{seed}'
                    for name in ('reference.fasta', 'reads.fasta'):
                        assert archive.read(f'{prefix}/{name}') == archive.read(f'{original}/{name}')
                    shared += 1
                seen.add(prefix)
            if row['status'] == 'ok':
                pairs.setdefault(prefix, []).append(check_output(archive, prefix, row))
                coverage_ok += 1
        valid_pairs = sum(len(v) == 2 for v in pairs.values())
        same_coverage = sum(len(v) == 2 and v[0] == v[1] for v in pairs.values())
    logs = records('spades_log_evidence.csv')
    assert len(logs) == 220
    assert all(r['version'] == '3.15.5' for r in logs)
    failures = [r for r in logs if r['status'] == 'exit_21']
    assert len(failures) == 32 and all(r['histogram_error'] == 'yes' for r in failures)
    # The log CSV is a sanitized index extracted from archived logs, not raw logs.
    report = dict(repeat_spades_outputs_verified=repeat_ok,
                  coverage_spades_outputs_verified=coverage_ok,
                  repeat_identical_normalized_contig_multisets=same_repeat,
                  coverage_valid_pairs=valid_pairs,
                  coverage_identical_normalized_contig_multisets=same_coverage,
                  distinct_missing_kmer_counts_verified=missing_checked,
                  byte_identical_20x_input_pairs=shared,
                  archived_log_index_rows=len(logs),
                  histogram_error_rows=len(failures),
                  coverage_error_counts={str(c): sum(r['coverage_x'] == str(c) and r['status'] != 'ok' for r in coverage) for c in (5,10,15,20,40)})
    assert (repeat_ok, coverage_ok, same_repeat, valid_pairs, same_coverage, missing_checked, shared) == (70,118,35,59,48,225,15), report
    return report


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2))
