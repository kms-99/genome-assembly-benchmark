# Reproducibility and evidence

Run all commands from the repository root unless specified. The archived software versions are recorded in [environment.txt](../results/presentation/environment.txt) and [spades_version.txt](../results/presentation/spades_version.txt). Archived measurements should be preserved rather than overwritten. The primary Python scripts retain the team's original implementation, including Korean comments. Runtime depends on machine and software version.

## Quick check and figures

```bash
python -m pip install -r requirements.txt
python experiments/baseline.py --demo
python experiments/plot_results.py
python experiments/audit_evidence.py
```

The plotting command regenerates the eleven figures directly from bundled CSVs; no new benchmark is necessary.

## Python benchmark and cutoff

Use a disposable copy of the experiment scripts because these original drivers write CSVs next to themselves:

```bash
mkdir -p runs/python
cp experiments/baseline.py experiments/benchmark.py experiments/cutoff_demo.py runs/python/
python runs/python/benchmark.py
python runs/python/cutoff_demo.py
```

The original benchmark uses seeded synthetic reads. The cutoff script runs worker processes with a five-second timeout. Do not compare new timings without recording the execution environment. The Python memory metrics are traced allocations rather than process RSS.

## External assembler experiments (Linux/WSL)

Install SPAdes 3.15.5 separately using its [version-specific manual](https://gensoft.pasteur.fr/docs/SPAdes/3.15.5/manual.html). `spades.py` must be on PATH. The original comparison script's docstring names 4.3.0, but the archived executable/version and presentation are 3.15.5. Use 3.15.5 for the matched replication. The original scripts use single-end input, one thread and a 4 GB memory setting, with `--only-assembler` and no independent read-correction stage.

```bash
spades.py --version
# Small pilots first
python experiments/spades_comparison.py --spades spades.py --pilot --out runs/repeat_pilot
python experiments/spades_coverage.py --pilot --out runs/coverage_pilot
# Full experiments; use fresh output directory names
python experiments/spades_comparison.py --spades spades.py --out runs/repeat_full
python experiments/spades_coverage.py --out runs/coverage_full
```

Both drivers save reference and read FASTA, results, and run outputs. The coverage script requires a non-existing output directory. Keep execution failures in the planned denominator. The archived 5× and 10× results include nonzero exit statuses; a new run may differ.

## Archived matched input and output data

`results/presentation/matched_fasta.zip` includes the original `full_run/` and `coverage_run/` case directories with reference, read and available SPAdes contig FASTA files. Original CSVs are included separately. The archive is a curated subset of the original project evidence; full SPAdes intermediate files and logs are not included. The present repository also contains a sanitized 220-row [log evidence index](../results/presentation/spades_log_evidence.csv), extracted from original archived logs, including version, last started k, histogram error flag, and SHA-256 digest of each original log. Raw logs are omitted because they contain local paths. `python experiments/audit_evidence.py` independently checks 188 FASTA output metrics, 225 missing-k-mer diagnostics, 15 shared input pairs and normalized contig agreement against the included evidence. The [saved audit summary](../results/presentation/audit_summary.json) records the successful check; the log index is checked for internal consistency but the omitted raw logs cannot be re-audited from this package alone. Historical elapsed time is not remeasured.

## Post-presentation analyses

These use archived FASTA inputs and original Python methods, not new SPAdes runs. On Linux/WSL from the repository root:

```bash
mkdir -p runs/qa
python -m zipfile -e results/presentation/matched_fasta.zip runs/qa
cd runs/qa
PYTHONHASHSEED=0 python ../../experiments/qa_check.py
PYTHONHASHSEED=0 python ../../experiments/qa_errors.py
```

Outputs appear in `runs/qa/qa_evidence/`. Compare them to `results/supplementary/` and read [PROVENANCE.txt](../results/supplementary/PROVENANCE.txt). Graph traversal tie-breaking may depend on hash seed. The C3 metric counts exact full-contig placements (including reverse complement) and is not an alignment-based genome fraction. No new runtime or memory measurements were collected for supplementary experiments.

## Publication checklist

Before making the repository public, obtain permission from team members, confirm author-name spellings and the contribution statement, and verify that the linked YouTube video is playable by the instructor. Do not publish private student identifiers, LMS discussion exports, or unrelated files. Third-party tools are cited rather than redistributed. A project license should only be added with the contributors' authorization.
