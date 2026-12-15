# Individual contribution and reflection

[Back to the technical blog](../README.md) · [Project history](PROJECT_HISTORY.md) · [Technical Q&A](QA.md)

**Individual author:** 국민성  
**Course project:** DCCS 309 Algorithms, Team D-2, Korea University Sejong Campus  
**Original team:** 국민성, 김영도, 최우영

## My contribution

This is my individual submission based on our team project. According to my own account of the division of work, I led the substantive project work across the research, implementation, experimental, presentation-preparation and documentation stages. I acknowledge 최우영's contribution to recording/narrating the presentation. I do not assign or evaluate the other team members' work beyond what I can confirm. The original presentation and shared experimental artifacts remain attributed to Team D-2.

| Area | Work I led | Evidence available in this repository |
|---|---|---|
| Problem formulation | Framed assembly as a comparison of scalability, repeat ambiguity, and the effect of multi-k processing | [Research questions](../README.md#1-problem-why-short-reads-are-hard-to-assemble), [research history](PROJECT_HISTORY.md) |
| Algorithm study and implementation | Developed and refined the Python overlap and distinct-edge DBG workflow with AI assistance; distinguished full permutation enumeration from Greedy merging | [baseline.py](../experiments/baseline.py), [benchmark.py](../experiments/benchmark.py) |
| Controlled experimental design | Chose input sizes, repeat lengths, fixed read lengths, k values, seeds and coverage controls; organized comparable datasets | [Presentation measurements](../results/presentation/), [matched FASTA](../results/presentation/matched_fasta.zip) |
| Published-method investigation | Studied SPAdes multi-k rationale and prepared the fixed versus multi-k experimental workflow; investigated the recorded Ubuntu runs and their results | [SPAdes comparison](../experiments/spades_comparison.py), [coverage experiment](../experiments/spades_coverage.py), [version record](../results/presentation/spades_version.txt) |
| Failure analysis | Interpreted connected-but-branched graphs, missing k-mers, fragmentation and incomplete SPAdes executions; preserved both exact and run-status denominators | [repeat.csv](../results/presentation/repeat.csv), [spades_coverage.csv](../results/presentation/spades_coverage.csv), [audit summary](../results/presentation/audit_summary.json) |
| Communication | Led the preparation of the research narrative, visualizations, presentation materials and discussion answers | [Presentation video](https://www.youtube.com/watch?v=PXLe-Oj0Bms), [figures](../figures/), [Q&A](QA.md) |
| Follow-up investigation | Organized responses to peer and instructor feedback, supported by AI-assisted new Python experiments and literature review | [Supplementary evidence](../results/supplementary/), [QA scripts](../experiments/qa_check.py), [substitution experiment](../experiments/qa_errors.py) |
| Individual documentation | Structured the technical blog, explained deductions and trade-offs, and included reproducibility and audit instructions with AI assistance | [README](../README.md), [reproducibility guide](REPRODUCIBILITY.md), [artifact audit](../experiments/audit_evidence.py) |

This table describes my role, not a forensic attribution of each line of code. The archived logs establish execution conditions and software versions, not the identity of the person who typed each command. The source files and presentation are shared project evidence. Generative AI was used to support development, literature discovery, analysis, presentation preparation, and documentation; I distinguish its assistance from the original student-executed external assembler experiments and the later supplementary analyses.

## My technical reflection

### 1. Complexity analysis is necessary but insufficient

The measured 65× speed difference at 10,000 bp gave me a concrete way to connect algorithm design with computational scaling. However, I also observed higher traced memory usage for DBG and lower exact-recovery performance under particular repeat conditions. I learned to separate a theoretical traversal bound from the full cost of graph construction, string operations, and resource use.

### 2. A failed result can be more informative than a successful one

The k=31 and 40 bp repeat case was not explained by missing k-mers: every distinct reference k-mer was observed. The graph remained connected but branched. In contrast, k=91 produced missing k-mers and multiple connected components even on clean references. Treating both cases simply as failed exact recovery would hide their different causes. This motivated the graph diagnostics rather than just reporting a success rate.

### 3. A literature-based improvement is a hypothesis, not a guarantee

I studied the multi-k rationale and expected smaller k values to help preserve connections. The first matched SPAdes experiment showed no quality improvement at 20×, and additional runtime. Instead of ignoring this negative result, I examined lower coverage. The three 10× multi-k-only successes provided a conditional result consistent with the literature. I learned to keep a negative result and design a controlled follow-up rather than selecting only favorable observations.

### 4. Reproducibility is a technical skill

A reported count is stronger when it is linked to original input sequences, software versions, run status, and a documented scoring procedure. I distinguish missing evidence from failed execution, and a strict reference match from partial reconstruction. The present repository includes archived measurements, a sanitized log index, figure generation code, and an independent artifact audit. These measures do not substitute for a full rerun on real biological data.

### 5. Questions from other teams improved the research

Peer questions exposed important assumptions about sequencing errors, read length, k-mer multiplicity, and contig quality. The instructor's follow-up about k=30 helped clarify why a published software default is a reasonable experimental choice but not proof of optimality. I regard the unimplemented hybrid and multiplicity ideas as useful hypotheses rather than measured improvements. The complete Q&A records both the evidence and the remaining uncertainty.

## Next steps I would prioritize

I would first standardize strand-aware alignment metrics and measure process RSS, then rerun the matched design on real short reads with error correction enabled and disabled. After that, I would test larger allowed SPAdes k values and selective overlap repair under matched time budgets. These steps address the actual limitations revealed by the project rather than simply expanding its scope.
