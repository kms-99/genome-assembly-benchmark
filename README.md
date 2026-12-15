# Genome Assembly from Short DNA Reads

**Why the fastest genome assembler is not always the most accurate: a controlled study of overlap, graph, and multi-k methods.**

DCCS 309 · Algorithms · Team D-2 · Korea University Sejong Campus

**Individual submission — 국민성 (Team D-2)**

Original project team: 국민성, 김영도, 최우영. This repository is my individual technical write-up of the shared course project, not a claim of sole authorship of the team presentation.

**My role:** I led the substantive research and technical workflow, including problem formulation, algorithm implementation and refinement with AI assistance, experiment design, benchmarking, SPAdes workflow, result interpretation, presentation preparation, and post-presentation Q&A. 최우영 contributed to the presentation recording/narration. These contribution details are my own account; see [Individual contribution and reflection](docs/INDIVIDUAL_CONTRIBUTION.md) for scope and evidence.

[![Presentation video](https://img.shields.io/badge/YouTube-Presentation-red?logo=youtube)](https://www.youtube.com/watch?v=PXLe-Oj0Bms)
![Python](https://img.shields.io/badge/Python-3.13-blue) ![SPAdes](https://img.shields.io/badge/SPAdes-3.15.5-informational)

**[Watch the project presentation on YouTube](https://www.youtube.com/watch?v=PXLe-Oj0Bms)**

> **Main finding.** There is no universally best assembly strategy in our synthetic benchmark. De Bruijn Graph (DBG) traversal scales efficiently, but short k-mers lose repeat context. Larger k-mers can recover that context at the cost of read support. Multi-k SPAdes improved exact recovery at 10× coverage, but not at 20×, and incurred additional runtime.

## Executive summary

| Main observation | Measurement | What it does — and does not — establish |
|---|---|---|
| Clean-input scalability | DBG 45.92 ms vs. Greedy 2,985.93 ms at 10,000 bp (65.0×); both 3/3 exact | Faster in this benchmark, not a universal ranking |
| Memory cost | DBG 6,312 KiB vs. Greedy 4,886 KiB of traced Python allocations at 10,000 bp | Speed and memory do not necessarily improve together |
| Repeat resolution | At 40 bp repeats: DBG k=31, 0/5; k=51, 5/5 | Increasing k can remove ambiguity; excessive k can fragment graphs |
| Multi-k at 20× | 15/35 exact for both SPAdes configurations; identical normalized contig outputs | Additional iterations did not improve measured quality and cost 2.14× mean elapsed time |
| Multi-k at 10× | 0/15 vs. 3/15 planned inputs; 0/11 vs. 3/11 completed runs | A measurable gain on this particular low-depth dataset, not a universal upgrade |
| Post-presentation Greedy test | 15/15 exact at 10× on the same archived inputs | Strong result on clean synthetic reads; SPAdes execution failures complicate the comparison |

**Evidence first:** [original measurement CSVs](results/presentation/), [supplementary CSVs](results/supplementary/), [independent FASTA audit](experiments/audit_evidence.py), [full technical Q&A](docs/QA.md), [project history](docs/PROJECT_HISTORY.md), and [reproduction guide](docs/REPRODUCIBILITY.md).

## Contents

- [Problem](#1-problem-why-short-reads-are-hard-to-assemble)
- [Solutions](#2-solutions-from-overlap-search-to-multi-k-graphs)
- [My contribution and research process](#research-process-and-individual-contribution)
- [Experimental design](#3-experimental-design)
- [Results and deductions](#4-results-and-logical-deductions)
- [Trade-offs](#5-trade-offs-and-decision-guide)
- [Post-presentation Q&A](#6-post-presentation-qa)
- [Limitations and future work](#7-limitations-and-future-work)
- [Reproducibility](#8-reproducibility)
- [References](#9-references)

## 1. Problem: why short reads are hard to assemble

Genome assembly reconstructs an unknown DNA sequence from sequenced fragments (reads). In de novo assembly, the reference sequence is not supplied to the assembler. Overlapping fragments reveal adjacency, but repeated sequences may make several assemblies consistent with the same observations [1, 2].

For instance, the reads `ACCTG`, `CTGTT`, and `GTTAC` can be merged into `ACCTGTTAC`. The problem becomes harder when identical sequence occurs at distinct genomic locations. A read entirely inside a repeat cannot, on its own, distinguish which copy it came from. Longer reads may bridge the repeat and capture its unique neighboring context.

We ask three research questions:

1. **Scalability:** how do exhaustive search, Greedy Overlap and DBG differ in computational cost?
2. **Repeat ambiguity:** how do repeat length and k-mer size affect exact reconstruction?
3. **Multi-k assembly:** when does an iterative k-mer schedule improve recovery relative to a fixed k?

This is a controlled algorithm benchmark, not a clinical or production-scale genome assembly evaluation.

### What makes an assembly problem difficult?

Three factors are distinct. First, the reference length controls the number of reads and therefore the size of the search problem. Second, identical repeated segments can conceal which unique flanking sequence belongs to which copy. Third, sampling depth governs whether the information needed to join fragments was actually observed. The experiments deliberately isolate these factors rather than changing all of them at once.

For example, suppose two different genomic regions have the form `A — R — B` and `C — R — D`, where `R` is identical. Reads shorter than the repeat may support both the true pairings and crossed pairings. Merely finding all distinct k-mers in the input does not establish the original pairing. Reads that span the repeat and uniquely identify its flanks can supply evidence that the set of short k-mers lacks [1, 2].

### Research process and individual contribution

My workflow began with a straightforward comparison of overlap-based and graph-based assembly. The preliminary experiment suggested a large speed advantage for DBG, but it did not test whether that advantage survived more difficult repeat structures. I therefore expanded the benchmark, introduced controlled repeats, and measured graph structure to separate missing evidence from ambiguous evidence. The results motivated an experiment with a published assembler rather than another unvalidated custom heuristic. When the first SPAdes comparison produced identical output, I used a coverage sweep to investigate the conditions under which multi-k actually helps. The final step was to examine peer questions through additional Python experiments and literature review.

This progression matters: each new experiment responds to an observed limitation of the previous one, rather than assuming a preferred method will win. See the [chronological research record](docs/PROJECT_HISTORY.md) and [individual contribution and reflection](docs/INDIVIDUAL_CONTRIBUTION.md).

## 2. Solutions: from overlap search to multi-k graphs

| Approach | Mechanism | Main trade-off |
|---|---|---|
| Exhaustive overlap | Evaluate possible read permutations using precomputed overlaps | Factorial search; maximizing overlap does not guarantee the biological sequence |
| Greedy Overlap | Use a heap of overlap candidates and repeatedly merge the best available pair | Preserves longer read context but local choices can be wrong and pairwise candidate generation is costly |
| Team DBG | Represent each distinct k-mer as a directed edge from its prefix to suffix (both length k−1); use Eulerian traversal or return non-branching contigs | Efficient graph traversal; repeated edge multiplicities and longer-range read paths are not retained by our implementation |
| SPAdes | Run the published assembler with a fixed or iterative multi-k schedule | Graph processing uses more information than our simple DBG; extra iterations may improve recovery or only add overhead [3] |

The exhaustive implementation scores permutations in O(n·n!) time after building an O(n²) overlap table. Greedy initially checks O(n²) ordered pairs and maintains heap candidates, with string comparisons and updates adding cost. An Eulerian traversal is O(V+E) for a graph with V vertices and E edges, **not** the total cost of constructing and processing the graph. The full implementation is in [`experiments/baseline.py`](experiments/baseline.py); the experiment driver is [`experiments/benchmark.py`](experiments/benchmark.py).

For a 100 bp read, there are `100 − k + 1` overlapping k-mer positions. A short k increases the number of positions and reduces support requirements, but can collapse distinct repeat copies into the same graph structure. A longer k may include unique context but requires longer uninterrupted observations. SPAdes uses iterative graph construction and simplification [3]. We run its existing software rather than claim to reimplement its multi-k internals.

### 2.1 How the three in-house algorithms work

**Exhaustive overlap.** For an ordered read pair `(i, j)`, calculate the longest exact suffix of read `i` equal to a prefix of read `j`. Precompute these overlaps, score every permutation by its adjacent-pair overlap sum, and concatenate the reads in the highest-scoring order. This gives a useful small-instance baseline; it does not guarantee biological truth when several orders have the same score. For 10 reads there are 3,628,800 possible orders, and for 11 reads there are 39,916,800.

**Heap-based Greedy.** Remove duplicate and fully contained reads, compute candidate overlaps, then store the positive candidates in a priority queue keyed by negative overlap length. Pop the strongest remaining valid pair, merge it, invalidate obsolete candidates, and compute new overlaps involving the merged string. Repeat until no valid merge remains. The default minimum overlap in the benchmark is 20 bp. A local overlap maximum is not a global assembly optimum.

**Distinct-edge DBG.** For a k-mer `ATG` with k=3, create a directed edge from `AT` to `TG`. The original implementation counts observed k-mers and retains one edge for each distinct k-mer passing `min_count` (default 1). It checks connectivity and degree conditions, uses a Hierholzer-style traversal when possible, and otherwise extracts maximal non-branching paths as contigs. The resulting sequence can be obtained by appending the final character of each successive node. Crucially, the implementation loses edge multiplicity and read-path constraints; this is an intentionally simple graph baseline, not a full production assembler.

```mermaid
graph TD
    A[Same synthetic reads] --> B[Exhaustive permutations]
    A --> C[Heap-based Greedy overlap]
    A --> D[Build distinct-edge DBG]
    B --> E[Highest-overlap ordering]
    C --> F[Merge strongest valid pair]
    D --> G{Connected and Eulerian?}
    G -->|Yes| H[Traverse edges]
    G -->|No| I[Extract non-branching contigs]
    E --> J[Evaluate against held-out reference]
    F --> J
    H --> J
    I --> J
```

*Algorithm flow based on the original Python implementation; the reference is never supplied to the assembly algorithms.*

### 2.2 Why SPAdes was a useful next experiment

Rather than assume the custom DBG represents every graph-based assembler, I examined SPAdes, whose iterative graph construction uses multiple k values [3]. I fixed the final k at 55 in both configurations, varying only the schedule (55 versus 21,33,55), to isolate the observed effect of the preceding smaller-k iterations. The comparison does not expose SPAdes' internal causal mechanism; it tests its input/output behavior under matched options.

## 3. Experimental design

The main data are error-free synthetic DNA, forward-oriented single-end reads and seeded random sampling, with endpoint reads included by the generator. Repeat tests replace four regions with identical sequences while retaining the 1,000 bp total reference length. The reference is used only to generate reads and evaluate results, never as an assembler input.

| Experiment | Controlled settings | Replicates |
|---|---|---|
| Exhaustive cutoff | 16 bp reads, stride 8; min overlap 4; DBG k=9; 5 s child-process budget in the cutoff demonstration | One cutoff trial per method and size; original small benchmark uses three trials |
| Scaling | 500–10,000 bp references; 100 bp reads; nominal 20× coverage; DBG k=31 | Three seeds per length |
| Repeat challenge | 1,000 bp; 200 reads × 100 bp; repeats 0, 20, 40, 60, 80, 120, 150 bp; DBG k=31, 51, 71, 91 | Five seeds per repeat length |
| Matched SPAdes comparison | Same 35 inputs; team k=21, 33, 55; SPAdes k=55 vs. 21,33,55 | 175 recorded runs |
| Coverage follow-up | 1,000 bp; 100 bp reads; repeats 0, 40, 60 bp; coverage 5, 10, 15, 20, 40× | 75 inputs × two SPAdes schedules |

Nominal coverage is `C = N × L / G` (N reads, L bases per read, G reference bases). Nominal coverage does not imply uniform depth at every position. The fixed 100 bp read length motivates the 21, 33, 55 schedule listed by SPAdes documentation [4]; it is not asserted to be optimal for our data.

**Metrics:** exact recovery of the longest returned sequence (forward equality for team code, either strand for SPAdes); elapsed time; number of contigs; Python traced peak memory where available; weak graph components, branch nodes, and distinct reference k-mers missing from the reads. Exact recovery is a strict binary metric, not a percentage of bases recovered. SPAdes elapsed time includes process startup and I/O; its memory was not measured. Execution errors remain in the planned denominator and are reported separately.

### 3.1 Design controls and evaluation boundaries

- References are 1,000 bp in the repeat and SPAdes experiments. The generator inserts four identical repeat regions (when repeat length is nonzero), preserving total length. Independent seeded references and read samples permit matched comparisons.
- All methods in each matched comparison receive the same read FASTA. The coverage generator uses 50, 100, 150, 200, or 400 reads for 5×, 10×, 15×, 20×, or 40× respectively. Endpoint reads are forced by the original generator; this is not a realistic sequencing-bias model.
- The `--only-assembler --s1 reads.fasta -t 1 -m 4` SPAdes options are shared across settings. The external run uses single-end reads, one thread, and a 4 GB memory setting; the separate read error-correction stage is skipped. The verified version is 3.15.5.
- The original Python benchmark measures assembly-only time with `perf_counter`; traced peak allocations are measured in separate runs. SPAdes wall time includes its process and I/O overhead, so a direct numerical runtime ranking against the Python code would be misleading.
- Each exact recovery count uses the planned number of cases as its denominator unless otherwise specified. A failed execution is reported separately from a completed assembly that does not match the reference. The team code uses forward equality; SPAdes scoring allows either strand. The reference is used only for synthetic input generation and evaluation.

The original input archive and a sanitized log index make these controls inspectable. See [archived FASTA](results/presentation/matched_fasta.zip), [run log evidence](results/presentation/spades_log_evidence.csv), and [verification report](results/presentation/audit_summary.json).

## 4. Results and logical deductions

### 4.1 Scaling: graph traversal pays off on clean input

![Scaling benchmark](figures/01-runtime.png)

*Figure 1. Mean elapsed time and sample standard deviation across three seeds, logarithmic time axis. Source: [scale.csv](results/presentation/scale.csv), presentation slides 11 and 28.*

At 10,000 bp, Greedy took 2,985.93 ms and DBG took 45.92 ms on average — approximately **65× faster** for DBG. Both recovered all three clean references exactly. First-seed Python traced peak memory was 4,886 KiB for Greedy and 6,312 KiB for DBG. Thus, the measured speed gain did not imply lower memory use.

In the separate cutoff demonstration, exhaustive search completed 10 reads in 2,382.485 ms, but the 11-read trial exceeded the five-second child-process budget. Greedy and DBG completed that input. This is a measured timeout, not a universal limit on read count. See [cutoff results](results/presentation/cutoff_results.csv) and [the original exhaustive benchmark](results/presentation/exhaustive.csv).

![Memory benchmark](figures/07-memory.png)

*Figure 2. First-seed peak Python traced allocation by reference length. Source: [scale.csv](results/presentation/scale.csv), slide 28. This is not process RSS or SPAdes memory.*

| Reference (bp) | Reads | Greedy mean ± SD (ms) | DBG mean ± SD (ms) | Greedy / DBG speed ratio | Greedy / DBG peak (KiB) |
|---:|---:|---:|---:|---:|---:|
| 500 | 100 | 6.87 ± 0.13 | 1.79 ± 0.04 | 3.84× | 117 / 302 |
| 1,000 | 200 | 29.00 ± 0.80 | 3.58 ± 0.02 | 8.10× | 374 / 549 |
| 2,000 | 400 | 113.64 ± 2.81 | 7.51 ± 0.16 | 15.13× | 914 / 1,233 |
| 5,000 | 1,000 | 697.64 ± 20.29 | 21.89 ± 2.34 | 31.87× | 2,404 / 3,664 |
| 10,000 | 2,000 | 2,985.93 ± 254.71 | 45.92 ± 1.64 | 65.02× | 4,886 / 6,312 |

Over the measured 500–10,000 bp range, the number of reads grew by 20×; Greedy's mean time grew approximately 435× while DBG's grew about 26×. This empirical scaling is consistent with quadratic candidate growth versus graph construction/traversal on clean input, but does not establish asymptotic complexity from five sizes alone. At the largest tested size, DBG used about 29% more traced Python memory, revealing a separate resource cost.

**Deduction:** for increasing input sizes with unambiguous overlaps, graph-based reconstruction avoids the expensive overlap search. This does not establish which method is fastest on all datasets or implementations.

### 4.2 Repeat ambiguity: there is a useful range of k

![Repeat recovery heatmap](figures/02-repeat-recovery.png)

*Figure 3. Exact recoveries out of five seeds for each repeat length and method. Source: [repeat.csv](results/presentation/repeat.csv), slides 12–13.*

Greedy recovered all five inputs through the 80 bp repeat condition. DBG k=31 recovered 0/5 at 40 bp, whereas k=51 recovered 5/5. At 60 bp, k=71 recovered 3/5. However, k=91 failed even with no inserted repeat.

| Repeat length | k | Mean weak components | Mean branch nodes | Mean missing distinct k-mers | Exact |
|---:|---:|---:|---:|---:|---:|
| 40 bp | 31 | 1.0 | 4.4 | 0.0 | 0/5 |
| 40 bp | 51 | 1.0 | 0.0 | 0.0 | 5/5 |
| 0 bp | 31 | 1.0 | 0.0 | 0.0 | 5/5 |
| 0 bp | 71 | 1.4 | 0.0 | 1.8 | 3/5 |
| 0 bp | 91 | 20.4 | 0.0 | 92.4 | 0/5 |

The following counts explain the tension between larger k and available support for a 100 bp read.

| k | k-mer positions per read | Repeat context and support |
|---:|---:|---|
| 31 | 70 | Many observed positions, but a 40 bp repeat can contain an entire k-mer |
| 51 | 50 | Can extend beyond a 40 bp repeat into flanking context |
| 71 | 30 | Can extend beyond a 60 bp repeat; fewer supported positions |
| 91 | 10 | Very few positions; missing k-mers can fragment even clean references |

The distinct-edge graph can have every reference k-mer present and still lose the number and ordering of repeat traversals. This distinction is particularly important when interpreting the 40 bp repeat example. A branch is evidence of ambiguity or a structural limitation in the graph representation, not a direct proof of a specific number of possible valid Eulerian paths.

**Deduction:** the connected-but-branched k=31 graph and the fragmented k=91 graph represent different failure modes. Having every distinct reference k-mer does not guarantee recoverability; increasing k can reduce ambiguity but can also remove necessary connectivity. The graph evidence is consistent with these mechanisms; it is not a proof of unique or multiple Eulerian solutions in every case.

### 4.3 At 20×: multi-k did not improve the measured result

![Matched SPAdes comparison](figures/03-spades-repeat.png)

*Figure 4. Exact recovery on 35 matched inputs. Source: [spades_repeat.csv](results/presentation/spades_repeat.csv), slides 16–17 and 25.*

| Method | Exact / 35 | Mean elapsed ms | Mean contigs |
|---|---:|---:|---:|
| Team k=21 | 5 | 3.10 | 7.03 |
| Team k=33 | 10 | 2.62 | 6.11 |
| Team k=55 | 15 | 1.82 | 5.06 |
| SPAdes k=55 | 15 | 583.87 | 2.11 |
| SPAdes k=21,33,55 | 15 | 1,249.75 | 2.11 |

All 175 runs reported OK. The two SPAdes settings produced identical normalized contig sets on all 35 matched inputs, while multi-k took approximately **2.14×** as long on average. SPAdes returned fewer contigs than the team's k=55 DBG, but contig count alone does not establish correctness or completeness [5]. The team and SPAdes timing boundaries differ, so these times are not a clean ranking of their algorithmic efficiency.

**Deduction:** when the same maximum k already produces the same output on this input distribution, additional k iterations may add computation without improving the measured outcome.

### 4.4 At 10×: multi-k improved recovery in this benchmark

![Coverage comparison](figures/04-coverage.png)

*Figure 5. Exact recoveries per 15 planned inputs. Source: [spades_coverage.csv](results/presentation/spades_coverage.csv), slides 18–19 and 27.*

| Coverage | Single-k exact / planned | Multi-k exact / planned | OK runs per setting |
|---:|---:|---:|---:|
| 5× | 0/15 | 0/15 | 3 |
| 10× | 0/15 | 3/15 | 11 |
| 15× | 10/15 | 10/15 | 15 |
| 20× | 10/15 | 10/15 | 15 |
| 40× | 10/15 | 10/15 | 15 |

At 10×, three inputs were recovered by multi-k but not by single-k: a gain of 20 percentage points over planned inputs, or 3/11 versus 0/11 among completed runs. Across both settings, 118/150 runs reported OK and 32 returned exit code 21; the archived logs report a histogram-related error, but its cause was not established. At 15–40×, recovery was equal. At 40×, all five 60 bp repeat cases still failed exact reconstruction with both settings.

![Missing reference k-mers](figures/05-missing-kmers.png)

*Figure 6. Mean number of distinct reference k-mers absent from reads across the 15 inputs at each depth. Source: [spades_coverage.csv](results/presentation/spades_coverage.csv), slide 20. This is a post-hoc diagnostic, not an assembler input.*

The three multi-k-only successes coincided with missing k=55 words. Smaller k-mers can preserve connections that are unavailable at larger k [3]. The observations support that interpretation, but do not establish which internal SPAdes operation caused the successes.

### 4.5 Runtime and reliability are separate outcomes

![Paired SPAdes runtime](figures/08-paired-runtime.png)

*Figure 7. Mean elapsed time by coverage, restricted to inputs where both SPAdes settings returned OK. Source: [spades_coverage.csv](results/presentation/spades_coverage.csv), slide 21.*

Across the 59 jointly completed input pairs, the original report measured means of approximately 564 ms for single-k and 1,190 ms for multi-k, or 2.11× the elapsed time. The failure profile must be reported alongside these means: 24 of the 30 planned runs at 5× and 8 of the 30 runs at 10× returned exit code 21. None of the 90 planned runs at 15–40× failed to execute. The original SPAdes logs contained the diagnostic `Invalid kmer coverage histogram, make sure that the coverage is indeed uniform`; the evidence does not establish the underlying reason for that error.

The three 10× multi-k-only successes are especially instructive:

| Repeat (bp) | Seed | Missing k=21 words | Missing k=33 words | Missing k=55 words |
|---:|---:|---:|---:|---:|
| 0 | 42 | 0 | 0 | 3 |
| 0 | 46 | 0 | 0 | 8 |
| 40 | 42 | 0 | 0 | 3 |

Their missing large-k words, despite complete smaller-k sets, are consistent with the multi-k rationale [3]. This is evidence supporting a mechanism, not a causal demonstration of a specific SPAdes internal operation. At 40×, the 60 bp repeats remained unresolved: higher depth alone cannot restore long-range context absent from the representation.

### 4.6 Independent evidence audit

I included a new, executable artifact-checking script in this submission. It checks the saved FASTA sequences against the recorded exact-match flag, contig count and longest contig length; it verifies the coverage hashes, recalculates missing k-mers, and compares the shared 20× inputs byte-for-byte. It does not rerun SPAdes or remeasure historical elapsed time.

| Check | Verified outcome |
|---|---:|
| SPAdes output metrics, repeat comparison | 70/70 |
| SPAdes output metrics, coverage comparison | 118/118 |
| Normalized contig multiset agreement, repeat comparison | 35/35 matched pairs |
| Normalized contig multiset agreement, valid coverage pairs | 48/59 |
| Missing k-mer diagnostics (three k values × 75 inputs) | 225/225 |
| Shared 20× reference/read FASTA pairs | 15/15 identical |
| Original log index | 220 SPAdes version records; 32 histogram errors |

Run `python experiments/audit_evidence.py` to reproduce the FASTA-based checks. The [audit summary](results/presentation/audit_summary.json) is a saved result of the current repository verification. The sanitized [log evidence](results/presentation/spades_log_evidence.csv) was extracted from original logs; full raw logs are omitted to avoid exposing local machine paths and usernames. This distinguishes independently recomputed metrics from historical log records.

## 5. Trade-offs and decision guide

| Situation | Candidate strategy | Why / caveat |
|---|---|---|
| Large, clean, unambiguous input | DBG | Efficient graph traversal; monitor graph size and memory |
| Shorter repeat with reads spanning unique context | Greedy overlap or appropriately chosen k | Retains useful context; greedy choices may misassemble |
| Sparse read support | Smaller k or multi-k | Can preserve connectivity; not guaranteed to resolve repeats |
| Long repeated region despite high depth | Longer reads or extra linking evidence | Depth alone may not disambiguate repeat order |
| Accuracy-sensitive production application | Established assembler plus independent quality assessment | Evaluate completeness, correctness and misassemblies, not contig count alone |

The project demonstrates a conditional decision rule rather than a universal winner. In practice, use representative reads and validate assembly quality before selecting parameters.

### Why I would not choose by a single number

The results expose four separate decision dimensions: time, memory, contiguity, and correctness. For instance, at nominal 20×, SPAdes k=55 and the team DBG k=55 both recovered 15/35 inputs exactly; SPAdes had fewer contigs on average. This supports a difference in fragmentation, not proof that the fewer contigs contain more correct sequence. A post-presentation analysis (C3) makes that distinction explicit. In a production workflow, I would evaluate alignment-based completeness and misassemblies as well as time, memory and execution success [5].

## 6. Post-presentation Q&A

The following supplementary analyses were performed after the presentation using archived inputs and the original Python implementations. They are **not** original presentation measurements. The [full English Q&A](docs/QA.md) adapts all eight sections of the actual course discussion (including the instructor’s follow-up), with each question, detailed response, evidence tables, citations, and the distinction between measured results and proposed future work.

![Supplementary Greedy coverage comparison](figures/06-qa-greedy.png)

*Figure 8. New Greedy runs on the original 75 inputs compared with the archived SPAdes outcomes. Source: [C2 results](results/supplementary/C2_greedy_coverage.csv) and [original coverage results](results/presentation/spades_coverage.csv).*

- **A4 — sequencing errors:** with no separate error correction, even 0.1% nominal substitution errors resulted in zero exact recoveries across 15 test inputs per team method. This is strict exact-match failure, not evidence of zero partial recovery.
- **C2 — lower coverage:** Greedy recovered 3/15 at 5× and 15/15 at 10–40× under these particular clean conditions. Some archived SPAdes runs failed to execute, so comparisons require care.
- **C3 — failed assemblies:** SPAdes returned fewer, longer contigs in the 20 failed cases. A conservative exact-substring diagnostic does not justify ranking overall assembly correctness.
- **C1 — read length:** at a fixed nominal 20× depth and 120 bp repeat, Greedy improved from 1/5 at 100 bp reads to 5/5 at 200 bp; team DBG fixed at k=31 did not recover these repeat cases.
- **A1, D1 and instructor — k selection:** our team DBG recovered 10/35 for each k=29,30,31. At 60 bp repeats, k=71 recovered 3/5 versus 0/5 at k=55. SPAdes 3.15.5 accepts odd k values below 128 [6]; the even-k experiment applies only to team code.
- **B2 — multiplicity:** estimate genomic multiplicity rather than copying raw read counts; even true multiplicities may leave alternative traversals [7].
- **B1 — selective hybrid:** construct a DBG and apply overlap reasoning to reads near ambiguous branches. This is a proposed extension, not a tested algorithm; read assignment and merging can add cost [8].

![Sequencing error stress test](figures/10-qa-errors.png)

*Figure 9. Supplementary exact-recovery counts across nominal base substitution rates. Source: [A4 CSV](results/supplementary/A4_team_substitution_errors.csv). No independent error correction was enabled; exact failure is not zero partial reconstruction.*

![Read length comparison](figures/09-qa-read-length.png)

*Figure 10. Supplementary Greedy results for five read lengths at nominal 20×. Source: [C1 CSV](results/supplementary/C1_team_read_length.csv). Longer reads and their placement can improve linking information.*

![Extended k sweep](figures/11-qa-k-sweep.png)

*Figure 11. Supplementary team DBG sweep at 20×; successes out of five seeds. Source: [D1 CSV](results/supplementary/D1_team_k_sweep.csv). These are custom DBG results, not new SPAdes runs.*

No new SPAdes runs, real-read experiments or significance tests were conducted for this supplementary analysis. See [supplementary provenance](results/supplementary/PROVENANCE.txt) for exact protocols.

## 7. Limitations and future work

- Synthetic 1,000 bp repeat tests and a small number of seeds limit external validity. The main study omits sequencing errors, uneven coverage, paired-end constraints and mixed orientations.
- Exact-match scoring treats near-correct and severely fragmented outputs alike; orientation handling differs between team and SPAdes methods. Use alignment-based metrics such as genome fraction and misassemblies in future work [5].
- The distinct-edge team DBG discards genomic multiplicity and read-path information. Explore frequency estimates and read-constrained traversal [7].
- Run larger odd SPAdes k values, and test error correction on real public reads from [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra). Keep the same inputs, execution settings and error reporting.
- Evaluate selective overlap repair and true multiplicity as controlled algorithm extensions. Include elapsed time and comparable memory measures.

## 8. Reproducibility

```text
genome-assembly-benchmark/
├── README.md
├── requirements.txt
├── experiments/            # Original benchmark and supplementary scripts
├── figures/                # Eleven plots derived from CSV measurements
├── results/
│   ├── presentation/       # Archived CSVs, environment, matched FASTA archive
│   └── supplementary/      # Post-presentation analyses and provenance
└── docs/
    ├── REPRODUCIBILITY.md
    ├── QA.md
    ├── PROJECT_HISTORY.md
    └── INDIVIDUAL_CONTRIBUTION.md
```

From the repository root, use Python 3.13 (the archived Python version is 3.13.5):

```bash
python -m pip install -r requirements.txt
python experiments/baseline.py --demo
python experiments/plot_results.py
python experiments/audit_evidence.py
```

The figures can be regenerated without SPAdes. To repeat the external assembler experiment, install SPAdes 3.15.5 separately on Linux/WSL and verify `spades.py --version`. See [reproducibility instructions](docs/REPRODUCIBILITY.md) for run commands, data extraction, separate output paths and known limitations.

**Attribution and AI disclosure:** This is an individual submission based on a shared course project. The author led the substantive research and technical workflow as described above. The recorded presentation includes a team member’s narration contribution. Generative AI supported literature discovery, implementation and debugging, experiment scripting/analysis, slide preparation, and documentation. The original student-executed SPAdes runs on Ubuntu are distinct from later AI-assisted Python analyses and the current artifact audit. I do not claim that AI-assisted code or analysis was independently produced without assistance. No project license is assigned pending the contributors’ consent. See [contribution statement](docs/INDIVIDUAL_CONTRIBUTION.md).

## 9. References

1. Li, H. & Durbin, R. (2024). *Genome assembly in the telomere-to-telomere era*. Nature Reviews Genetics. [DOI](https://doi.org/10.1038/s41576-024-00718-w).
2. Compeau, P. E. C., Pevzner, P. A. & Tesler, G. (2011). *How to apply de Bruijn graphs to genome assembly*. Nature Biotechnology. [DOI](https://doi.org/10.1038/nbt.2023).
3. Bankevich, A. et al. (2012). *SPAdes: A New Genome Assembly Algorithm and Its Applications to Single-Cell Sequencing*. Journal of Computational Biology. [DOI](https://doi.org/10.1089/cmb.2012.0021) · [Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3342519/).
4. SPAdes Assembly Toolkit. *Tips on the parameters*. [Official documentation](https://ablab.github.io/spades/datatypes.html).
5. Gurevich, A. et al. (2013). *QUAST: Quality assessment tool for genome assemblies*. Bioinformatics. [Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3624806/).
6. SPAdes 3.15.5. *Manual*. [Version-specific documentation mirror](https://gensoft.pasteur.fr/docs/SPAdes/3.15.5/manual.html).
7. Pevzner, P. A., Tang, H. & Waterman, M. S. (2001). *An Eulerian path approach to DNA fragment assembly*. PNAS. [Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC55524/).
8. Antipov, D. et al. (2016). *hybridSPAdes: an algorithm for hybrid assembly of short and long reads*. Bioinformatics. [DOI](https://doi.org/10.1093/bioinformatics/btv688). This is related graph/path evidence, not the exact selective Greedy method proposed here.
9. Team D-2 (2026). *Genome assembly from short DNA reads*. DCCS 309 course presentation. [Video](https://www.youtube.com/watch?v=PXLe-Oj0Bms). Original slide numbers are cited with each figure; supporting measurements are included in `results/presentation/`.
