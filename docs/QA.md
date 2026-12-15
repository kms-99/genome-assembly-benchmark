# Post-Presentation Technical Q&A

[Back to the main technical blog](../README.md) · [Reproducibility guide](REPRODUCIBILITY.md) · [Presentation video](https://www.youtube.com/watch?v=PXLe-Oj0Bms)

This document is an English adaptation of the eight Q&A sections posted in the course discussion on December 6–7, 2026. The instructor's follow-up is included with D1. Questions are attributed to team identifiers only; personal identifiers and LMS metadata are omitted. The wording is adapted for a public technical audience rather than reproduced verbatim. We distinguish original measurements, AI-assisted supplementary experiments, literature-supported reasoning, and untested proposals. Exact recovery means the strict reference-match criterion described in the main blog, not partial reconstruction accuracy.

## Contents

| Discussion | Topic | Evidence status |
|---|---|---|
| [A4](#1-a4--sequencing-errors-and-real-dna) | Sequencing errors and real DNA | New Python experiment |
| [C2](#2-c2--greedy-under-low-coverage) | Greedy at low coverage | New Python runs on archived inputs |
| [C3](#3-c3--evaluating-incomplete-assemblies) | Partial assembly quality | Additional analysis of archived cases |
| [C1](#4-c1--read-length-and-repeat-resolution) | Read length | New Python experiment |
| [A1](#5-a1--increasing-the-maximum-k) | Maximum k in multi-k assembly | Team DBG experiment; SPAdes extension untested |
| [D1 / Instructor](#6-d1-and-instructor--parameter-selection-and-k30) | Parameter selection and k=30 | Documentation and new team DBG experiment |
| [B2](#7-b2--edge-multiplicity-and-eulerian-ambiguity) | Multiplicity and Eulerian ambiguity | Original results and literature; proposal untested |
| [B1](#8-b1--combining-dbg-and-greedy-overlap) | Selective overlap repair | Original results and literature; proposal untested |

## 1. A4 — Sequencing errors and real DNA

### Question

The original experiment did not introduce errors that can occur during DNA sequencing. Would the results change if real DNA data were used?

### Answer

Yes, they could. Error-free synthetic DNA allowed us to isolate the effects of repeat length, k-mer size, and coverage. Actual reads may contain substitutions, insertions or deletions. For example, a single substitution in `ATGCTA` producing `ATGATA` changes three of its four 3-mer positions:

| Original read | Altered read |
|---|---|
| ATG, TGC, GCT, CTA | ATG, TGA, GAT, ATA |

A substitution can create spurious graph edges or branches and disrupt exact overlaps. We tested substitutions on 15 archived inputs with a 1,000 bp reference, 100 bp reads, nominal 20× coverage, repeat lengths of 0, 40 and 60 bp, and five seeds per repeat condition. No independent error correction was applied.

### Supplementary results

| Nominal substitution rate | Greedy | Team DBG (k=31) | Team DBG (k=55) |
|---:|---:|---:|---:|
| 0% | 15/15 | 5/15 | 10/15 |
| 0.1% | 0/15 | 0/15 | 0/15 |
| 0.5% | 0/15 | 0/15 | 0/15 |
| 1% | 0/15 | 0/15 | 0/15 |
| 2% | 0/15 | 0/15 | 0/15 |
| 5% | 0/15 | 0/15 | 0/15 |

Even 0.1% nominal substitution errors eliminated exact recovery in this small test. This does **not** mean that no DNA was recovered. Nor does it establish the error tolerance of SPAdes. The archived SPAdes experiments used `--only-assembler`, skipping its separate read-error-correction stage. Future experiments should distinguish correction-enabled and correction-disabled runs and use representative real reads.

![Substitution-error results](../figures/10-qa-errors.png)

*Source: supplementary A4 CSV; strict exact-match counts.*

**Evidence:** presentation slides 10 and 22; [supplementary CSV](../results/supplementary/A4_team_substitution_errors.csv); [Compeau et al. (2011)](https://doi.org/10.1038/nbt.2023); [SPAdes paper](https://doi.org/10.1089/cmb.2012.0021); [SPAdes 3.15.5 manual](https://gensoft.pasteur.fr/docs/SPAdes/3.15.5/manual.html); [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra).

## 2. C2 — Greedy under low coverage

### Question

On slide 12, Greedy achieved 5/5 exact recoveries up to 80 bp repeats, whereas SPAdes on slide 17 achieved 0/5 at repeats of 60 bp or longer. Greedy was not included in the subsequent coverage experiment. Would Greedy still outperform SPAdes under lower coverage?

### Answer

The original follow-up concentrated on whether multi-k SPAdes could improve over single-k when the amount of observed sequence information decreases. We therefore added Greedy to the same 75 archived coverage inputs, keeping the 1,000 bp reference, 100 bp reads, no added errors, repeat lengths 0, 40 and 60 bp, and five seeds per condition.

| Nominal coverage | Greedy (new) | SPAdes single-k (archived) | SPAdes multi-k (archived) |
|---:|---:|---:|---:|
| 5× | 3/15 | 0/15 | 0/15 |
| 10× | 15/15 | 0/15 | 3/15 |
| 15× | 15/15 | 10/15 | 10/15 |
| 20× | 15/15 | 10/15 | 10/15 |
| 40× | 15/15 | 10/15 | 10/15 |

Greedy's repeat-specific results:

| Coverage | 0 bp | 40 bp | 60 bp |
|---:|---:|---:|---:|
| 5× | 1/5 | 1/5 | 1/5 |
| 10× | 5/5 | 5/5 | 5/5 |
| 15× | 5/5 | 5/5 | 5/5 |
| 20× | 5/5 | 5/5 | 5/5 |
| 40× | 5/5 | 5/5 | 5/5 |

![Greedy versus archived SPAdes coverage results](../figures/06-qa-greedy.png)

*Figure Q1. Exact recovery on the 75 matched inputs; the Greedy runs are supplementary and SPAdes results are archived.*

Read-level overlaps may retain context beyond the short k-mer representation used by the team DBG. However, SPAdes is not identical to that implementation; some archived SPAdes runs at low coverage also ended with execution errors. The results show higher observed exact recovery for Greedy in these specific clean, small-scale conditions, not general superiority on real sequencing data.

**Evidence:** presentation slides 12, 17–20 and 27; [Greedy CSV](../results/supplementary/C2_greedy_coverage.csv); [archived SPAdes coverage CSV](../results/presentation/spades_coverage.csv); [team implementation](../experiments/baseline.py).

## 3. C3 — Evaluating incomplete assemblies

### Question

At k=55, the team DBG and SPAdes both recovered 15 of 35 inputs exactly, but their average contig counts differed. How were the remaining 20 failed inputs evaluated, and what did the difference in contig counts mean?

The team clarified that the question concerned interpretation of the original results, rather than a request for a complex new experiment.

### Answer

Exact reference recovery was our primary metric. Contig count was a secondary indicator of fragmentation. A small number of contigs may indicate greater continuity but does not guarantee that the sequences are correct; an incorrect join can also create a long contig.

The original results were:

| Method | Exact recovery | Mean contig count |
|---|---:|---:|
| Team DBG k=55 | 15/35 | 5.06 |
| SPAdes single-k | 15/35 | 2.11 |
| SPAdes multi-k | 15/35 | 2.11 |

To support the interpretation, we separately examined the 20 common failure cases (repeat lengths 60, 80, 120 and 150 bp; five seeds each).

| Metric | Team DBG55 | Archived SPAdes55 |
|---|---:|---:|
| Inputs | 20 | 20 |
| Exact recovery | 0/20 | 0/20 |
| Mean contig count | 8.10 | 2.95 |
| Mean longest contig | 318.3 bp | 487.7 bp |
| Reference positions covered by uniquely placed exact full contigs (mean) | 94.31% | 55.46% |

The last diagnostic counts the union of reference positions covered by contigs that match exactly over their entire length at a unique placement, allowing reverse complements. Overlaps are counted once. It excludes partial matches and ambiguously placed repeats and is **not** an alignment-based genome fraction or a general accuracy score. SPAdes returned fewer and longer contigs on these cases, whereas the team DBG covered more reference positions under this restrictive diagnostic. This illustrates why continuity and correctness must be evaluated separately.

Our interpretation of the original contig-count difference is therefore a difference in fragmentation, not proof of superior reconstruction accuracy. QUAST offers a broader framework including genome fraction and misassemblies, which would be useful for future alignment-based evaluation. QUAST itself was not run for this diagnostic.

**Evidence:** presentation slide 25; [archived matched FASTA](../results/presentation/matched_fasta.zip); [partial assembly CSV](../results/supplementary/C3_partial_exact_contig_matches.csv); [Gurevich et al., QUAST (2013)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3624806/).

## 4. C1 — Read length and repeat resolution

### Question

If the repeat length is held fixed and only read length is changed, can previously unresolved repeats become recoverable? Would the boundary between successful and failed reconstruction shift, and had this already been tested?

### Answer

A read contained entirely inside a repeat may not distinguish its genomic location. Reads that bridge the repeat and include its surrounding sequence can provide additional linking information. The original main repeat experiment used a fixed 100 bp read length; we did not locate a systematic archived experiment varying only read length at fixed nominal depth and repeat length.

We therefore added an experiment on 1,000 bp synthetic references with four repeat copies and five seeds per condition. Read counts were adjusted to keep nominal depth at 20×:

| Read length (bp) | Read count | Nominal depth |
|---:|---:|---:|
| 50 | 400 | 20× |
| 80 | 250 | 20× |
| 100 | 200 | 20× |
| 125 | 160 | 20× |
| 200 | 100 | 20× |

| Repeat length | Read 50 bp | Read 80 bp | Read 100 bp | Read 125 bp | Read 200 bp |
|---:|---:|---:|---:|---:|---:|
| 60 bp | 0/5 | 5/5 | 5/5 | 5/5 | 5/5 |
| 80 bp | 0/5 | 0/5 | 5/5 | 5/5 | 5/5 |
| 120 bp | 0/5 | 0/5 | 1/5 | 3/5 | 5/5 |

*Table: supplementary Greedy exact recovery.*

At a 120 bp repeat, increasing read length from 100 to 200 bp raised Greedy recovery from 1/5 to 5/5. At an 80 bp repeat, 80 bp reads achieved 0/5 whereas 100 bp reads achieved 5/5. Team DBG with fixed k=31 achieved no exact recovery for the tested 60, 80 and 120 bp repeats at any of these read lengths. Longer reads helped the tested overlap method, but not the fixed-k distinct-edge graph. The boundary is not determined by read length alone; placement, flanking context, coverage, and retained algorithmic information also matter.

![Read-length results](../figures/09-qa-read-length.png)

*Source: supplementary C1 CSV; Greedy results at nominal 20×.*

**Evidence:** presentation slides 10–13; [read-length CSV](../results/supplementary/C1_team_read_length.csv); [Li & Durbin (2024)](https://doi.org/10.1038/s41576-024-00718-w).

## 5. A1 — Increasing the maximum k

### Question

Could the unchanged multi-k recovery despite higher runtime be explained by the relatively small maximum k of 55? Would increasing maximum k improve performance, and is a further experiment planned?

### Answer

The original matched SPAdes comparison used single-k 55 versus multi-k 21, 33, 55 to isolate the effect of using multiple k values while holding the maximum fixed. A maximum of 55 may limit repeat resolution, but a higher k can also reduce k-mer support. To investigate that trade-off, we extended the team DBG sweep on the 35 original 20× inputs.

| Repeat length | k=55 | k=61 | k=71 | k=77 | k=91 |
|---:|---:|---:|---:|---:|---:|
| 0 bp | 5/5 | 5/5 | 3/5 | 1/5 | 0/5 |
| 20 bp | 5/5 | 5/5 | 3/5 | 1/5 | 0/5 |
| 40 bp | 5/5 | 5/5 | 3/5 | 1/5 | 0/5 |
| 60 bp | 0/5 | 0/5 | 3/5 | 1/5 | 0/5 |
| 80 bp | 0/5 | 0/5 | 0/5 | 0/5 | 0/5 |
| 120 bp | 0/5 | 0/5 | 0/5 | 0/5 | 0/5 |
| 150 bp | 0/5 | 0/5 | 0/5 | 0/5 | 0/5 |

At 60 bp repeats, k=71 achieved 3/5 while k=55 achieved 0/5. At k=91 even the no-repeat inputs failed. For a 100 bp read, the number of k-mer positions is 100−k+1: 46 at k=55, 30 at k=71, 24 at k=77 and 10 at k=91. This illustrates the competing effects of longer sequence context and reduced sampling support.

The SPAdes paper discusses the balance between small-k connectivity and large-k repeat resolution. However, these supplementary runs used the team DBG, **not SPAdes**. The following are proposed matched SPAdes settings, not measured results:

| Condition | Single-k | Multi-k |
|---|---|---|
| Original | 55 | 21, 33, 55 |
| Proposed 1 | 71 | 21, 33, 55, 71 |
| Proposed 2 | 77 | 21, 33, 55, 77 |
| Proposed 3 | 91 | 21, 33, 55, 77, 91 |

A future comparison should measure exact recovery, errors, runtime and memory with identical inputs and execution settings. Increasing maximum k is a plausible improvement, not a guaranteed one.

**Evidence:** presentation slides 12–17; [k-sweep CSV](../results/supplementary/D1_team_k_sweep.csv); [SPAdes paper, Section 3.3](https://pmc.ncbi.nlm.nih.gov/articles/PMC3342519/); [parameter guide](https://ablab.github.io/spades/datatypes.html).

## 6. D1 and instructor — Parameter selection and k=30

### Questions

**D1:** Why did the team use k=21, 33 and 55 rather than regularly spaced values such as 20, 30 and 40?

**Instructor (follow-up):** What happens if k is set to 30?

### Answer

The SPAdes parameter guide lists 21, 33 and 55 as defaults for 100 bp reads, matching our chosen read length. We used these settings for comparison rather than asserting that they were globally optimal. Applying the same values to the team DBG enabled a matched parameter comparison. The archived SPAdes version, 3.15.5, requires odd k values below 128; the team implementation accepts even k values. Thus k=30 can be tested in team code, but not as a valid SPAdes 3.15.5 parameter.

We compared k=29, 30 and 31 using the same 35 archived 20× inputs.

| Repeat length | k=29 | k=30 | k=31 |
|---:|---:|---:|---:|
| 0 bp | 5/5 | 5/5 | 5/5 |
| 20 bp | 5/5 | 5/5 | 5/5 |
| 40 bp | 0/5 | 0/5 | 0/5 |
| 60 bp | 0/5 | 0/5 | 0/5 |
| 80 bp | 0/5 | 0/5 | 0/5 |
| 120 bp | 0/5 | 0/5 | 0/5 |
| 150 bp | 0/5 | 0/5 | 0/5 |
| **Total** | **10/35** | **10/35** | **10/35** |

The three values yielded the same exact-recovery count in this experiment. This is not evidence that neighboring k values are always equivalent. At k=30 and 40 bp repeats, all distinct reference k-mers were observed, but the graph still had a mean of 4.4 branch nodes. The result is consistent with the repeat-ambiguity explanation. The selected defaults remain experimental controls, not proven optimal parameters.

**Evidence:** presentation slides 15–17; [k-sweep CSV](../results/supplementary/D1_team_k_sweep.csv); [SPAdes parameter guide](https://ablab.github.io/spades/datatypes.html); [version 3.15.5 manual](https://gensoft.pasteur.fr/docs/SPAdes/3.15.5/manual.html).

## 7. B2 — Edge multiplicity and Eulerian ambiguity

### Question

Slide 9 explains that the team DBG stores one edge for each distinct k-mer, losing repeat multiplicity. If k-mer frequencies observed in reads were used to estimate multiplicities and annotate the edges, could the k=31, 40 bp repeat case be recovered? Or could multiple Eulerian paths still make exact reconstruction difficult even with known multiplicities?

### Answer

Estimating genomic multiplicities and retaining them could improve our simplified distinct-edge graph. However, read counts are not genomic copy counts: a k-mer occurring twice in the reference could appear 40 times in reads if each copy were sampled 20 times. Coverage and local sampling variation must be considered. Even perfectly known multiplicities constrain how many times edges are traversed, not necessarily the order of traversal. Distinct Eulerian paths may spell different DNA sequences.

The original graph diagnostics for 40 bp repeats illustrate this issue:

| Metric | k=31 | k=51 |
|---|---:|---:|
| Mean weakly connected components | 1.0 | 1.0 |
| Mean branch nodes | 4.4 | 0.0 |
| Mean missing distinct reference k-mers | 0.0 | 0.0 |
| Exact recovery | 0/5 | 5/5 |

At k=31, the graph was connected and had no missing distinct reference k-mers, yet exact recovery failed. At k=51 the repeat was resolved in the five tested cases. This supports the need for disambiguation, not proof that correct multiplicity alone would fail in every case.

Pevzner et al. (2001) discuss exploiting read-path constraints in the Eulerian framework. A useful follow-up would compare the distinct-edge baseline, estimated genomic multiplicity, oracle multiplicity (diagnostic only, since de novo assembly cannot access the reference), and read-path-constrained traversal. No multiplicity-aware algorithm was implemented or benchmarked in this project.

**Evidence:** presentation slides 9, 12–14; [archived repeat CSV](../results/presentation/repeat.csv); [Pevzner, Tang & Waterman (2001)](https://pmc.ncbi.nlm.nih.gov/articles/PMC55524/).

## 8. B1 — Combining DBG and Greedy Overlap

### Question

DBG was faster, but Greedy recovered more inputs at longer repeat lengths. Could the graph first reconstruct non-branching regions, with Greedy Overlap applied selectively only where repeats cause branches? Would this reduce computational cost and improve reconstruction, and what structural limitations would remain?

### Answer

This is a plausible extension that combines the two complementary strengths demonstrated in the original experiments:

| Original benchmark condition | Greedy | Team DBG k=31 |
|---|---:|---:|
| 10,000 bp clean scaling case, mean runtime | 2,986 ms | 45.9 ms |
| 40 bp repeat, exact recovery | 5/5 | 0/5 |
| 60 bp repeat, exact recovery | 5/5 | 0/5 |
| 80 bp repeat, exact recovery | 5/5 | 0/5 |

A proposed pipeline is to:

1. Construct a DBG from all reads.
2. Extract non-branching contigs.
3. Detect ambiguous branches and retrieve reads linked to each region and its flanking context.
4. Apply overlap reasoning to these local candidates.
5. Merge a proposed repair only when supporting evidence justifies it; otherwise retain the ambiguity.

```mermaid
flowchart TD
    A[Reads] --> B[Build DBG]
    B --> C[Extract non-branching contigs]
    B --> D[Identify ambiguous branches]
    D --> E[Retrieve reads with flanking context]
    E --> F[Local Greedy Overlap]
    F --> G{Sufficient linking evidence?}
    G -->|Yes| H[Integrate supported repair]
    G -->|No| I[Retain unresolved region]
    C --> J[Assembly output]
    H --> J
    I --> J
```

*Conceptual workflow, not an implemented algorithm.*

Restricting overlap comparisons to local candidates could reduce the number of pairwise checks. However, repeats make read assignment ambiguous; Greedy can make locally attractive but globally incorrect joins; identifying branches, retrieving reads and integrating repairs introduces overhead; and no algorithmic combination can guarantee resolution when the reads lack sufficient distinguishing context. If much of the graph is ambiguous, local repair may not reduce the total cost.

Antipov et al.'s hybridSPAdes (2016) uses long-read path information in a graph built from short reads. It provides a related precedent for combining graph and additional read evidence, but it is not the selective Greedy algorithm proposed in this question.

The proposed combination is a promising research direction. Its runtime and accuracy benefits remain hypotheses: the team did not implement or benchmark the hybrid method.

**Evidence:** presentation slides 8–14; [archived scaling CSV](../results/presentation/scale.csv); [archived repeat CSV](../results/presentation/repeat.csv); [hybridSPAdes](https://doi.org/10.1093/bioinformatics/btv688); [SPAdes paper](https://doi.org/10.1089/cmb.2012.0021).

## Closing notes

The discussion prompted five supplementary analyses, clarified parameter selection, and identified two algorithmic extensions. The new measurements are based on clean synthetic inputs or controlled substitutions and team Python code; no new SPAdes runs, actual biological read experiments, or statistical significance tests were performed. The original archived SPAdes results and AI-assisted supplementary analyses are distinguished throughout. See the [supplementary protocols](../results/supplementary/PROVENANCE.txt) and [reproducibility guide](REPRODUCIBILITY.md) for details.
