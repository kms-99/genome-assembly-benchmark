# Project history: from an initial comparison to a controlled benchmark

[Back to the technical blog](../README.md) · [Individual contribution](INDIVIDUAL_CONTRIBUTION.md) · [Q&A](QA.md)

This is an English research-process record derived from the original proposal, team presentation, archived experiment outputs, and the subsequent course discussion. The ordering is supported by the project records; approximate phases are used rather than inventing exact dates. Earlier reported demo results are kept separate from later archived benchmarks because their settings and measurement protocols differ.

| Phase | Work and result | Why the next experiment was necessary |
|---|---|---|
| Initial proposal | Compare naive overlap search and graph-based genome assembly on matched synthetic reads. Evaluate recovery, runtime, memory, and scalability. | Need a working baseline and a reproducible input generator. |
| Small demonstration | Test 120, 240, and 480 bp references; Greedy and DBG recover the six outputs exactly in the original team report. | The small, clean inputs do not expose repeat ambiguity or scaling limits. |
| Exhaustive baseline | Separate factorial enumeration from the heap-based Greedy heuristic. A later cutoff demonstration uses a five-second process budget. | Need to distinguish computational infeasibility from an incorrect reconstruction. |
| Expanded scaling benchmark | Test 500–10,000 bp at nominal 20× on three seeds. At 10,000 bp, DBG is 65× faster and uses more traced Python memory. | A clean-input speed advantage does not establish repeat-resolution quality. |
| Repeat challenge | Insert four identical repeat regions into 1,000 bp references; vary length and k. Collect connectivity, branching, and missing-k-mer diagnostics. | Smaller k preserves observed words but can lose repeat context; larger k may fragment the graph. |
| Literature-based SPAdes comparison | Compare fixed k=55 versus k=21,33,55 at 20× on 35 shared inputs; 175 recorded results including the custom DBG runs. Both SPAdes settings recover 15/35 with identical normalized contig outputs, but multi-k takes 2.14× as long. | Equal results at 20× do not answer whether smaller k matters when read evidence is sparse. |
| Coverage follow-up | Vary depth from 5× to 40× on 75 matched inputs. Multi-k improves exact recovery at 10×; record 32 execution failures and examine missing reference k-mers. | Need to separate the observed recovery gain from execution reliability and unproven internal causation. |
| Final presentation | Report algorithm trade-offs, negative and positive findings, limitations, and source evidence. | Peer questions identify additional tests and alternative algorithm designs. |
| December 6–7 discussion | Respond to A4, C2, C3, C1, A1, D1 and the instructor, B2 and B1; conduct AI-assisted Python follow-up tests and literature review. | Identify practical limits, alternative metrics, edge multiplicity, and selective overlap repair. |
| Individual repository | Prepare the English technical blog, source-linked plots, supplementary Q&A, and verification scripts. | Provide a reproducible individual account rather than a collection of disconnected slides. |

## Early demonstration (original team-reported measurements)

| DNA length (bp) | Reads | Greedy (ms) | DBG (ms) | Greedy memory (KiB) | DBG memory (KiB) |
|---:|---:|---:|---:|---:|---:|
| 120 | 8 | 4.225 | 1.733 | 0.8 | 72.9 |
| 240 | 18 | 55.167 | 2.447 | 1.3 | 123.5 |
| 480 | 38 | 500.792 | 3.360 | 2.8 | 296.6 |

Source: original presentation, slide 33. All six results were reported as exact. These early measurements are not merged with the final archived scaling data because the input and measurement conditions are different. The later benchmark, not this preliminary table, is the basis for the main scalability claim.

## Factorial cutoff (separate demonstration)

| Reads | Possible orders | Exhaustive elapsed / status | Greedy | DBG |
|---:|---:|---|---:|---:|
| 9 | 362,880 | 225.211 ms / exact | 0.078 ms | 0.261 ms |
| 10 | 3,628,800 | 2,382.485 ms / exact | 0.084 ms | 0.190 ms |
| 11 | 39,916,800 | Timeout (5 s budget) | 0.099 ms | 0.278 ms |

Source: [cutoff_results.csv](../results/presentation/cutoff_results.csv), presentation slide 34. One run per method and size, 16 bp reads with stride 8, Greedy minimum overlap 4, DBG k=9. The timeout includes process launch; successful measured assembly times exclude it. This does not establish a general upper bound on exhaustive input size.

## How the research questions evolved

The project started as a speed comparison but became a study of **when** a particular representation fails. The observed gap between connected graphs and exact recovery motivated the repeat-length and k experiments. The negative result of the first SPAdes comparison motivated a controlled depth sweep; the positive result at 10× was then examined against missing-k-mer diagnostics. The Q&A exposed further boundaries of the simplified model, including sequencing error sensitivity and the absence of read-path and edge-multiplicity information.

The complete original and supplementary results are explained in the [main article](../README.md) and [technical Q&A](QA.md). The original presentation is available at [YouTube](https://www.youtube.com/watch?v=PXLe-Oj0Bms). The separate [reproducibility guide](REPRODUCIBILITY.md) documents how to run the included implementations and verify the archived evidence.
