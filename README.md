# Genome assembly from short reads: when does a faster algorithm recover the right sequence?

**DCCS 309 Algorithms · Individual portfolio · 김영도 · Group D-2**

[Watch the D-2 presentation on YouTube](https://youtu.be/PXLe-Oj0Bms) · [View the final presentation slides](sources/d2-final-presentation.pdf)

On our 10,000-base test, a de Bruijn graph reconstructed the reference in **45.92 ms**. Greedy overlap merging took **2,985.93 ms** to reach the same answer. Change the input to a 1,000-base reference with 80-base repeats, however, and greedy recovered the reference in **5 of 5 trials**. Every fixed-*k* graph we tested missed it in all five. What changed was the information each algorithm could use to join fragments. [D-2, slides 10–13 and 28](sources/d2-final-presentation.pdf#page=10)

## The problem: which fragment comes next?

A short read is a fragment whose original position is unknown. In *de novo* assembly, the algorithm receives the shuffled reads and tries to spell a longer, contiguous sequence (a *contig*). For example, the suffix of `ACCTG` matches the prefix of `CTGTT` at `CTG`. Joining the two gives `ACCTGTT`. If the reference contains several copies of `CTG`, that overlap alone cannot identify which copy the fragments came from. We kept the synthetic reference for scoring and gave each competing method the same reads within a comparison. [D-2, slides 2, 5 and 8](sources/d2-final-presentation.pdf#page=5)

| Approach | Decision made by the algorithm | What that decision costs |
| --- | --- | --- |
| Exhaustive overlap search | Score every ordering of the reads and select one with the highest overlap score. | With 11 reads there are 39,916,800 orders. In our one-run demonstration, exhaustive search reached the five-second cutoff. |
| Greedy overlap | Merge the available pair with the longest suffix–prefix overlap. The scaling benchmark uses a heap to retrieve candidates. | Whole reads retain context across repeats. Initial pair comparisons grow quadratically in read count, and an early choice can commit the output to the wrong join. |
| Fixed-*k* de Bruijn graph (DBG) | Turn each distinct length-*k* word into an edge from its prefix to its suffix, each of length *k* − 1. Follow an Eulerian trail when possible. | Traversal takes O(V + E) once the graph exists. Building the graph takes additional time and memory. Keeping a single edge per distinct word loses repeat-copy counts. |

The larger team implementation can return non-branching contigs when a full trail is unavailable. The small demo below tests exact recovery on deliberately unambiguous inputs. [D-2, slides 7–9, 29 and 34](sources/d2-final-presentation.pdf#page=7) · [Compeau et al., 2011](https://doi.org/10.1038/nbt.2023)

## 1. Start with a demo where the answer is known

The original demo uses 36-base reads sampled every 12 bases and sets *k* to 13. Its generator selects a reference with unique 12-base words. This makes it a useful correctness check before introducing repeats. All six outputs matched their references. At 38 reads, the demo's greedy implementation took **500.792 ms**, compared with **3.360 ms** for the graph. It rescans all fragment pairs after each merge, so its timings belong to a separate series from the heap-based benchmark in Figure 2.

![Figure 1. Both methods recovered the reference for 8, 18 and 38 reads. Greedy runtime rose more steeply.](figures/demo.png)

*Figure 1. One archived run per method and size. The vertical axis uses a logarithmic scale. Traced allocation tracking was active during this demo's timing.* [Original measurement code](demo/genome_assembly_compare.py) · [Original six-row CSV](data/comparison_results.csv) · [D-2, slide 33](sources/d2-final-presentation.pdf#page=33)

## 2. What did the graph's speed cost?

For the scaling test, we held nominal coverage at 20×, used 100-base reads and set *k* to 31. The team varied reference length from 500 to 10,000 bases and used three seeds per size. At 10,000 bases, both methods recovered the reference in all three trials. The ratio of their mean runtimes was **2,985.93 / 45.92 ≈ 65.0**. The graph used **6,312 KiB** of peak traced Python allocations, compared with **4,886 KiB** for greedy. That memory measurement came from a separate first-seed run.

![Figure 2. Mean runtime increases from 6.87 to 2985.93 milliseconds for greedy and from 1.79 to 45.92 milliseconds for DBG.](figures/scaling.png)

*Figure 2. Mean elapsed time across three seeds, with bars for one sample standard deviation. Both axes use logarithmic scales.* [Plotted values](data/scaling.csv) · [D-2, slides 11 and 28](sources/d2-final-presentation.pdf#page=28)

## 3. Why does increasing k sometimes help and sometimes hurt?

The repeat test held the reference at 1,000 bases and used 200 reads of 100 bases each. Four regions of the reference contained the same segment. Figure 3 counts exact forward matches of the longest returned sequence across five seeds per cell.

![Figure 3. Exact recoveries out of five across seven repeat lengths for greedy and four fixed-k graphs.](figures/repeats.png)

*Figure 3. Each cell shows successful full reconstructions divided by trials.* [Plotted values](data/repeats.csv) · [D-2, slides 12–13](sources/d2-final-presentation.pdf#page=12)

At a **40-base repeat**, changing *k* from 31 to 51 moved exact recovery from **0/5 to 5/5**. Both graphs had one connected component on average. The average number of branch nodes fell from **4.4 to zero**. A longer word could include distinctive sequence next to the repeat, giving the traversal enough context to choose a join.

A larger *k* also demands more evidence per edge. A 100-base read contains **70** length-31 words but only **10** length-91 words. Even with **zero inserted repeats**, the *k* = 91 graph averaged **20.4 components** and **92.4 missing reference words**. Recovery was **0/5**. Greedy had the best record on the 80-base repeats, but its result fell to **1/5 at 120 bases** and **0/5 at 150 bases**. [D-2, slides 12–13 and 29](sources/d2-final-presentation.pdf#page=13)

## 4. Was it worth running SPAdes with multiple k values?

We compared SPAdes v3.15.5 at a single *k* of 55 with an iterative schedule of 21, 33 and 55. The published algorithm motivates using shorter words to retain connections and longer words to resolve some repeats. We tested whether that reasoning predicted a measurable advantage on our matched inputs. [Bankevich et al., 2012](https://doi.org/10.1089/cmb.2012.0021) · [D-2, slides 15–18](sources/d2-final-presentation.pdf#page=15)

| Matched comparison | Single-*k* | Multi-*k* | What the comparison establishes |
| --- | ---: | ---: | --- |
| 20× coverage, seven repeat lengths | 15/35 exact | 15/35 exact | The normalized contig sets matched for every input. Mean elapsed time was 584 vs. 1,250 ms. |
| 10× coverage, three repeat lengths | 0/15 exact | 3/15 exact | Multi-*k* recovered two additional no-repeat inputs and one 40-base-repeat input. |
| 15×, 20× and 40×, three repeat lengths | 10/15 at each depth | 10/15 at each depth | The 60-base-repeat cases accounted for all five misses at each depth. |

![Figure 4. Single-k and multi-k exact recoveries were tied at all depths except 10x, where multi-k recovered three additional references.](figures/coverage.png)

*Figure 4. Each depth includes 15 planned inputs per setting. Execution errors stay in the denominator. At 10×, 11 of the 15 completed per setting, giving 0/11 versus 3/11 among completed runs.* [Counts by depth, repeat and execution status](data/coverage.csv) · [D-2, slides 17–21 and 27](sources/d2-final-presentation.pdf#page=27)

Across the follow-up study, both settings completed on **59 matched inputs**. On those inputs, mean elapsed time was **564 ms** for single-*k* and **1,190 ms** for multi-*k*, including launch and file I/O. All 32 failed runs reported a coverage-histogram error. The logs identify the failure point, but leave its underlying cause open. Greedy was absent from the depth experiment, so its strong result in the 80-base repeat test cannot answer how it would perform at 10×. [D-2, slides 18–22 and 32](sources/d2-final-presentation.pdf#page=21)

## What I would choose from these results

For the clean scaling case, I would use the fixed-*k* graph when elapsed time is the priority and the extra traced memory fits. For the 80-base-repeat case, I would use greedy because it recovered all five references. At 10×, multi-*k* was worth the additional time for three inputs. At 20×, the larger repeat sweep returned identical contig sets, so single-*k* gave the same measured output at a lower cost.

These conclusions cover synthetic, forward-oriented, single-end reads with no added sequencing errors. The team methods checked the longest output against the forward reference. The SPAdes checks accepted either orientation. An exact-match score also hides partial success. To test the low-depth question raised above, I would run greedy on the same 75 coverage inputs and report both exact recovery and the fraction of the reference covered by its contigs.

## Reproduce the figures

The original small-demo program and its archived output accompany Figure 1. Run the demo from its own directory to write a fresh CSV beside the script. The archived measurements in `data/` are kept separately. Runtime will depend on the machine.

```bash
cd demo
python genome_assembly_compare.py
cd ..
```

From the repository root, install Matplotlib and redraw all four figures. Figures 2–4 use tables transcribed from the team's final presentation. The CSV links in their captions identify the inputs to each plot.

```bash
python -m pip install matplotlib
python scripts/plot_results.py
```

## Sources and attribution

1. DCCS 309 Group D-2. *Genome Assembly from Short DNA Reads*. Final project presentation, 2026. Source of the team measurements, diagnostics and experimental conditions. [Presentation PDF](sources/d2-final-presentation.pdf)
2. Compeau, P. E. C., Pevzner, P. A. and Tesler, G. (2011). How to apply de Bruijn graphs to genome assembly. *Nature Biotechnology*, 29, 987–991. [DOI](https://doi.org/10.1038/nbt.2023)
3. Bankevich, A. et al. (2012). SPAdes: A new genome assembly algorithm and its applications to single-cell sequencing. *Journal of Computational Biology*, 19, 455–477. [DOI](https://doi.org/10.1089/cmb.2012.0021)

This individual portfolio draws on the shared D-2 experiment results. ChatGPT assisted with English drafting, figure rendering and packaging the existing evidence.
