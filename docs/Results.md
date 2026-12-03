# 4. Results

The results follow the order of the components that each arm adds (Section 3.3) and of the hypotheses. First, on the mock community, the effect of keeping and splitting the signal of shared peptides is evaluated, on the strains (4.1) and on the internal nodes of the tree (4.2), which corresponds to H1. Then the PEP threshold is compared with 1 − PEP weighting (4.3), which corresponds to H2, and the way each arm recovers the changes between designs is evaluated (4.4). Finally, the simulations show under which conditions each component helps (4.5).

## 4.1 Splitting the shared signal among strains

The split can only change strains that have shared signal, so the first step was to measure how much signal is shared and which strains depend on it. Among identifications with PEP \< 0.01, 8 % of the intensity maps to more than one strain, and 99 % of that shared signal belongs to three strain pairs: 841 + VF (*Rhizobium*), 137 + 259 (*S. aureus*) and K12 + LT2 (*E. coli* and *Salmonella*). Only four strains obtain more than half of their signal from shared peptides: 841, VF, 137 and 259 (Table S2).

Splitting the shared signal corrected these four strains (Figure 2). Their median error was 15 to 45-fold with Unique and with Rigid LCA, depending on the design, and 1.6 to 2.7-fold with Proportional; all four improved in all three designs. In the other strains the change was not significant (Holm-corrected Wilcoxon, *p* ≥ 0.09). As a result, over all strains the difference between Unique and Proportional was not significant in any design, although the largest errors were corrected. EM gave the same estimates as Proportional in every design (difference in median error below 0.001 log₁₀ units). The metrics per arm are in Table S3 and the comparisons in Table S5.

![Figure 2](figures/sharing_strains.png)

::: {custom-style="Leyenda"}
**Figure 2.** X-fold error of the four sharing strains (coloured lines) and of the other strains (median and interquartile range, grey) under each arm. An error of 1 is a perfect estimate. Per-strain values are in Table S4.
:::

## 4.2 Shared signal at the internal nodes

At the internal nodes, the comparison that matters for H1 is between discarding the shared signal (Unique) and keeping it on the tree (Rigid LCA, Proportional and EM). The three arms that keep it gave the same values, because the split only moves signal between strains of the same clade, and the *Rhizobium* and *S. aureus* clades had an error below 3-fold (Figure 3). Unique, in contrast, underestimated the *Rhizobium* clade 9 to 12-fold and the *Staphylococcus aureus* clade 17 to 109-fold. The Enterobacteriaceae clade was underestimated about 1.7-fold in Uneven by every arm, because LT2, the most abundant strain in that design, was itself underestimated. All node values are in Table S6.

![Figure 3](figures/clades.png)

::: {custom-style="Leyenda"}
**Figure 3.** Estimated abundance of the three clades that carry almost all of the shared signal, compared with the expected value. At these nodes, Rigid LCA, Proportional and EM give the same value.
:::

## 4.3 Threshold versus PEP weighting

To evaluate H2, EM with a strict threshold (PEP \< 0.01) was compared with EM + PEP without a threshold. Beforehand, it was checked whether the result depends on the chosen threshold and what happens when all identifications are used, with and without weighting. At PEP thresholds up to 0.25, weighting or not by 1 − PEP gave the same result (Figure 4). The difference appeared when all identifications were used: without weighting, the signal on absent strains rose above 6 %, and with weighting it stayed at about 1 %.

![Figure 4](figures/figure_threshold_sweep.png)

::: {custom-style="Leyenda"}
**Figure 4.** Effect of the PEP threshold on EM, without weighting (green) and with 1 − PEP weighting (red). "None" means that every identification was used (values in Table S7). Uneven has no absent strains, so the lower right panel stays at zero.
:::

EM + PEP without a threshold was significantly more accurate than EM with a strict threshold in Protein and Uneven, and non-inferior in both; in Constant there was no significant difference and non-inferiority could not be established (Table 2). In exchange, the signal on absent strains rose from 0.4--0.6 % to 0.9--1.0 %. With EM, about 80 % of that signal belongs to a single strain, Nm1, and comes from high-confidence identifications. With EM + PEP, Nm1 is still the strain that receives the most signal (about half), and the rest is spread over the other three (Table S8).

::: {custom-style="Leyenda"}
**Table 2.** EM with a strict threshold (PEP \< 0.01) versus EM + PEP without a threshold. Significant differences in bold (paired Wilcoxon with Holm correction).
:::

| Design   | Median x-fold error, EM | Median x-fold error, EM + PEP | *p* | Signal on absent strains, EM → EM + PEP |
|----------|------|----------|-----------|------------------|
| Constant | 1.50 | 1.56     | 0.57      | 0.59 % → 1.01 %  |
| Protein  | 1.47 | 1.43     | **0.046** | 0.40 % → 0.87 %  |
| Uneven   | 2.06 | 1.75     | **0.004** | --               |

The gain was concentrated in low-abundance strains (Figure 5). In Uneven, 13 of the 16 strains with an expected proportion below 1 % improved, and their median error fell from 3.5 to 1.8-fold (*p* = 0.006), whereas the 14 more abundant strains did not change significantly (*p* = 0.39). The result held when the four strains absent from the other designs were excluded (9 of 12 improved; *p* = 0.020). In Constant there was no significant improvement because the low-abundance strains, which are the ones that improve most, are a minority: 6 of 9 improved, but they are 9 of the 26 present strains, and the median over all strains depends mostly on the 17 abundant ones, which did not change. This is consistent with the fact that, in these data, the confidence of an identification depends on its intensity: when the identifications of the unfiltered table are split into ten groups by intensity, only 2 % of those in the lowest-intensity group pass the PEP \< 0.01 threshold, against 39 % of those in the highest-intensity group.

![Figure 5](figures/figure4_pep_by_abundance.png)

::: {custom-style="Leyenda"}
**Figure 5.** X-fold error of each strain with EM and a strict threshold (x-axis) and with EM + PEP (y-axis). Points below the diagonal improve with PEP weighting; strains with an expected proportion below 1 % are shown in orange. Strains whose error changes by more than 1.8-fold are labelled; the codes are in Table S13.
:::

On the standard table (FDR ≤ 1 %), the conclusions for arms 1--4 were the same (the only difference was that, in Uneven, Proportional was significantly better than Rigid LCA over all strains; *p* = 0.011), and EM + PEP did not differ from EM (*p* ≥ 0.13).

## 4.4 Changes between designs

Table 3 compares, for each pair of designs, the observed fold change of each strain with the expected one. The thresholded arms recovered the changes similarly, and EM + PEP gave the best agreement in the two contrasts involving Uneven. The direction of change of the four strains absent from Constant and Protein was recovered for only one or two of them, depending on the arm (Table 3), because, except for DVH (0.69 % with EM), their estimated abundance in Uneven (0.02--0.11 %) is similar to or lower than the false signal they receive in the designs where they are absent (0.02--0.48 %).

::: {custom-style="Leyenda"}
**Table 3.** Recovery of fold changes between designs. Direction gives how many of the four strains absent from Constant and Protein changed in the correct direction (full results, including Rigid LCA, in Table S9).
:::

| Contrast            | Arm               | Pearson *r* | Spearman ρ | Median \|log₂ error\| | Direction (absent strains) |
|---------------------|-------------------|-------------|------------|-----------------------|----------------------------|
| Protein vs Constant | Unique            | 0.94        | 0.91       | 0.23                  | --                         |
|                     | Proportional / EM | 0.93        | 0.91       | 0.22                  | --                         |
|                     | EM + PEP          | 0.93        | 0.89       | 0.30                  | --                         |
| Uneven vs Constant  | Unique            | 0.92        | 0.75       | 0.80                  | 1/4                        |
|                     | Proportional / EM | 0.90        | 0.74       | 0.92                  | 1/4                        |
|                     | EM + PEP          | 0.94        | 0.78       | 0.68                  | 2/4                        |
| Uneven vs Protein   | Unique            | 0.70        | 0.64       | 0.80                  | 1/4                        |
|                     | Proportional / EM | 0.70        | 0.65       | 0.84                  | 2/4                        |
|                     | EM + PEP          | 0.78        | 0.70       | 0.49                  | 1/4                        |

## 4.5 Simulations

Figure 6 summarises the results on the simulated communities (Table 1).

![Figure 6](figures/figure5_simulations.png)

::: {custom-style="Leyenda"}
**Figure 6.** Performance of the arms on the simulated communities (mean of 20 communities per point; bars: standard error). Rigid LCA is not shown because its error is off the scale. The panels correspond to the studies in Table 1 (A1 and A2: study A). Proportional and EM overlap in A1 and C. Values in Tables S10 and S11.
:::

In study A, in which the confidence of a correct identification did not depend on its intensity, using all identifications without weights degraded the estimates as false identifications increased, whereas with PEP weighting the same input gave results similar to the strict threshold. The strict threshold removed almost all false identifications and few correct ones, and EM + PEP did not beat it: the L1 distance did not differ significantly and the median species error was slightly higher with 5 and 10 % false identifications (*p* ≤ 0.025).

In study B, when the proportion of shared peptides was that of the mock community, Proportional and Unique did not differ significantly. As that proportion increased, the error of Unique increased and that of Proportional did not: with 12 % unique peptides, Proportional was better in all 20 communities (*p* \< 0.0001). Iterating the split improved the result only at that extreme (EM better in 17 of 20 communities; *p* = 0.0008). With many shared peptides (30 and 12 % unique peptides), EM + PEP had a slightly higher error than EM (*p* = 0.008 and 0.0003).

In study C, confidence depended on intensity, and the threshold discarded 21 to 35 % of correct identifications, mostly from low-abundance species. With 5 and 10 % false identifications, EM + PEP reduced the error of rare species from 2.0--2.4 to 1.2-fold, and the median error was lower in 19 or 20 of the 20 communities (*p* ≤ 0.0001).

In study D, the leaf-only and all-rank models gave the same genus totals. When 83 % of the peptides were unique, both models also agreed at the leaves. With 30 % unique peptides, however, the all-rank model kept part of the signal at the genus nodes, and the median species error increased from 1.07 to 3.4-fold. This error was larger in all 20 communities (*p* \< 0.0001). PEP weighting had the same effect on both models, with no significant difference from EM (Table S12).
