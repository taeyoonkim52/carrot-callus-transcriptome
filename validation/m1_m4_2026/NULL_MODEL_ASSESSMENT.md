# M4 null model and exchangeability assessment

PERMUTATION DECISION: **NO LABEL PERMUTATION EXECUTED**. No defensible randomization-based significance claim for a shared biological program can be established from the available allocation metadata. This is a design limitation, not a calculated nonsignificant result.

## Target and available design

The target is an operational shared directional component, conditional on 24,961 genes, saved genotype-specific NB effects and balanced-time FDR<=0.05. A sharp null of no time effect in any genotype is stronger than a null of no shared component amid genotype-specific responses. Rejecting the former would not by itself validate the latter or the exact core size. Balanced-time FDR controls the balanced time contrast; it does NOT certify each selected gene's nonzero response separately in all four genotypes and is not a calibrated FDR for the composite threshold-selected core.

Independent dishes are reported within the eight genotype/time cells; cross-time lineage IDs and experimental batches are unresolved. Retained dates by day are `{0: ['2025-04-20'], 20: ['2025-05-10']}`. Collection date aligns with time, and expression acquisition is not a randomized treatment allocation record. The frozen model is unpaired; that assumption is retained rather than retroactively inventing matched pairs.

## Candidate schemes

| Scheme | Assessment |
|---|---|
| Reassign all 24 genotype/time labels | INVALID for this question: destroys known genotype baseline structure, time structure and potential batch restrictions. |
| Swap 3/3 time labels within each genotype (20 assignments/genotype; 20^4=160,000 joint allocations) | Only conditionally valid under equal joint distributions under a sharp no-time null, independent cultures and no time-aligned nuisance batch. These assumptions are not verified; observed collection/time alignment prevents interpreting it as a randomized culture-effect test. Not run. |
| Pair Day0/Day20 suffixes and sign-flip paired differences | UNJUSTIFIED: suffixes are not documented physical pairing IDs. Not run. |
| Permute dishes within a genotype/time cell | Exchangeability for resampling may be assumed within the reported cell, but label reordering leaves the cell means and this core statistic unchanged; this does not generate the biological null. |
| Permute genotype names on fitted response vectors | Core sign/minimum/range criteria are invariant to genotype order; degenerates to the observed count and addresses no useful null. |
| Shuffle genes independently in each genotype or independently flip gene signs | Not a biological replicate permutation; breaks intergene covariance, expression/noise support and shared gene identity. Genes are not biological replicates. Not run. |
| Residual/time-label permutation after count regression | Requires an appropriate nuisance model and exchangeable residuals; count heteroskedasticity, unknown batches and n=3 do not justify that assumption here. Not run. |
| Within-cell dish bootstrap used in this audit | Conditional precision/direction-recurrence diagnostic, NOT a null distribution or significance test. |

## Suitable alternatives and their limits

For a future calibration exercise, a pre-specified conditional parametric NB simulation using verified counts, saved size factors and dispersion estimates could assess the behavior of the full selection pipeline under an explicit no-time-effect model. All steps, including FDR and threshold selection, would have to be repeated. Such a model-based predictive check assumes the fitted nuisance structure is sufficient and cannot account for unrecorded time/batch confounding; a no-time null is not the same as no shared component. Independent-gene NB simulation would also miss residual gene correlation and must not be sold as an exact shared-core p value. No such simulation or invented significance is reported here.

The stronger biological validation is a separately collected, randomized and batch-balanced culture experiment or independent compatible dataset, testing the frozen original core/directions without reselection. Clarification of physical culture and batch allocation could permit a revised exchangeability assessment; it would not retroactively establish randomization. Existing within-cell resampling and fixed-core omission remain useful descriptive sensitivity checks.

## What current M4 establishes

All nine counts are reproduced from unchanged primary fitted effects and FDR. Fresh direction bootstrap for all 2,895 union candidates and full-criterion selection in 24 independently refitted historical omission models assess internal stability. The latter uses saved omission-specific balanced-time FDR, not primary FDR copied into omissions. Original core stability flags were not reused for added candidates.

Bootstrap here evaluates simultaneous original-direction recurrence in the original log2(CPM+1) response space. It does NOT refit NB coefficients/FDR and reselect each whole core in every bootstrap. Full threshold/FDR retention is evaluated in dish omissions. These estimands are deliberately distinguished. A full bootstrap discovery probability or selection-adjusted confidence claim remains unavailable and is not required to state that this dataset contains an operational shared directional component. No calibrated null probability for its size is claimed.
