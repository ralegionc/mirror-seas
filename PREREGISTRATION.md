# Pre-registration: Mirror Seas

Written 2026-11-14, after the pair list and ocean sides were fixed and after counting
how many species have each trait, but **before any trait value was compared across a
pair**. Nothing below was changed after the first comparison was run.

## Question

When the Isthmus of Panama closed, it split marine lineages into an eastern Pacific twin
and a Caribbean twin. The eastern Pacific side has seasonal upwelling and is rich in
plankton; the Caribbean side is warm, clear and poor. Do the twins diverge in the same
direction across many independent lineages?

## Pairs

The DNA-confirmed sister pairs in table S4 of O'Dea et al. 2016 (*Science Advances*,
the updated version of Lessios 2008's compilation), plus the four Eleotridae pairs in
Thacker 2017. Every pair in that table comes from a published molecular phylogeny.
Ocean sides were set from FishBase / SeaLifeBase FAO areas, with hand overrides listed in
`src/sides.py`.

- 137 pairs listed; 23 are conspecific populations (no species-level traits), 4 are
  dropped for stated reasons, **110 usable** (47 fish, 63 invertebrate).
- Clade sides are averaged on the log scale, using only members that live in the target
  ocean (eastern Pacific, or western Atlantic).
- Five pairs have an Atlantic member that lives only in the eastern Atlantic, not the
  Caribbean. They are **excluded from the main tests** and added back in a sensitivity
  run.

Sister-pair contrasts share no branches, so each pair is an independent comparison.

## Statistic

For each trait, the log ratio Pacific / Atlantic per pair, and the **sign test** (exact
binomial on the number of pairs where the Pacific twin is larger, ties dropped). The
"every time" version of the hypothesis is tested as: the share of pairs going the
predicted way is at least 90%.

## Predictions

| | Trait | Prediction | Test |
|---|---|---|---|
| H0 | Preferred temperature (AquaMaps, FishBase) | Pacific twin prefers cooler water | one-sided sign test, p < 0.05. **Known-answer check**: the eastern Pacific is cooler, so if this fails the side assignment or the data are broken |
| H1 | Fish maximum length | Pacific twin larger | one-sided sign test, p < 0.05 |
| H1-strong | Fish maximum length | Pacific twin larger in at least 90% of pairs | share |
| H2 | H1 survives sampling bias | Maximum length is an extreme value and grows with the number of fish measured. Regress the log size ratio on the log ratio of GBIF occurrence records; the intercept (size ratio at equal sampling) stays above 0, and the sign test still holds with common length instead of maximum length | intercept one-sided p < 0.05 |
| H3 | Invertebrate maximum length (SeaLifeBase) | Pacific twin larger | one-sided sign test, p < 0.05; expected to be underpowered |
| H4 | Body shape from FishBase photo landmarks: body depth, head length, eye diameter (all / standard length), caudal fin aspect ratio | **No direction predicted.** Shape should follow lineage, not ocean | two-sided sign test per trait, Holm-corrected across the four; prediction is that none is significant |
| H5 | Egg size | Caribbean twin larger | Not a new test. Counted from published pair comparisons (urchins, arcid bivalves, reef fishes), as the known pattern the size test is set beside |
| H6 | Time | The size log ratio does not grow with mitochondrial divergence (all pairs met the productivity gap at the same closure, whenever they split) | Spearman, two-sided |

## What would count as failure

- H0 failing means the pipeline cannot be trusted, and the other results are not
  reported as findings.
- H1 failing (p >= 0.05) means the food hypothesis does not predict body size across
  lineages.
- H1-strong is expected to fail; the interest is how far below 90% it lands.
- H2 failing means any size difference may be a sampling artefact.

## Corrections after the first run (2026-11-14)

- The "five pairs" with an eastern-Atlantic-only Atlantic member were really four. The
  seahorse pair (F37) also has *Hippocampus reidi* in the Caribbean, so it belongs in the
  main set. Moving it changed H1 from 19/43 to 20/44.
- H0 failed. Following the rule above, the ocean sides were then checked independently
  with GBIF coordinates (`src/side_check.py`, 47 of 47 correct). That check is post hoc
  and is reported as such.
