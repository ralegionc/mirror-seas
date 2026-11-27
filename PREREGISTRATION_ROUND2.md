# Pre-registration, round 2

Written 2026-11-15 after round 1, after checking which data sources exist and how many
pairs each covers, and **before any round-2 comparison was computed**. Coverage known
at writing: measured eggs for about 10 pairs, FishBase hatchling length for 4, WoRMS
body size for 9 urchin pairs plus a few others, FishBase fishing importance for all
fish.

Round 1 left four problems: egg size was only counted from other people's verdicts;
the known-answer check (preferred temperature) was badly posed; invertebrate size
could not be tested; and the youngest pairs leaned Caribbean-large, which nothing
predicted. Round 2 adds a fifth item: a null baseline from congeners that are not twins.

Same statistic as round 1 (sign test on per-pair log ratios, ties dropped) unless
stated.

## R2-H0 Known answer: the Pacific twin lives in greener water

For each fish species, take up to 600 GBIF records inside the tropical Americas box
(130 W to 25 W, 45 S to 33 N). At each point, read the 2012 to 2013 mean MODIS-Aqua
chlorophyll (ERDDAP `erdMH1chlamday`, 0.5 degree grid). If the point's own cell has no
ocean value, use the nearest valid cell within 1 degree. Take the species' median, and
average a clade side on the log scale.

**Prediction:** the Pacific twin has the higher chlorophyll in at least 90% of fish
pairs, one-sided sign test p < 0.05. If this fails, the premise of the project (Pacific
twins live in richer water) is wrong for these species, and the size and egg tests lose
their meaning.

## R2-H1 Measured eggs: the Caribbean twin lays bigger eggs

Per pair, use the first source that measures **both** twins the same way:
1. Robertson & Collin 2015, supplementary table 1: egg dry weight, mean of warm and
   cool seasons (dry weight because one *Chromis* lacks volume; it measures content)
2. Barneche et al. 2018 egg database: egg diameter, species mean
3. FishBase eggs table: mean of the modal, minimum and maximum diameter fields
4. McAlister & Moran 2012, table 1: urchin egg volume

**Prediction:** the Caribbean twin's egg is larger, one-sided sign test p < 0.05.
FishBase hatchling length (larvae table) is reported beside it as offspring size, with no
test, since only 4 pairs have it.

## R2-H2 Invertebrate body size

Per species, the largest WoRMS "Body size" value (converted to mm), the analogue of
maximum length. When WoRMS lacks either twin, use SeaLifeBase maximum length under
round 1's same-type rule. Both twins must come from the same source.

**Prediction:** body size does not lean either way, as in fishes. Tested one-sided for
Pacific-larger (p < 0.05 would be a surprise and would contradict the fish result).

## R2-H3 What drives the age effect

Round 1: the size log ratio rose with mitochondrial divergence (rho 0.32). Two candidate
explanations, both written down before looking:

- **Fishing.** Importance score from FishBase: highly commercial 3, commercial 2, minor
  commercial or subsistence 1, everything else (including blank) 0. Use the Pacific minus
  Atlantic difference.
- **Who the young pairs are.** Young pairs may simply be big predators, so use the pair's
  mean log maximum length.

Model: OLS of size log ratio on divergence, importance difference and pair mean size.

**Prediction:** the divergence slope stays positive but is no longer significant
(p >= 0.05) once the two covariates are in. Neither covariate direction is predicted
(two-sided).

## R2-H4 Null baseline: non-twin congeners

For every fish genus that contains a twin pair, form all pairs of an eastern-Pacific-only
species with a western-Atlantic-only species (by FishBase FAO areas), excluding the twin
pairs themselves. Compute the share of those pairs where the Pacific species has the
larger maximum length, with a genus-clustered bootstrap 95% CI (resample genera). For
eggs, do the same with the non-twin Pacific and Caribbean congeners in the Robertson &
Collin and Barneche data.

**Predictions:**
- Size: congeners lean no more than twins do. Their CI includes 50%, and it overlaps
  the twins' share.
- Eggs: congeners also show Caribbean-larger eggs (share Caribbean > 50%). The food
  hypothesis is about the ocean, not about being twins.

## What would change the conclusion

- R2-H0 failing undercuts the whole premise.
- R2-H1 failing on measured data would mean round 1's egg headline rested on selective
  reporting in the literature.
- R2-H4 congeners leaning strongly on size would mean twins are the odd ones out.
