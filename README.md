# Mirror Seas

About three million years ago the Isthmus of Panama closed and split dozens of marine
lineages into twins: one in the eastern Pacific, one in the Caribbean. The two seas
then drifted apart. The Pacific side has seasonal upwelling and is rich in plankton.
The Caribbean side is warm, clear and poor.

That makes a natural experiment repeated across many independent lineages. If the food
gap drives evolution, every pair should tilt the same way.

- **The food gap is real.** Where these fish actually live, the Pacific twin's water has
  2.9 times the satellite chlorophyll of its Caribbean twin's (37 of 45 pairs).
- **Eggs lean to the Caribbean.** In 8 of 10 pairs measured on both twins, the Caribbean
  twin lays the bigger egg (p = 0.055, just missing the pre-registered bar; 9 of 12
  with two snapping shrimp pairs added later). Published
  comparisons agree, at 16 of 18.
- **Bodies do not.** Across 44 DNA-confirmed fish pairs, the bigger twin is in the Pacific
  20 times and in the Caribbean 24 times. That is what a coin gives you. Non-twin
  congeners behave the same way (59% Pacific-larger, CI 46% to 73%).

[**Pre-registration, round 1**](PREREGISTRATION.md) ·
[**round 2**](PREREGISTRATION_ROUND2.md) · interactive version in
[`docs/index.html`](docs/index.html)

![Mirror chart](figures/mirror.png)

## The pairs

Many supposed twins have turned out not to be each other's closest relatives, so every
pair here comes from a published molecular phylogeny: table S4 of
[O'Dea et al. 2016](https://doi.org/10.1126/sciadv.1600883) (the updated form of
Lessios 2008's compilation), parsed from the supplement PDF by word position, plus the four
sleeper-goby pairs in [Thacker 2017](https://doi.org/10.1186/s12862-017-0957-4).

| | listed | conspecific populations | dropped | usable |
|---|---|---|---|---|
| fishes | 56 | 8 | 1 | 47 |
| invertebrates | 81 | 15 | 3 | 63 |

Sister pairs share no branches, so each one is an independent comparison and a plain
sign test is valid. When one side of a pair is a small clade, its members are averaged
on the log scale, using only members that live in the target ocean. Five pairs whose
Atlantic twin lives only in the eastern Atlantic are left out of the main tests (adding
them back changes no conclusion, though H6 slips to p = 0.054).

Traits come from FishBase and SeaLifeBase (v25.04 parquet). Body length is FishBase's
maximum length converted to total length. Body shape comes from the landmark
measurements FishBase takes on each species' reference photo: body depth, head length
and eye diameter over standard length, and the tail fin's aspect ratio.

## Results

![Consistency per trait](figures/tally.png)

Predictions were written down before any pair was compared ([PREREGISTRATION.md](PREREGISTRATION.md)).

| | Prediction | Outcome |
|---|---|---|
| H0 | Known answer: the Pacific twin prefers cooler water (AquaMaps) | **failed**: 19 of 38 (see below) |
| H1 | Pacific twin has the larger maximum length | **failed**: 20 of 44, p = 0.77 |
| H1-strong | ... in at least 90% of pairs | **failed**: 45%, 95% CI 30% to 61% |
| H2 | Size difference survives sampling bias | moot: no difference to explain. Common length goes the other way, 4 of 14 |
| H3 | Same for invertebrates | **untestable**: SeaLifeBase gives comparable lengths for only 5 pairs (4 Pacific-larger) |
| H4 | No consistent shape shift | **held**: depth 18/40, head 17/40, eye 15/40, tail 26/40, all Holm p > 0.3 |
| H5 | Caribbean eggs larger (published) | **held**: 16 of 18, p = 0.0007 |
| H6 | Size ratio unrelated to time since split | **failed**: Spearman rho 0.32, p = 0.04 |

**The headline is a contrast.** Egg size goes one way in 89% of published comparisons.
Body length goes one way in at most 61% of pairs (the upper end of the confidence
interval). Those two consistencies differ (Fisher p = 0.018, a post-hoc comparison).
The size test was not weak: with 44 pairs it had an 86% chance of detecting a real 70%
consistency, and above 99% for 80%. So "Pacific twins are bigger" is not a rule that
held often but missed significance. Nothing like it is there.

**Shape is lineage, not ocean.** Thacker 2017 found Pacific and Caribbean cardinalfishes
and sleepers differ in shape. Across 40 pairs in many families those differences point
in no common direction. The tail fin comes closest (26 of 40 Pacific twins have the
higher aspect ratio, a faster-cruising tail), but it does not survive correction.

### What failed and what it means

**H0, the known-answer check, failed.** I expected the Pacific twin to prefer cooler
water, since the eastern Pacific upwells. It does not: 19 of 38, median difference 0.0
°C. Under my own rule that would mean the pipeline cannot be trusted, so I checked
the thing that would break it, the ocean sides, independently. For every fish species I
counted the GBIF records that fall inside an eastern Pacific polygon whose edge runs down
the land of the isthmus. In **all 47 pairs** the Pacific twin has the larger share of
eastern-Pacific records (median 99% against 0.01% for its Caribbean twin). The sides
are right. The check failed because AquaMaps preferred temperature averages over each
species' whole range, and both oceans' species have subtropical tails: the Gulf of
California and Peru on one side, the Gulf of Mexico and southern Brazil on the other.
The cool Panama Bight is a small slice of that. This explanation came after the fact,
so I'm not counting it as a pass. The GBIF side check (`src/side_check.py`) is the
replacement known answer, and it was added post hoc.

**H6 failed in an informative direction.** Among the 11 youngest pairs (under 3%
mitochondrial divergence) the bigger twin is in the Caribbean 8 times. Among the 11
oldest (over 8%) it is in the Caribbean twice.

![Size ratio vs time](figures/time.png)

This was not predicted, it rests on 41 pairs, and it weakens when the eastern Atlantic
pairs are added (p = 0.054), so it is fragile. Young pairs here are mostly
snappers, grunts and groupers, whose maximum lengths come from heavily fished Caribbean
stocks. The sampling check below argues against that being the whole story, but this
needs its own test before it means anything.

**Sampling bias does not drive size.** Maximum length is an extreme value, so the
better-studied twin could look bigger just from more measurements. Caribbean twins
have about 10 times more GBIF records. Yet the size ratio does not track the sampling
ratio, whether records are counted worldwide (pre-registered: slope 0.01 ± 0.04) or
only in the tropical Americas (post hoc: slope 0.02 ± 0.04).

![Sampling](figures/sampling.png)

## Round 2

Round 1 left four gaps: egg size was only counted from other people's verdicts, the
known-answer check was badly posed, invertebrate size could not be tested, and the
youngest pairs leaned Caribbean-large for no clear reason. Round 2 was pre-registered
separately ([PREREGISTRATION_ROUND2.md](PREREGISTRATION_ROUND2.md)) and adds a null
baseline from congeners that are not twins.

| | Prediction | Outcome |
|---|---|---|
| R2-H0 | Pacific twin lives in greener water, in at least 90% of pairs | **partly held**: 37 of 45 (82%), median 2.9x, p < 0.0001; missed the 90% bar |
| R2-H1 | Measured eggs: Caribbean twin larger | **narrowly failed**: 8 of 10, p = 0.055 (median 14% bigger). Hatchlings 3 of 4 |
| R2-H2 | Invertebrate size: no lean | **held, with a catch** (below): 3 of 12 Pacific-larger |
| R2-H3 | Age effect gone once pair size and fishing are in the model | **held**: divergence slope 0.004 ± 0.014, p = 0.77 |
| R2-H4 | Non-twin congeners lean no more than twins on size; Caribbean eggs larger | **held**: size 59% (CI 46% to 73%, 828 pairs in 25 genera); eggs 62% Caribbean-larger (29 pairs, CI reaches 50%) |

![Chlorophyll](figures/chlorophyll.png)

**The premise holds, with explainable exceptions.** For every fish species I took up to
600 GBIF records in the tropical Americas and read the 2012 to 2013 mean MODIS-Aqua
chlorophyll at each one. The 8 exceptions are not random. Six are coastal or estuarine
species (two snook pairs, a sleeper, a goby, a needlefish, a spadefish), whose Atlantic twins
live along the sediment-laden coasts of the Gulf of Mexico and Brazil, where satellites
read suspended mud as chlorophyll. The other two (*Plectrypops*, *Mulloidichthys*) are
offshore and island species. This replaces round 1's failed temperature check as the
known answer.

**Measured eggs** come from Robertson & Collin 2015's supplementary table (egg dry
weight, 4 fish pairs), the Barneche et al. 2018 fish egg database (2 pairs), FishBase
(1) and McAlister & Moran 2012 (3 urchin pairs). Each pair uses one measure on both
twins. Both exceptions are near-ties: *Microspathodon* (Pacific eggs 2% heavier) and
*Halichoeres nicholsi* against its Caribbean clade (2% wider). The Caribbean-larger pairs
run from 7% to 82% bigger. With 10 pairs, 8 of 10 is p = 0.055,
just above the pre-registered 0.05. So the honest statement is "a lean that agrees with
every published tally", not a new significant result.

**Snapping shrimp (post hoc).** Hultgren et al. 2021 measured egg volume in about 40 *Alpheus*
species ([Dryad](https://doi.org/10.5061/dryad.5tb2rbp4w), downloaded by hand after
the pre-registration, two tables in the same units). Two twin pairs have both members:
- *A. panamensis* (Pacific, 0.55 µl) against *A. formosus* (Caribbean, 0.37 µl) goes the
  **other** way.
- *A. saxidomus* (Pacific, 2.7 µl) against *A. simus* (Caribbean, 5.3 µl) fits. The Caribbean
  twin has also switched to direct development, skipping the feeding larva altogether.
  That is the extreme form of the food hypothesis, though it also means the two twins
  differ in kind, not only in degree.

With both, measured eggs stand at 9 of 12 (p = 0.073). Across the genus, the 3 Pacific-only and 16
Caribbean-only species give 47 non-twin comparisons, and the Caribbean species has the bigger
egg in 32 (68%), all within one genus. The *Synalpheus* table adds nothing: its species are
nearly all Caribbean sponge-dwellers, and none of our *Synalpheus* twins appears on both sides.

**Invertebrate size, and a trap.** WoRMS body-size records raised the testable
invertebrate pairs from 5 to 12. In the pre-registered version, every urchin pair had
the bigger twin in the Caribbean (8 of 8). That turned out to be a sampling artefact.
Caribbean urchins carry extra records from a Caribbean-only field guide (Hendler et al.
1995, which lists 500 mm for *Diadema antillarum*, spines included). Pacific urchins have
only Schultz 2006. That gives 5.6 records per Atlantic species against 3.1 per Pacific
species, and more records make a bigger maximum. Using Schultz 2006 alone, which covers
both oceans (post hoc), urchins still lean Caribbean, 6 of 7, but that is not significant
(p = 0.125).

![Age](figures/age.png)

**The age effect was a who-is-young effect.** The youngest pairs are mostly big
predators: snappers, groupers, snook (pair size vs divergence rho -0.34). With pair size
and FishBase fishing importance in the model, divergence explains nothing (p = 0.77).
Neither covariate is significant on its own either (fishing p = 0.87, size p = 0.15). They
share the signal, so this tells you the age effect is not about time, but not which of
the two it is.

**Twins are not special for size.** Pairing every eastern-Pacific-only species with every
western-Atlantic-only species in the same 25 genera (828 non-twin pairs) gives the same
coin flip, 59% with a genus-clustered CI of 46% to 73%. A first run counted Hawaiian and
Easter Island species as "eastern Pacific" because FAO area 77 reaches them. Requiring a
FishBase record from a tropical eastern Pacific country fixed that.

## Why eggs and not bodies

The food hypothesis acts on larvae. A larva that hatches into a poor sea needs more
yolk to survive until it can feed, so selection on egg size is direct and points the
same way for every lineage that has feeding larvae. Adult body size answers to many
other pressures: predators, fishing, habitat, temperature, diet, territory. Plankton
supply is one input among many, and its pull on adults is indirect. The result fits
that picture: the one trait the food gap acts on directly is the one that mirrors the
oceans.

## Limits

- **Egg size is measured for only 10 pairs.** The published tally (round 1) comes from three studies
  (Lessios 1990, 7 urchin pairs; Moran 2004, 6 arcid bivalve pairs; Robertson & Collin
  2015, 5 reef-fish comparisons). The Lessios and Moran tallies come from their
  abstracts. The Smithsonian repository that hosts the full texts was down during the
  build. Of those pairs, only the urchins and *Abudefduf*, *Ophioblennius*, *Stegastes*
  and *Microspathodon* overlap the DNA-confirmed list used for body size.
- **Each species has one reference photo** for shape, so within-species variation and
  sex differences are ignored. These are FishBase measurements, not museum specimens.
- **Invertebrate body size is thin**: 12 pairs, mostly urchins, and WoRMS size records
  mix references unevenly between oceans (see round 2).
- **Snapping shrimp add little.** Of the eight *Alpheus* twin pairs, Hultgren et al.
  2021's egg data cover both twins in only two, and none of the *Synalpheus* pairs.
- **Satellite chlorophyll overestimates turbid coastal water**, which is why the
  estuarine pairs break the premise check.
- **Lumped taxa:** GBIF folds *Tylosurus acus melanotus* into *T. acus*, so the
  Caribbean needlefish shows 80% eastern-Pacific records. Its side is still correct
  by comparison.
- Several O'Dea pairs had to be renamed or re-sided by hand. Every override is listed with its
  reason in `src/sides.py`. One pair (*Strongylura scapularis* vs *S. fluviatilis*)
  could not be sided, because FishBase puts both in the Pacific, so it is dropped.

## Run it

```bash
pip install -r requirements.txt
python src/run_all.py
python -m pytest tests -q
```

Data sources and how to re-fetch them are in [DATA.md](DATA.md). The GBIF counts,
GBIF points and chlorophyll grid take about 10 minutes the first time and are cached.

## Prior work

- Lessios 2008, O'Dea et al. 2016: the pair compilations.
- Lessios 1990; McAlister & Moran 2012: urchin egg size and content across the isthmus.
- Moran 2004; Marko & Moran 2002: arcid bivalve egg size.
- Wellington & Robertson 2001; Robertson & Collin 2015: reef-fish eggs and larvae.
- Thacker 2017: body shape in two fish families.

What is new here is the side-by-side test: one DNA-checked pair list, many traits, and
the question of which traits mirror the two oceans.
