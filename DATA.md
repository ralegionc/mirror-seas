# Data

Downloads are kept out of git (`.gitignore`). Everything below can be re-fetched.

| what | where it goes | source |
|---|---|---|
| FishBase v25.04 tables (species, estimate, morphmet, synonyms, faoareas, ...) | `data/raw/fb/*.parquet` | `https://huggingface.co/datasets/cboettig/fishbase/resolve/main/data/fb/v25.04/parquet/<table>.parquet` |
| SeaLifeBase v25.04 tables (same names) | `data/raw/slb/*.parquet` | same, with `data/slb/v25.04` |
| O'Dea et al. 2016 supplement (table S4, K2P distances of sister pairs) | `data/lit/supp_PMC4988774/1600883_SM.pdf` | Europe PMC: `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4988774/supplementaryFiles` |
| Thacker 2017 full text (Table 1 pairs) | `data/lit/thacker2017.xml` | `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5424344/fullTextXML` |
| Robertson & Collin 2015 (egg comparisons) | `data/lit/robertson_collin2015.pdf` | doi:10.3389/fevo.2014.00084 |
| Robertson & Collin 2015 supplementary table 1 (egg dry weight, volume) | `data/lit/rc_table1.docx` | `https://public-pages-files-2025.frontiersin.org/articles/118799/file/Table_1.docx/118799_supplementary-materials_tables_1_docx/2` |
| Barneche et al. 2018 fish egg database | `data/raw/eggs/fishEggsMSData.csv` (latin-1) | `https://raw.githubusercontent.com/dbarneche/fishEggSize/master/data/fishEggsMSData.csv` |
| FishBase country, countref (round 2 congener geography) | `data/raw/fb/` | as above |
| WoRMS body-size attributes | `data/raw/worms_cache.json` | WoRMS REST, written by `src/worms_sizes.py` |
| MODIS-Aqua chlorophyll, 2012-2013 monthly, 0.5 degree stride (3 MB) | `data/raw/chl_2012_2013.nc` | ERDDAP `erdMH1chlamday`, written by `src/chlorophyll.py` |
| GBIF occurrence coordinates, up to 600 per fish species | `data/raw/gbif_points/` | GBIF API, written by `src/chlorophyll.py` |
| GBIF record counts | `data/raw/gbif_cache.json`, `gbif_geo_cache.json` | GBIF API, written by `src/gbif_counts.py` and `src/side_check.py` |

FishBase tables used: species, estimate, morphmet, synonyms, faoareas (plus eggs,
fecundity, maturity, larvae, morphdat, spawning, reproduc, popchar, ecology, larvdyn,
downloaded for the coverage check). SeaLifeBase: species, synonyms, faoareas, eggs,
fecundity, maturity, larvae, estimate, spawning, reproduc.

Hand-made files, tracked in git:
- `data/pairs_curated.csv`: the pair list cleaned from the parsed table, one row per pair
- `data/lit_egg_size.csv`: published egg-size comparisons, with the sentence each count comes from
- `data/derived/odea_table_s4.csv`: raw parse of table S4, kept to audit the cleaning
- Urchin egg volumes from McAlister & Moran 2012 table 1 are typed into `src/round2.py` (`MCALISTER`)

Hultgren et al. 2021 snapping shrimp egg volumes (Dryad doi:10.5061/dryad.5tb2rbp4w, v2022-04-07),
downloaded by hand because Dryad blocks scripted downloads: the archive
`data/raw/hultgren/doi_10_5061_dryad_5tb2rbp4w__v20220407.zip`, extracted to
`data/raw/hultgren/zip_extract/`. Used: `Alpheus_data_12Apr21.csv` (main) and
`alpheus_repro_PGLS_19-Aug-21.csv` (fills species missing from the main table).
