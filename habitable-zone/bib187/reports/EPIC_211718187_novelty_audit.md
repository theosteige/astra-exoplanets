# Adversarial Novelty Audit: EPIC 211718187 / TIC 437043712 (43.87804916 d Outer Signal)

- **Audit Date (UTC):** 2026-12-14
- **Target:** `EPIC 211718187` = `TIC 437043712` = `Gaia DR2/DR3/DR4 610656186698542336` = `2MASS J08565583+1609374` = `AllWISE J085655.83+160936.9` = `PS1 127391342326902864` = `SDSS 1237667537463607574` (`RA = 134.23266022 deg`, `Dec = +16.16033299 deg`; M3 dwarf, $d \approx 159\text{ pc}$, $G = 15.92$–$15.95$, $T_{\text{eff}} \approx 3400$–$3635\text{ K}$, $R_\star \approx 0.397\,R_\odot$, $M_\star \approx 0.388\,M_\odot$, TIC `Rcont = 0.0423`).
- **Signal Audited:** $P = 43.87804916\text{ d}$, epochs $\text{BKJD } 2327.810792, 2371.688841$ (C5) and $3424.762021, 3468.640070$ (C18), duration $2.13\text{ h}$, depth $\sim 1450\text{ ppm}$.
- **Strict Policy & Blindness Compliance:** **Novelty-only, strictly C16-blind.** Zero exposures, flux, light curves, images, time series, spectra, RV, Gaia epochs, ExoFOP attachments, arXiv direct requests (`arxiv.org` cooldown respected), Git calls, subagents, external contacts, or any C16 coverage/timing/numerical data were accessed or stored. All multi-campaign queries excluded Campaign 16 and C16-only tables/threads.

---

## Executive Verdict

**NO DIRECT NOVELTY CONFLICT FOUND.** Across all audited static catalogs, published K2 C5/C18 & multi-campaign surveys (including full-text published **K2-OjOS**), **Santoni (2026)** Zenodo K2 deposits, **Planet Hunters Talk C5 & C18** (C16-blind), **Zooniverse Talk** (6 projects), **Gaia DR3 & DR4** static variability/transit/EB/NSS catalogs, **AAVSO VSX** & 15 variable/EB registries, **ExoMiner++** labeled TESS SPOC TCEs, **SIMBAD**, **OpenAlex**, **Crossref**, **DataCite**, and **GitHub**, **zero public sources report the `43.87804916 d` outer signal, its $P/2 = 21.939025\text{ d}$ or higher sub-harmonics, any EB eclipse at this ephemeris, or any single-transit event at `BKJD 2327.81, 2371.69, 3424.76, or 3468.64`** on `EPIC 211718187` or any nearby star within 120″.

### Prior Public Records on Target (All Disjoint from the 43.88 d Signal)

1. **Unrelated Inner Candidate `EPIC 211718187.01` ($P = 5.51633\text{ d}$):**
   - **Kruse et al. (2019, ApJS 244, 11; `J/ApJS/244/11`, sole SIMBAD reference `2019ApJS..244...11K`):** Records `Np = 1, EB = 0` with only `EPIC 211718187.01` (`C = 5`, `Per = 5.51633000 d`, `t0 = 2141.711200`, `Dur = 1.92 h`, `Depth = 1830 ppm`, `Rp/R* = 0.04130`).
   - **Hardegree-Ullman et al. (2020, ApJS 247, 28; `J/ApJS/247/28`):** Lists `Np = 1` (C5 & C18), citing only `211718187.01` (`Per = 5.51633 d`, `r_Per = 3` = Kruse+2019).
   - **Non-alias proof:** $P_{\text{outer}}/P_{\text{inner}} = 43.87804916 / 5.51633 = 7.95421$ (near 8:1, NOT an integer harmonic: $8 \times 5.51633 = 44.13064\text{ d}$, drifting by $+0.2526\text{ d}$ per 43.88 d cycle and $+6.31\text{ d}$ across the 25-cycle C5$\to$C18 baseline).
2. **Explicit Automated K2 Null-Detection Receipts (C5 & C18):**
   - **Zink et al. (2020, *Scaling K2 II*, `J/AJ/159/154`):** Explicitly searched `EPIC 211718187` in C5 and recorded **`Np = 0`** (`CDPP10 = 738.3 ppm`, `CDPP100 = 368.2 ppm`).
   - **Hardegree-Ullman et al. (2025, *Scaling K2 VIII*, `J/AJ/170/183`):** Explicitly searched `EPIC 211718187` in **C5 and C18** uniform M-dwarf sample and recorded **`Np = 0`** in both.
3. **Unrelated Planet Hunters C5 Single Dip (`BKJD 2336.28`):**
   - Separated by `+8.4692 d` from `BKJD 2327.8108` (`+0.1930` phase of $P = 43.878\text{ d}$; `+0.3860` phase of $P/2 = 21.939\text{ d}$; `-35.409 d` from `2371.6888`). Disjoint from all 4 outer epochs and aliases.
4. **Gaia DR4 Generic Variability Flag (Non-Transit, Non-EB, Non-NSS):**
   - `gaiadr4.gaia_source`: `ruwe = 1.0357`, `astrometric_excess_noise = 0.0498`, `phot_variable_flag = "VARIABLE"` (DR3 was `NOT_AVAILABLE`, `ruwe = 1.0324`, `ipd_frac_multi_peak = 0`, `non_single_star = 0`).
   - `gaiadr4.vari_classifier_result`: `classifier_best_class_name = null`, `prob_other = 0.7526`, `prob_solarlike = 0.3456`, `prob_yso = 0.0803`, **`prob_ep = 3.66e-5`**, **`prob_ecl = 2.09e-5`**.
   - **0 rows** in `gaiadr4.gaia_exoplanet_candidates`, `vari_planetary_transit`, `vari_eclipsing_binary`, `vari_rotation_modulation`, `vari_flaring_star`, `vari_short_timescale`, `vari_compact_companion`, and all DR3 & DR4 `nss_*` tables.

---

## Ephemeris & Alias Risk Check (C5 & C18 Only; C16 Blind)

- **Outer epochs:** BKJD `2327.810792, 2371.688841, 3424.762021, 3468.640070` (`BJD_TDB 2457160.8108, 2457204.6888, 2458257.7620, 2458301.6401`; `BTJD 160.81, 204.69, 1257.76, 1301.64`).
- **Intervals:** $\Delta t_{\text{C5}} = \Delta t_{\text{C18}} = 43.878049\text{ d}$; $\Delta t_{\text{C5}\to\text{C18}} = 1096.951229\text{ d} = 25.000000 \times P$.
- **Aliases audited:** Because both C5 and C18 contain two transits separated by $43.878049\text{ d}$, any valid linear alias linking all four events must be a sub-harmonic $P/k$:
  - $P/2 = 21.939025\text{ d}$ (would place intermediate transits in C5 at `2305.87, 2349.75, 2393.63` and C18 at `3402.82, 3446.70, 3490.58`),
  - $P/3 = 14.626016\text{ d}$, $P/4 = 10.969512\text{ d}$, $P/5 = 8.775610\text{ d}$, $P/6 = 7.313008\text{ d}$, $P/8 = 5.484756\text{ d}$, plus $2P = 87.756098\text{ d}$ and $3P = 131.634147\text{ d}$.
- **Verdict on aliases & single transits:** **0 prior reports** match $P$, any $P/k$, $2P$, or any single-transit epoch (`2327.81`, `2371.69`, `3424.76`, `3468.64`).

---

## Audit Coverage Matrix

| Source / Channel | Scope & Method (C16-Blind, No `arxiv.org`) | Result for 43.88 d Outer Signal | Receipt |
|---|---|---|---|
| **Santoni (2026) K2 C5/C18 Work** | Live Zenodo `10.5281/zenodo.25024946` (2026-12-09) deep scan of `README.md`, `K2_candidates_parameters.csv`, `K2_candidates_free_density_fits.csv`, `code.zip`, `vetting_reports.zip`, `.py`/`.csv` + DataCite live (`2` DOIs = `25024945`/`25024946`) + cached `./bib211` (all 5 Santoni exoplanet Zenodo deposits) | **0 hits** (reports only `211754117`, `211897901`, `212021516` + 5 vetting/code neighbors) | [04_santoni_zenodo_ph_zooniverse_bib.json](../data/04_santoni_zenodo_ph_zooniverse_bib.json), [01_ident_simbad_and_local_reuse.json](../data/01_ident_simbad_and_local_reuse.json) |
| **K2-OjOS (Castro-González+2022, MNRAS 509, 1075)** | Full published MNRAS PDF (`15.95 MB`, `107,872` extracted chars via `digibuo.uniovi.es/dspace/handle/10651/63043`, deleted post-scan; positive control: `37` unique `EPIC 21xxxxxxx` & `K2-101..K2-275+`) + VizieR `J/MNRAS/509/1075` + `J/A+A/642/A121` | **0 hits** (`211718187` absent from full text & tables) | [06_k2ojos_simbad_bib_and_verify.json](../data/06_k2ojos_simbad_bib_and_verify.json), [03_vizier_k2_surveys_c16blind.json](../data/03_vizier_k2_surveys_c16blind.json) |
| **Planet Hunters Talk (C5 & C18; C16-Blind)** | 20 non-C16 K2 threads on `talk.planethunters.org` incl. `DPH00019on` (C5 K2 Finds, 2 pages, 222 comments), `DPH0001l84` (C18 K2 Finds), `DPH0001ien` (C17–18 overlap); C16 threads (`DPH0001l71`, `DPH0001ici`) strictly skipped | **0 hits** (`id_hits=0`; 4 numeric hits in `DPH0001l84` verified on unrelated EPIC stars) | [04_santoni_zenodo_ph_zooniverse_bib.json](../data/04_santoni_zenodo_ph_zooniverse_bib.json) |
| **Zooniverse Talk API** | 6 projects (`Exoplanet Explorers` 3757, `Planet Hunters TESS` 7929, `Eclipsing Binary Patrol` 22939, `Planet Patrol` 12894, `SuperWASP` 6767, `NGTS` 11435) across 8 ID/ephemeris terms | **0 hits** across all 48 queries | [04_santoni_zenodo_ph_zooniverse_bib.json](../data/04_santoni_zenodo_ph_zooniverse_bib.json) |
| **VizieR K2 C5, C18, Single-Transit & TESS Surveys (C16-Blind)** | 34 targeted catalogs + 17 direct EPIC checks + 5 keyword cones (`K2`, `exoplanet`, `transit`, `eclipsing`, `TESS`): positive control `Huber+2016`; `Kruse+2019` (`Np=1`, 5.516 d only), `Hardegree-Ullman+2020` (`Np=1`, 5.516 d only), `Zink+2020` (`Np=0`), `Hardegree-Ullman+2025` (`J/AJ/170/183`, `Np=0` in C5 & C18), `Doyle+2024` (`J/MNRAS/529/1802`), plus 0 in `Pope+16`, `Barros+16`, `Petigura+18`, `Mayo+18`, `Livingston+18`, `Dressing+17/19`, `Adams+16/21`, `de Leon+21` (C18), `Zink+21` `table1`, `Christiansen+22`, `Dattilo+19` (C5/C18 `table1`/`table3`), `Dholakia+20`, `LaCourse+19`, `Incha+23`, `Reinhold+20` (C5/C18), `Guerrero+21`, `Olmschenk+21`, `Montalto+20` | **0 outer-signal / EB / single-transit hits** | [03_vizier_k2_surveys_c16blind.json](../data/03_vizier_k2_surveys_c16blind.json), [05_fix_simbad_gaia4_tic82_aliases.json](../data/05_fix_simbad_gaia4_tic82_aliases.json) |
| **SIMBAD TAP** | 180″ cone + 5 direct IDs + `h_link` hierarchy + exact `has_ref`/`ref` bibliography | **0 outer hits** (1 sole ref `2019ApJS..244...11K` for `211718187.01` at 5.51633 d) | [01_ident_simbad_and_local_reuse.json](../data/01_ident_simbad_and_local_reuse.json), [07_final_simbad_santoni_verify.json](../data/07_final_simbad_santoni_verify.json) |
| **Gaia DR3 & DR4 Static Catalogs (Zero Epochs / RV / Spectra)** | Target + 14 neighbors within 120″ across 27 DR3/DR4 `gaia_source`, `gaia_exoplanet_candidates`, `vari_*`, and `nss_*` tables | **0 transit/EB/NSS hits** on target or neighbors (`DR4 prob_ep=3.66e-5`, `prob_ecl=2.09e-5`) | [02_simbad_bib_gaia_vsx_eb.json](../data/02_simbad_bib_gaia_vsx_eb.json), [05_fix_simbad_gaia4_tic82_aliases.json](../data/05_fix_simbad_gaia4_tic82_aliases.json) |
| **AAVSO VSX & 15 Variable/EB Catalogs** | Live VSX API (300″) + VizieR `B/vsx`, `B/gcvs`, `II/366` (ASAS-SN), `J/ApJS/249/18` (ZTF), `J/AJ/156/241` (ATLAS), `J/ApJS/213/9` (CRTS), `J/A+A/705/A247`, `I/358/veb` (Gaia EB), `J/ApJS/258/16` (Prša+22 TESS EB), `J/MNRAS/452/3561` (Kirk+16 K2 EB), `J/A+A/579/A19`, `J/MNRAS/456/2260`, `J/ApJS/259/33`, `J/AJ/165/267`, `J/A+A/657/A7` | **0 on target** (closest VSX `ROT` at `290.4″`, closest ATLAS `dubious` at `162.9″`) | [02_simbad_bib_gaia_vsx_eb.json](../data/02_simbad_bib_gaia_vsx_eb.json) |
| **Zenodo PHANTOM, `eumemic/exoplanets`, ExoMiner++, Local Caches & Global Indexes** | All 70/70 PHANTOM deposits (live count verified `70`); `eumemic/exoplanets` (`8,223` tree entries); ExoMiner++ labeled SPOC TCEs (`57,162` rows); OpenAlex, Crossref, DataCite, GitHub across 7 aliases (`EPIC`, `TIC`, `Gaia`, `2MASS`, `AllWISE`, `PS1`, `SDSS`); `./refs` trees & TESS 2026 summaries | **0 hits** | [04_santoni_zenodo_ph_zooniverse_bib.json](../data/04_santoni_zenodo_ph_zooniverse_bib.json), [05_fix_simbad_gaia4_tic82_aliases.json](../data/05_fix_simbad_gaia4_tic82_aliases.json), [07_final_simbad_santoni_verify.json](../data/07_final_simbad_santoni_verify.json) |

---

## Caveats & Residual Blind Spots

1. **Intentional C16 Blindness:** By task requirement, all Campaign 16-specific sources (`Yu+2018 J/AJ/156/78`, Planet Hunters `DPH0001l71` & `DPH0001ici`, K2 GO16 proposals, MAST CAOM, `Zink+2021 table2`, and C16 rows of multi-campaign catalogs such as `Dattilo+2019` and `Reinhold & Hekker 2020`) were excluded. Any C16-only prior mention remains intentionally unaudited.
2. **arXiv Cooldown:** Direct requests to `arxiv.org` were strictly avoided per cooldown policy; K2-OjOS was verified via its full published MNRAS PDF on `digibuo.uniovi.es`, while other papers were covered via VizieR, SIMBAD, OpenAlex, Crossref, DataCite, Zenodo, and web indexing. Full-text LaTeX tables of non-VizieR arXiv-only 2025–2026 preprints not indexed by OpenAlex/Zenodo/web are a residual blind spot (note the parent already checked arXiv direct).
3. **Partial Rate-Limit / Timeout Items:**
   - ExoMiner++ `unk_tces` CSV (`36.4 MB`, TESS 2-min SPOC) timed out on Zenodo streaming (`labeled_tces` `57,162` rows completed with `0` hits; note `TIC 437043712` is a faint $G=15.92$ M dwarf listed in `Doyle+2024` as a 3-sector TESS-SPOC FFI star).
   - GitHub `search/repositories` hit unauthenticated HTTP 403 on `437043712` and `610656186698542336` (`211718187` repos/issues and `437043712`/`610656186698542336` issues all returned HTTP 200 with `0` hits, and web `site:github.com` returned `0` hits).
   - Zenodo live creator-string search for Giorgio Santoni timed out on the second broad query, mitigated by live DataCite (`2` K2 DOIs = `25024945`/`25024946`), direct deep scan of `25024946`, and cached `./bib211` audit of all 5 Santoni exoplanet Zenodo records.
4. **Private/Unindexed Channels:** Private spreadsheets, closed forums, and unindexed personal archives cannot be audited.
