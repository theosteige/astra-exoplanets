# Independent Metadata-Only Early Priority Audit (`./bibjoint`)

- **Audit date (UTC):** 2026-12-14
- **Scope & blinding compliance:** Static identity metadata (three target rows from `k2/design/imaged/sample.csv`) and public static bibliographic/catalog metadata ONLY. Zero light curves, pixels, photometry, spectra, RVs, timing tables, observation calendars, C18 data, or TESS observations/epochs were opened or queried. No validation claims are made.
- **Services intentionally avoided:** ESA TAP, `arxiv.org`, OpenAlex, MAST, ExoFOP, NASA Exoplanet Archive (parent-audited), and VizieR Harvard (reported outage).
- **Primary live endpoints audited:** SIMBAD Harvard TAP (`simbad.cfa.harvard.edu`), GAVO DC Gaia DR3 TAP (`dc.g-vo.org`, `gaia.dr3lite`), Paris Observatory `exoplanet.eu` VO TAP (`voparis-tap-planeto.obspm.fr`, `exoplanet.epn_core`), Zooniverse Talk API (`talk.zooniverse.org`, non-TESS K2 projects only), Zenodo REST API (`zenodo.org/api/records`), Crossref REST API (`api.crossref.org`), Europe PMC REST API (`ebi.ac.uk`), and direct public scans of `skydex.org`, `exofinder.com/feed.xml`, `hcompany.ai`, and `paulbarbaste.com`.

---

## Executive Summary

| Target (K2 Campaign) | Audited Lead Event (Early K2 Campaign Only) | Prior Claim on Audited Lead Event? | Known System Signals (Excluded from Novelty) | Key Literature / Alias / Neighbor / Rotation Cautions |
| :--- | :--- | :--- | :--- | :--- |
| **EPIC 211510580** / TIC 6997053 (C5) | `P = 70.037536 d`, `BKJD = 2334.8981`, `dur = 4.63 h` | **No prior claim found** | `EPIC 211510580.01` (`P = 5.31471 d`; Kruse+2019, Zink+2020/2021, Gore+2024; Zooniverse EE 2017 `C01 P=5.3142 d`) | Clean Gaia DR3 single (`RUWE = 1.002`, zero Gaia neighbors `<26"`), but **brighter background star at `26.97"` (`G = 14.38`, `ΔG = -0.80`)**. No published `P_rot` in SIMBAD. |
| **EPIC 210933299** / TIC 61145203 (C4) | `P = 32.86733` or `32.15048 d`, `BKJD = 2268.7556` or `2268.0143` | **No prior claim found** | `EPIC 210933299.01` (`P = 8.4044 d`; Kruse+2019, Zink+2021; Zooniverse EE 2017 `@Vidar87 P=8.402 d`) | Clean Gaia DR3 astrometry (`RUWE = 1.132`, nearest neighbor faint `18.66"`, `ΔG = +4.51`). No AO/speckle imaging in `sample.csv` (`ao=False`); no published `P_rot` in SIMBAD. |
| **GJ 393** / EPIC 248432941 / TIC 277888583 (C14) | `BKJD = 3118.675`; aliases `P = 39.84443, 82.17772, 62.61247 d` | **No prior transit/candidate claim found** | `GJ 393 b` (`P = 7.02679 d`, RV, non-transiting, Amado+2021) and `GJ 393 c` (`P = 731.6 d`, RV, `exoplanet.eu` 2026) | **High rotation-alias caution:** published `P_rot ≈ 31.7–34.2 d` (`34.15 ± 0.22 d` from K2 C14 in Amado+2021; `31.72 d` Shan+2024; `31.9 d` SACY VIII), near `39.84 d` (`2 P_rot ≈ 63.4–68.3 d` near `62.61 d`). Well-vetted single star (`RUWE = 0.884`, POKEMON/CARMENES IX/JWST). SIMBAD lacks `EPIC 248432941` as an alias of `BD+01 2447`. |

---

## Target-by-Target Audit Findings

### 1. EPIC 211510580 (K2 Campaign 5)

- **Static Identity & Published Aliases (`receipts/simbad_cds.json`, `receipts/gaia_dr3_gavo.json`):**
  - SIMBAD main ID: `UCAC4 517-047087` (`oid=15302325`, otype `*`).
  - Aliases (9): `EPIC 211510580`, `TIC 6997053`, `Gaia DR3 651099797781625728`, `Gaia DR2 651099797781625728`, `2MASS J08254434+1317173`, `SDSS J082544.34+131717.3`, `UCAC4 517-047087`, `WISEA J082544.34+131717.4`, `WISE J082544.34+131717.4`.
  - No `K2-xxx` confirmed planet designation exists in SIMBAD or `exoplanet.eu` (0 rows in `exoplanet.eu`, `receipts/exoplanet_eu.json`).
- **Event Priority (`P = 70.037536 d`, `BKJD = 2334.8981`, `dur = 4.63 h`):**
  - **SIMBAD literature (4 star refs, 3 child refs on `EPIC 211510580.01`):** `Kruse+2019` (`2019ApJS..244...11K`), `Zink+2020` (`2020AJ....159..154Z`, C5 EDI-Vetter), `Zink+2021` (`2021AJ....162..259Z`, Scaling K2 IV), and `Gore+2024` (`2024ApJS..271...48G`, IRTF/SpeX cool dwarf parameters: `Teff ≈ 3359 K, R ≈ 0.356 R_sun, M ≈ 0.340 M_sun, [Fe/H] ≈ -0.044`). SIMBAD records ONLY one child candidate (`EPIC 211510580.01`, the known `5.31471 d` signal) and zero links to K2 single-transit catalogs (`LaCourse & Jacobs 2018`, `2018RNAAS...2...28L`; `Incha+2023`, `2023MNRAS.523..474I`).
  - **Zooniverse Talk (K2 C5 only, `receipts/zooniverse_k2_details.json`):** Present in *Exoplanet Explorers* (`ianc2/exoplanet-explorers`, `project-3757`):
    - Discussion `256368` (Subject `7775050`, Apr–Jun 2017): `@zoo3hans` (2017-04-12) and `@shutcheon` (2017-06-30) logged ONLY `C01`: `period 5.3142, epoch 2379.21, signal 23 sigma, Re 1.4` (the known `5.31471 d` candidate).
    - Discussion `320198` (`@Vidar87`, 2017-05-20): listed `^S7775050 | EPIC 211510580` among short-period ("need good sunscreen") candidates.
    - **No mention** of any second candidate, single transit, `BKJD ~ 2334.9`, or `~70 d` period.
  - **AI platforms, Zenodo, Crossref, Europe PMC:** Zero matches in Skydex (`1,094` sitemap URLs + K2 pages), Exofinder (`6,900` feed entries), H Company blog & 3 Zenodo deposits (`24031885`, `24031982`, `24033274`), Zenodo `occulta` (`24440416`, 630 candidates incl. 211 K2 rows), Zenodo keyword searches, Crossref, and Europe PMC.
- **Rotation, Multiplicity & Neighbors (`receipts/gaia_dr3_gavo.json`, `receipts/simbad_details.json`):**
  - **Astometry / multiplicity:** Gaia DR3 `G = 15.179`, `plx = 10.029 ± 0.032 mas` (~99.7 pc), `RUWE = 1.002`, `astrometric_excess_noise = 0.0 mas`, `phot_bp_rp_excess_factor = 1.425` (normal for `BP-RP = 2.56` M dwarf), `RV = -23.87 ± 6.85 km/s`. Static `sample.csv` notes `'Alopeke` speckle imaging (`ao=True`). No resolved companion or binary classification in SIMBAD; zero co-moving companions within `10'`.
  - **Neighbors (`<=30"`):** Zero Gaia DR3 sources within `26"`. One **brighter background star at `26.97"`** (`Gaia DR3` neighbor `G = 14.382`, `ΔG = -0.796 mag` brighter, `plx = 0.555 mas`, ~6.8 K2 pixels away) — outside compact K2 C5 apertures, worth noting as a nearby bright background source.
  - **Rotation:** No `mesRot` or `mesVar` entries in SIMBAD, and no SIMBAD link to `Reinhold & Hekker (2020)` (`2020A&A...635A..43R`).

---

### 2. EPIC 210933299 (K2 Campaign 4)

- **Static Identity & Published Aliases (`receipts/simbad_cds.json`, `receipts/gaia_dr3_gavo.json`):**
  - SIMBAD main ID: `UCAC4 560-007769` (`oid=17421198`, otype `PM*`).
  - Aliases (7): `EPIC 210933299`, `Gaia DR3 63975088358948864`, `Gaia DR2 63975088358948864`, `2MASS J03465708+2155011`, `AP J03465708+2155011`, `LAMOST J034657.09+215501.0`, `UCAC4 560-007769` (plus `TIC 61145203` from input identity).
  - No `K2-xxx` confirmed planet designation in SIMBAD or `exoplanet.eu` (0 rows in `exoplanet.eu`).
- **Event Priority (`P = 32.86733` or `32.15048 d`, `BKJD = 2268.7556` or `2268.0143`):**
  - **SIMBAD literature (6 star refs, 2 child refs on `EPIC 210933299.01`):** `Kruse+2019` (`2019ApJS..244...11K`), `Zink+2021` (`2021AJ....162..259Z`), `GCNS` (`2021A&A...649A...6G`), `Wang+2021` LAMOST K2 (`2021RAA....21..292W`), `Sprague+2022` APOGEE Net (`2022AJ....163..152S`), and `SDSS DR17` (`2022ApJS..259...35A`). SIMBAD records ONLY one child candidate (`EPIC 210933299.01`, the known `8.4044 d` signal) and zero links to `LaCourse & Jacobs (2018)` or `Incha+2023`.
  - **Zooniverse Talk (K2 C4 only, `receipts/zooniverse_k2_details.json`):** Present in *Exoplanet Explorers* (`ianc2/exoplanet-explorers`, `project-3757`):
    - Discussion `320198`, comment `650029` (`@Vidar87`, 2017-07-08): logged ONLY the known inner candidate ("Super-Venus"): `First transit: 2233.704, Period: 8.402 days, Sigma: 14.2, Radius: ~1.25 Re, Temperature: 380K`.
    - **No mention** of any second candidate, `BKJD ~ 2268.0–2268.8`, or `~32.15 / 32.87 d` period.
  - **AI platforms, Zenodo, Crossref, Europe PMC:** Zero matches across Skydex, Exofinder (6,900 entries), H Company, Zenodo (`occulta` 24440416 + general search), Crossref, and Europe PMC.
- **Rotation, Multiplicity & Neighbors (`receipts/gaia_dr3_gavo.json`, `receipts/simbad_details.json`):**
  - **Astrometry / multiplicity:** Gaia DR3 `G = 14.890`, `plx = 10.779 ± 0.035 mas` (~92.8 pc), `RUWE = 1.132`, `astrometric_excess_noise = 0.097 mas`, `phot_bp_rp_excess_factor = 1.412` (normal for `BP-RP = 2.50`), `RV = -15.56 ± 4.73 km/s`. Zero co-moving companions within `10'` (the one parallax-matched star at `518"` has `ΔPM = 60.5 mas/yr`, unrelated). Note `sample.csv` shows `ao=False` (no archival speckle/AO imaging flagged).
  - **Neighbors (`<=30"`):** Zero Gaia DR3 sources within `18"`. Two faint background stars within `30"`: `18.66"` (`G = 19.40`, `ΔG = +4.51`, `plx = 0.51 mas`) and `29.21"` (`G = 17.15`, `ΔG = +2.26`, `plx = 0.79 mas`).
  - **Rotation:** No `mesRot` or `mesVar` entries in SIMBAD, and no SIMBAD link to `Reinhold & Hekker (2020)`.

---

### 3. GJ 393 / EPIC 248432941 (K2 Campaign 14)

- **Static Identity & Published Aliases (`receipts/simbad_cds.json`, `receipts/gaia_dr3_gavo.json`):**
  - SIMBAD main ID: `BD+01  2447` (`oid=1713683`, otype `PM*`, 369 bibliographic refs).
  - Key aliases (50 total in SIMBAD): `GJ 393`, `Gl 393`, `HIP 51317`, `TIC 277888583`, `Gaia DR3 3855208897392952192`, `2MASS J10285555+0050275`, `Karmn J10289+008`, `LHS 2272`, `Ross 446`, `LTT 12805`, `NLTT 24467`, `G 162-60`, `G 55-24`, `CNS5 2567`, `TYC 246-1068-1`, `UCAC4 455-050081`.
  - **Alias gap noted:** `EPIC 248432941` is **not** indexed in SIMBAD's alias table for `BD+01 2447`; bibliography searches therefore queried all primary aliases (`EPIC 248432941`, `GJ 393`, `Gl 393`, `BD+01 2447`, `HIP 51317`, `Karmn J10289+008`, `TIC 277888583`, `Gaia DR3 3855208897392952192`).
- **Event Priority (`BKJD = 3118.675`, potential aliases `P = 39.84443, 82.17772, 62.61247 d`):**
  - **Known prior planet claims (excluded from novelty):**
    1. **`GJ 393 b` (`P = 7.02679 d`):** RV terrestrial planet (`M sin i = 1.71 ± 0.24 M_E`), discovered by `Amado et al. (2021)` (`2021A&A...650A.188A`, DOI `10.1051/0004-6361/202140633`; also in `exoplanet.eu` and SIMBAD `Pl?`). Reported as **non-transiting** in K2 C14 photometry; K2 data were used in Amado+2021 to establish the stellar rotation period (~34 d).
    2. **`GJ 393 c` (`P = 731.6 d`):** Listed in `exoplanet.eu` VO TAP (`receipts/exoplanet_eu.json`) as a 2026 RV discovery (`HIP 51317 c`, `P = 731.6 d`, `M = 0.06 M_J`, `M sin i = 0.052 M_J`).
  - **Audited C14 transit event (`BKJD = 3118.675`; `39.84 / 62.61 / 82.18 d` aliases):**
    - **No prior published transit or planet-candidate claim found** at `BKJD ~ 3118.7` or at `P ≈ 39.84, 62.61, 82.18 d` across SIMBAD (369 star refs, 10 `GJ 393 b` refs; zero links to `LaCourse & Jacobs 2018` or `Incha+2023`), `exoplanet.eu`, Crossref, Europe PMC, Zenodo (`occulta` 24440416 + general search), Zooniverse non-TESS K2 Talk (0 hits across all aliases), Skydex, Exofinder (6,900 entries), and H Company.
    - Note: `Mignon+2024` (`2024A&A...689A..32M`, HARPS M dwarfs I) and `Mignon+2025` (`2025A&A...700A.146M`, HARPS II) re-analyzed HARPS RVs of GJ 393 alongside 197 M dwarfs without proposing a ~40–82 d planet candidate for GJ 393 (their 3 new candidates are around GJ 300, GJ 654, and GJ 739).
- **Rotation, Multiplicity & Neighbors (`receipts/simbad_details.json`, `receipts/gaia_dr3_gavo.json`, `receipts/simbad_abstracts_crossref.json`):**
  - **Stellar Rotation (KEY CAUTION):** Multiple independent studies report **`P_rot ≈ 31.7–34.2 d`**:
    - `Amado+2021` (`2021A&A...650A.188A`): **`P_rot ≈ 34 d` (`34.15 ± 0.22 d`)** from K2 C14 photometry, plus a **"forest of peaks in the periodogram of the RVs at around the 34 d rotation period"** during earlier epochs.
    - `Shan+2024` (`2024A&A...684A...9S`, CARMENES VII, SIMBAD `mesVar`): **`P_rot = 31.72 d`**.
    - `Zúñiga-Fernández+2021` (`2021A&A...645A..30Z`, SACY VIII, SIMBAD `mesVar`): **`P_rot = 31.9 d`**.
    - `Díez Alonso+2019` (`2019A&A...621A.126D`, CARMENES IV) & `Kemmer+2025` (`2025A&A...697A.225K`, CARMENES activity cluster analysis) also analyze its rotational activity; SIMBAD `mesRot` gives `v sin i = 2.28 ± 0.20 km/s` (`2019A&A...629A..80H`) and `2.81 ± 0.21 km/s` (`2024A&A...687A.205M`).
    - Because `P_rot ≈ 31.7–34.2 d` lies close to the `39.84443 d` alias and `2 P_rot ≈ 63.4–68.3 d` lies close to the `62.61247 d` alias, rotational modulation / spot-crossing / activity-cycle harmonics should be carefully checked in any downstream (non-blind) analysis.
    - Moving-group association: historically linked to AB Doradus / Pleiades / Local Association in SIMBAD `h_link`, though `Amado+2021` estimates an older age (`> 700 Myr`).
  - **Multiplicity & Neighbors:** Thoroughly vetted as an **isolated single M2V star**:
    - Gaia DR3: `G = 8.676`, `plx = 142.095 ± 0.021 mas` (7.04 pc), `RUWE = 0.884`, `astrometric_excess_noise = 0.103 mas`, `phot_bp_rp_excess_factor = 1.392`, `RV = +7.98 ± 0.19 km/s`.
    - Zero Gaia DR3 neighbors within `29"` (nearest source at `29.78"`, `G = 16.24`, `ΔG = +7.56 mag`, background `plx = 0.91 mas`); zero co-moving companions within `10'`.
    - High-contrast/speckle & astrometric literature: no resolved stellar companion in POKEMON speckle surveys (`Clark+2024` `2024AJ....167..174C`, `Clark+2026` `2026AJ....172...40C`), CARMENES IX multiplicity census (`Cifuentes+2025` `2025A&A...693A.228C`), `'Alopeke` speckle (`sample.csv`), `Kervella+2019` PMa (`2019A&A...623A..72K`), and JWST NIRCam coronagraphy (`Bogat+2025` `2025AJ....170..225B`).

---

## Service Coverage & Limitations Receipt

- **Succeeded (HTTP 200):** SIMBAD Harvard TAP (`simbad.cfa.harvard.edu`), GAVO DC Gaia DR3 TAP (`dc.g-vo.org`), Paris Observatory `exoplanet.eu` VO TAP (`voparis-tap-planeto.obspm.fr`), Zooniverse Panoptes & Talk API (`www.zooniverse.org`, `talk.zooniverse.org`), Zenodo REST API (`zenodo.org`), Crossref REST API (`api.crossref.org`), Europe PMC REST API (`www.ebi.ac.uk`), `skydex.org` (sitemap + K2/exoplanet pages), `exofinder.com/feed.xml` (full 6,900-entry stream), `hcompany.ai`, `paulbarbaste.com`.
- **Unavailable / avoided without retries:**
  - VizieR Harvard (`vizier.cfa.harvard.edu`): avoided per reported outage.
  - CDS Strasbourg (`simbad.cds.unistra.fr`, `vizier.cds.unistra.fr`): returned maintenance HTTP 404 (`Last-Modified: Tue, 10 Nov 2026`); NAOJ/IUCAA VizieR mirrors timed out.
  - ARI Heidelberg Gaia TAP: HTTP 500 servlet error; replaced by GAVO DC `gaia.dr3lite`.
  - Direct publisher HTML (`aanda.org`, `iopscience.iop.org`): HTTP 403 WAF; replaced by SIMBAD `ref.abstract` + Crossref API + SIMBAD `has_ref` cross-index checks.
  - Because VizieR mirrors were offline, raw row-by-row checks of machine-readable tables for `LaCourse & Jacobs (2018)`, `Reinhold & Hekker (2020)`, and `Kruse+2019 / Zink+2020/2021` relied on SIMBAD `has_ref`/`h_link` cross-indexing (which indexes all three K2 candidate papers and shows only `.01` for 211510580 and 210933299, and zero links to `2018RNAAS...2...28L`, `2020A&A...635A..43R`, or `2023MNRAS.523..474I`) plus web search.

---

## Reproducible Scripts & Receipts (`./bibjoint/`)

All scripts use relative paths, anonymous public GET/POST, single-CPU execution, and strict exclusion of C18/TESS epochs:

- `bibjoint/query_simbad.py` -> `bibjoint/receipts/simbad_cds.json`
- `bibjoint/query_simbad_details.py` -> `bibjoint/receipts/simbad_details.json`
- `bibjoint/query_simbad_abstracts_and_crossref.py` -> `bibjoint/receipts/simbad_abstracts_crossref.json`
- `bibjoint/query_gaia_gavo.py` -> `bibjoint/receipts/gaia_dr3_gavo.json`
- `bibjoint/query_exoplanet_eu.py` -> `bibjoint/receipts/exoplanet_eu.json`
- `bibjoint/query_zooniverse_k2.py` -> `bibjoint/receipts/zooniverse_k2_talk.json`
- `bibjoint/query_zooniverse_details.py` -> `bibjoint/receipts/zooniverse_k2_details.json`
- `bibjoint/query_zenodo_bib.py` -> `bibjoint/receipts/bib_indices.json`
- `bibjoint/query_ai_platforms.py` -> `bibjoint/receipts/ai_platforms_probe.json`
- `bibjoint/query_skydex_exofinder_h.py` -> `bibjoint/receipts/ai_platforms_audit.json`
- `bibjoint/audit_deep_sources.py` -> `bibjoint/receipts/deep_sources_audit.json`
- `bibjoint/audit_zenodo_hcompany_occulta.py` -> `bibjoint/receipts/zenodo_hcompany_occulta.json`
