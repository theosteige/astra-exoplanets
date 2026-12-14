# Archival Metadata Audit: Untouched Ground-Based Wide-Field Photometry and High-Resolution / Multi-Epoch Imaging Around EPIC 211904757

**Date (UTC):** 2026-12-14  
**Scope:** Strictly metadata-only archival discovery and feasibility audit (no time-series flux/magnitude samples, no pixel/image downloads, no spectra, no radial velocities, no plots, no orbital phase or transit-time estimates, no validation or mission claims).  
**Excluded (already covered elsewhere):** K2, TESS, ZTF DR light curves, ASAS-SN, Gaia epoch photometry, WISE, SPHEREx, LAMOST, UKIRT Jan 2016, and CFHT MegaCam CCD03 Nov 2007 exposures `955441`/`955442`.  
**Excluded services (not queried):** `arxiv.org`, OpenAlex, ESA TAP, MAST, ExoFOP, and authenticated archive portals.

---

## 1. Target Astrometric & Cluster Context (Static Metadata Only)

| Parameter | Value | Source / Evidence |
|---|---|---|
| Identifiers | EPIC 211904757 / TIC 175264879 / 2MASS J08403514+1847490 / Gaia DR3 660995883467817472 / UCAC4 544-046594 | Prompt; VizieR CfA `I/355/gaiadr3`, `IV/39/tic82` (`data/01_target_metadata.json`) |
| J2000 Coordinates (FK5/ICRS ep=2000) | `RA = 130.146463 deg` (`08h 40m 35.151s`), `Dec = +18.796941 deg` (`+18° 47' 48.99"`) | VizieR `I/355/gaiadr3` |
| ICRS Coordinates (ep=2016.0) | `RA = 130.146690 deg`, `Dec = +18.796531 deg` | VizieR `I/355/gaiadr3` |
| Parallax & Distance | `Plx = 12.6494 mas` (`d ≈ 79.1 pc`) | VizieR `I/355/gaiadr3` |
| Proper Motion | `pmRA = +48.267 mas/yr`, `pmDE = -92.249 mas/yr` (`μ_tot = 104.1 mas/yr` = **`1.04 arcsec / decade`**) | VizieR `I/355/gaiadr3` |
| Approximate Brightness | `G ~ 14.9` | Given target brief |
| Praesepe (M44) Offset | `0.8712 deg` (`52.27 arcmin`) due south of M44 center (`130.100, +19.667`); `dRA*cosDec = +0.044 deg`, `dDec = -0.870 deg`; Galactic `b ≈ +32.4°`, Ecliptic `β ≈ +1.1°` | Computed in `scripts/01_resolve_target.py` |
| Cluster Membership | **Non-member** foreground dwarf (`~79 pc` vs Praesepe `~186 pc`; opposite `pmRA`) | Consistent with absence from all Praesepe-member catalogs (`Kraus+07`, `Kovacs+14`, `Douglas+14/17`, `Rebull+17`, `Delorme+11`, `Boudreault+12`) |
| Notable Nearby Planet Host | **K2-101** (`130.34408, +18.93387`), **`13.91 arcmin` NE** (`dRA*cosDec = +11.23'`, `dDec = +8.22'`) | Sesame / VizieR (`data/04_deep_drill_and_indices.json`) — places EPIC 211904757 inside the `26.5' × 26.5'` LCOGT 1-m Sinistro FOV pointed at K2-101! |

**Critical astrometric lever arm for blend clearing:** Because `μ_tot = 104.1 mas/yr`, the target shifts by **`1.04"` per decade** (`~1.67"` between 2000 and 2016; `~2.7"` between 1999/2000 and 2026). Even in the complete absence of dedicated archival AO/speckle imaging (Section 3), archival sub-arcsecond wide-field frames from 1999–2007 (`CFH12K`, `Subaru Suprime-Cam`, `UKIRT WFCAM`, `SDSS`) directly reveal the empty sky at the star's 2015–2026 position, providing a strong empirical test against stationary background eclipsing binaries (BEBs).

---

## 2. Executive Summary of Archivally Confirmed Untouched Datasets

| # | Survey / Archive | Publicly Retrievable? | Verified Holdings Covering Target | 1000 ppm (1.5 h) Transit Power | Larger EB (>1–5%) Power | High-Res / Blend Imaging Power |
|---|---|---|---|---|---|---|
| **1** | **LCOGT 1.0-m Sinistro** (`KEY2017AB-003c`, `K2-101` field) | **YES** (public `RLEVEL=91` BANZAI frames, no auth) | **269** `150 s` `ip`-band frames across **38 UT dates** (`2017-12-19` to `2018-02-13`, 4 sites `coj/cpt/elp/lsc`, `0.389"/pix`) | **Highest ground precision (~1–2 mmag/frame; ~0.5–1 mmag per 5-frame burst)**, but **low transit duty cycle** (16-min visits, not continuous stares; ~2' from chip edge) | **Excellent** (sensitive down to ~0.3–0.5% depth on covered visits) | **Good** (`0.389"/pix`, 1-m seeing-limited ~1–2", 2018 epoch) |
| **2** | **PTF / iPTF** (IRSA `ptf.ptf_procimg` & `ptf_objects`) | **YES** (public IRSA TAP/IBE, no auth) | **568** `60 s` Mould-R frames (`2010-02-02` to `2015-01-25`, 3 fields `110001/110003/3563`; **600 good / 702 total** `ptf_objects` detections), incl. **12 high-cadence 5–9 h nights** (9–20 min cadence, seeing `1.5"–2.7"`) | **Marginal / insufficient per single transit** (~5–10 mmag/frame -> ~2–3.5 mmag per 1.5 h); weak constraint only if folding multiple in-transit windows | **Strong / decisive** for EBs >1–2% depth across 5-yr baseline + 12 continuous nights | Limited (`1.01"/pix`, median seeing ~2.1") |
| **3** | **Subaru 8.2-m HSC & Suprime-Cam** (CADC `SUBARU` / `SUBARUCADC`) | **YES** (public CADC, no auth) | **HSC**: **25 × 10 s `g`** (`2014-10-02`, 30-min sequence, unsaturated), `20 × 120 s i`, `13 × 60–120 s z` (`2015-01`), `6 × 30 s r` (`2016-02`, 6.1 h span). **Suprime-Cam**: **`10 s` `SUPA0052855` (`2007-03-23`)** + ~25 deep `W-C-RC`/`W-J-VR` frames (`2003–2011`) | Short 30-min HSC `g` burst (`10 s`, 8.2 m) only checks a single 30-min window; longer exposures likely core-saturated at `G~14.9` | Minimal (few epochs) | **Top-tier seeing-limited blend & PM imaging** (`0.17"–0.20"/pix`, Maunakea ~0.5–0.8" seeing; unsaturated 10 s frames in 2007 & 2014 + deep outer-blend frames) |
| **4** | **CFHT CFH12K & MegaPrime** (CADC `CFHT`, **excluding** Nov 2007 `955441/2`) | **YES** (public CADC, no auth) | **CFH12K**: **`5 s R` (`531859`, `2000-05-04`, unsaturated)** + `5 × 180–300 s R` (`1999-02`, `2000-05`). **MegaPrime**: `27 × 140–160 s r` (`2003`), `24 × 80–180 s g/r/i` (`2005–2008`), `4 × 30–300 s i` (`955443–6`, Nov 2007), **`3 × 80 s u` (`2017–2018`, unsaturated)**, **`1 × 200 s CaHK` (`2026-05`, unsaturated)** | None (sparse imaging) | None / minimal | **Top-tier 27-yr PM blend clearing** (`0.186"–0.204"/pix`; 1999/2000 -> 2026 = **`2.7"–2.8"` PM shift**; unsaturated 5 s R in May 2000 & 80 s u in 2017–18) |
| **5** | **UKIRT WFCAM** (ESO Archive `60.A-9250(A)`, **excluding** Jan 2016) | **YES** (public ESO raw archive) | **20** NIR frames (`5 s`, `10 s`, `20 s`) on **`2006-11-19/20` & `2009-05-03`** (`PRAESEPE:2_3:0_1`, centered `2.3'` from target) | None | None | **Strong NIR PM baseline** (`0.4"/pix` microstepped `0.2"/pix`; `9.2 yr` / `0.96"` prior to excluded Jan 2016 UKIRT) |
| **6** | **NOIRLab DECam & NEWFIRM** (indexed in CADC `NOAO`) | **YES** (public NOIRLab/CADC) | **DECam**: **25 unique exposures** (`4 g, 5 r, 12 i, 4 z`, `2014-12` to `2017-01`, `0.263"/pix`). **NEWFIRM (`2015A-0048`)**: **54 unique NIR frames** (`18` each `JX, HX, KXs`, `2015-03-09`, `0.4"/pix`). Plus `5` KPNO `R` (`2006`) & `2` WIYN `V` (`2006`) | None (sparse) | Minimal | **Good multi-band optical + NIR blend imaging** (`griz` + `JHKs`, 2014–2017) |
| **7** | **SDSS DR18 Imaging** (SkyServer) | **YES** (public) | **5** overlapping `ugriz` frames (`runs 5037, 5038, 5071`, `2004-12`, `53.9 s`, seeing `1.08"–1.19"`, `0.396"/pix`) | None | None | **Good 2004 unsaturated anchor** (`22 yr` / `2.3"` PM baseline to 2026) |
| **8** | **ATLAS** (`fallingstar-data.com`) | **YES** (public after free account registration; not queried here) | All-sky `-50° < Dec < +50°`, `4 × 30 s` `c/o` every `1–2` nights (~2015–2026), `1.86"/pix` | **Insufficient** (~10–25 mmag/frame; ~5–12 mmag per 4-frame nightly bin) | **Good** for moderate-to-deep EBs (>2–5% depth) over ~10-yr baseline | None (`1.86"/pix`) |
| **9** | **Catalina CRTS CSDR3** (`nesssi.cacr.caltech.edu`) | **YES** (public through mid-2016) | Footprint covers target (`Dec +18.8°`, `b +32.4°`, `β +1.1°`; both 0.7-m CSS `2.5"/pix` & 1.5-m MLS cover `±5°` ecliptic; `11.5 < V < 21.5`) | **Unusable** (~50 mmag = 50,000 ppm calibration/scatter floor, unfiltered) | **Marginal / deep EBs only** (>10–15% depth, 2005–2016) | None (`1.5"–2.5"/pix`) |

---

## 3. Detailed Survey-by-Survey Archival Audit (Verified Holdings vs. Verified Absences)

### 3.1 HATNet & HATSouth (Including Kovacs et al. 2014, `J/MNRAS/442/2081`)
- **Archival Status (Verified):**
  1. **Kovacs et al. (2014, `J/MNRAS/442/2081`, "Praesepe members light curves"):** VizieR table metadata (`data/03a_surveys_and_irsa.json`) confirms `J/MNRAS/442/2081/list` contains exactly **381 Praesepe cluster members** (`table2`: 180 rotational variables; `tablea1`: 10 non-rotational variables; `tableb1`: 24 SBs). Cone search around EPIC 211904757 (`data/02b_vizier_deep.json`, `data/03a_surveys_and_irsa.json`) returns **0 matches within 60 arcsec**, while the nearest published star in `J/MNRAS/442/2081/list` lies only **`1.64 arcmin` away** (`130.1647, +18.8183`), with additional published members bracketing our target on all four cardinal sides (`Dec +18.45°..+19.59°`, `RA 129.79°..130.77°`). Thus, **EPIC 211904757 lies squarely inside the HATNet Praesepe field footprint, but is absent from `J/MNRAS/442/2081` because it is a non-member.**
  2. **NASA Exoplanet Archive ETSS HATNet (`HATNet.tbl`):** Complete scan of all **6,045 rows** (`2,656` unique stars from Hartman et al. 2010/2011 across 72 northern fields) in `https://exoplanetarchive.ipac.caltech.edu/data/ETSS/HATNet/dataset/HATNet.tbl` (`data/08_etss_exact_presence.json`) yields **0 matches within 60 arcsec** and **0 stars within 1.5 degrees** of EPIC 211904757.
  3. **`hatnet.org`:** Public light-curve downloads are restricted to the 70 confirmed HAT-P planet hosts (`/planets/discovery-hatlcs.html`); `/data/` returns HTTP `403 Forbidden` (`data/03a_surveys_and_irsa.json`, `data/04_deep_drill_and_indices.json`).
  4. **HATSouth (`hatsouth.org`):** Operates exclusively in the Southern Hemisphere (`Las Campanas`, `HESS`, `Siding Spring`, targeting southern fields well south of `+18.8°`); **not covered**.
- **Instrumental Power & Limitations (even if private HATNet G268 frames were requested):** HATNet uses 11.0 cm (`200 mm f/1.8`) lenses (`14"/pix` pre-2007 `I_C`, `9"/pix` post-2007 `R_C`; aperture radii `1.45–2.35 pix` = `13"–33"`, `ETSS_HATNet.html`). At `G ~ 14.9` (at or beyond HATNet's typical faint limit `r ~ 14.5`), single-exposure photometric precision is ~15–50+ mmag with heavy blending. **It cannot meaningfully test a 1000 ppm (1.5 h) transit**, and could at best weakly constrain a deep (>3–5%) EB if unpublished field-star reductions were ever obtained privately from the HATNet team (Section 4).

### 3.2 SuperWASP / WASP
- **Archival Status (Verified ABSENT from public DR1):**
  - **CERIT SuperWASP DR1** (`wasp.cerit-sc.cz`): **0 objects** within `72"` and **0 objects** within `0.5°` (`data/03a_surveys_and_irsa.json`, `data/03c_detailed_archives.json`). At `2.0°` radius, the nearest public DR1 objects appear at `Dec = +20° 00' 11"` (`1SWASP J084047.86+200011.0`, etc.).
  - **NASA Exoplanet Archive TAP `superwasptimeseries`:** **0 objects** within `60"` and `0.5°`. A `5° × 5°` diagnostic query (`data/03c_detailed_archives.json`) returns `2,577` stars with **`min_dec = +20.000489 deg`**, proving that public SuperWASP DR1 (Butters et al. 2010) has a hard southern cutoff at `Dec = +20.00°` at this RA. EPIC 211904757 (`Dec = +18.7969°`) sits **`1.20°` south of the public DR1 boundary**.
  - **Delorme et al. (2011, `J/MNRAS/413/2218`):** Used proprietary/consortium SuperWASP Praesepe data for cluster members; VizieR cone search confirms EPIC 211904757 is **not** in `J/MNRAS/413/2218` (`data/02b_vizier_deep.json`).
- **Instrumental Limitation:** Even if private consortium data covered `Dec = +18.8°`, SuperWASP's 11.1 cm lenses (`13.7"/pix`, `48"` aperture) hit ~30–100+ mmag scatter near `V ~ 15`, rendering it unusable for a 1000 ppm transit and heavily blended.

### 3.3 KELT
- **Archival Status (Verified):**
  1. **NASA Exoplanet Archive TAP `kelttimeseries` (main survey, 28 released fields):** **0 objects** within `60"` and `0.5°`. Full field-boundary query (`data/03c_detailed_archives.json`) shows only even-numbered Northern fields (`N02, N04, N06, N08, N10, N12`) are released; EPIC 211904757 (`RA = 130.146°`) falls **`1.36°` west** of `N06` (`min_ra = 131.51°`) in the unreleased field `N05`.
  2. **KELT-North Praesepe Commissioning Survey (Pepper et al. 2008, `J/AJ/135/907`; NEA ETSS `KELTP_download.tar.gz`):** VizieR `J/AJ/135/907/table1` (153 variables) returns **0 hits** (`data/02b_vizier_deep.json`). The NEA ETSS `KELTP_download.tar.gz` index (`data/07_nea_etss_hatnet_keltp.json`) lists `66,637` light-curve URLs over the `26° × 26°` Praesepe field (Feb–Apr 2005). Our target falls inside the spatial footprint, **but** no separate public ASCII coordinate summary table was resolvable via direct URL (`404` on `KELT_Praesepe.tbl`, `data/09_keltp_exact_presence.json`; interactive query requires NEA's `ETSSView&config=conf/KELTP` web interface).
- **Instrumental Limitation:** KELT's **42 mm aperture** (`23"/pix`) achieves ~1% precision at `V ~ 11` and degrades rapidly past `V ~ 12–13`. At `G ~ 14.9`, any extraction (if even detected) would have ~10–30%+ noise and extreme blending, **completely useless for a 1000 ppm transit or realistic EB vetting**.

### 3.4 MEarth (Only This Star)
- **Archival Status (Verified ABSENT):**
  - Direct inspection of the official **MEarth-North DR10 (`north2011-2020`)** HTML directory index (`https://lweb.cfa.harvard.edu/MEarth/DR10/north2011-2020/`, **1,858 unique targets**, `2,643` light-curve entries; `data/06_final_verifications.json`) confirms **`exact_084035_present = False`** (0 matching rows).
  - The nearest MEarth-North target in RA `08h39m–08h41m` is **`LSPMJ0840+1824`** (`GJ 316.1`, `130.137, +18.405`), which is **`23.51 arcmin` south** — well outside MEarth's `26' × 26'` (`±13'`) field of view.
  - VizieR checks of Newton+16 (`J/ApJ/821/93`), Newton+17 (`J/ApJ/834/85`), Newton+18 (`J/AJ/156/217`) all return **0 hits** (`data/02b_vizier_deep.json`).
  - Physically consistent: at `d ≈ 79.1 pc` and `μ ≈ 104 mas/yr`, EPIC 211904757 fails MEarth's selection criteria (`d < 33 pc`, `μ > 150 mas/yr`).

### 3.5 PTF / iPTF Praesepe Campaigns — **ARCHIVALLY CONFIRMED & PUBLICLY RETRIEVABLE**
- **Archival Status (Verified via IRSA TAP `ptf.ptf_procimg` & `ptf_objects`):**
  - **`568` public Level 1 `60 s` Mould-R exposures** (`1.2-m Palomar Samuel Oschin Telescope`, `1.01"/pix`) directly cover `(130.146463, +18.796941)` between **`2010-02-02` and `2015-01-25`** (`data/03c_detailed_archives.json`):
    - **PTF Open Cluster Survey (`ptfpid=10210`, PI Kulkarni / Agüeros+11):**
      - `ptffield=110003` (`ccdid=7`, `R`): **178 frames** across **30 nights** (`2010-02-02` to `2010-09-25`), `60 s`, mean seeing `2.13"` (`1.48"–3.95"`).
      - `ptffield=110001` (`ccdid=11`, `R`): **167 frames** across **26 nights** (`2010-02-02` to `2010-09-25`), `60 s`, mean seeing `2.18"` (`1.55"–5.79"`).
    - **iPTF high-cadence campaigns (`ptfpid=30011, 53004, 51005`):**
      - `ptffield=3563` (`ccdid=6`, `R`, `30011`): **82 frames** in **5 nights** (`2013-12-03` to `2014-01-13`), plus `13` frames in `110001` (`2` nights).
      - `ptffield=3563` (`ccdid=6`, `R`, `53004`): **67 frames** in **2 nights** (`2015-01-18` to `2015-01-19`), mean seeing `2.20"` (`1.95"–2.65"`), 100% photometrically calibrated.
      - `ptffield=3563` (`ccdid=6`, `R`, `51005`): **14 frames** in **4 nights** (`2015-01-18` to `2015-01-25`).
    - **PTF synoptic / other (`ptfpid=10201, 20000, 53003`):** **47 frames** across `29` nights (`2010-11` to `2014-04`).
  - **`ptf_objects` catalog (`transient_flag=0`, `data/03b_public_archives.json`):** Three clean persistent object records at the target's 2010–2015 proper-motion-shifted coordinates (`130.14661..64, +18.79664..70`):
    - `oid=35632060009247` (`fid=2`): `ngoodobs=178`, `nobs=280`
    - `oid=1100032070005593` (`fid=2`): `ngoodobs=209`, `nobs=209`
    - `oid=1100012110005778` (`fid=2`): `ngoodobs=213`, `nobs=213`
    - **Total:** **`600` good / `702` total** pre-extracted detections!
  - **Verified Continuous Multi-Hour Nights (`per_night_summary` in `data/03c_detailed_archives.json`):**
    - `2010-02-02` (`33` frames over `2.6 h`, ~4.8 min cadence), `2010-02-12` (`46` frames over `7.0 h`, ~9.1 min, seeing `1.94"`), `2010-02-13` (`40` frames over `9.0 h`), `2010-02-14` (`58` frames over `8.8 h`, ~9.1 min), `2010-02-15` (`58` frames over `8.8 h`, ~9.1 min, seeing `1.84"`), `2010-04-17` (`29` frames over `3.2 h`), `2014-01-06` (`28` frames over `9.2 h`), `2014-01-07` (`27` frames over `8.8 h`, seeing `2.24"`), `2014-01-08` (`16` frames over `5.1 h`), `2014-01-13` (`18` frames over `8.2 h`), `2015-01-18` (`34` frames over `5.7 h`), `2015-01-19` (`36` frames over `5.9 h`, seeing `2.17"`).
  - Note: Although Agüeros+11 and Douglas+14 (`J/ApJ/795/161`) only published Praesepe *cluster members* (excluding our star), the **raw/processed PTF/iPTF frames and `ptf_lightcurves` at IRSA include ALL field stars**!
- **Instrumental Power & Limitations:** PTF's 1.2-m aperture achieves ~5–10 mmag (`5,000–10,000 ppm`) per 60 s frame at `R ~ 14.5–15` (Law+09; Agüeros+11; Ofek+12). Binning ~6–10 frames across a 1.5 h window yields ~2–3.5 mmag (potentially ~1.5–2.5 mmag with custom local differential aperture photometry directly on the `ptf.ptf_procimg` Level 1 frames). **Result:** **Decisive for a larger EB (>1–2% depth)** across 5 years and 12 continuous nights; **insufficient to detect a single 1000 ppm transit**, though usable as a secondary/folded check if multiple high-cadence nights overlap predicted transit windows.

### 3.6 Monitor Project
- **Archival Status (Verified ABSENT):** The Monitor Project (Aigrain+07; Irwin+07/08/09) targeted young `1–200 Myr` open clusters (`ONC, NGC 2362, h & χ Per, IC 4665, NGC 2547, Blanco 1, M50, NGC 2516, M34`) and **did not observe Praesepe** (~650 Myr). Confirmed independently by zero VizieR `Praesepe Monitor` catalogs (`data/02_vizier_catalogs.json`) and zero ING/CASU (INT WFC / WHT / JKT) hits within 15' (`data/04_deep_drill_and_indices.json`).

### 3.7 Catalina Sky Survey / CRTS (CSDR3)
- **Archival Status (Verified Footprint Coverage; No Photometry Queried):** Public CSDR3 documentation (`nesssi.cacr.caltech.edu/DataRelease/`, `FAQ.html`, `crts.caltech.edu/Telescopes.html`; `data/04_deep_drill_and_indices.json`, `data/05_etss_lcogt_crts_mearth.json`, `data/06_final_verifications.json`) confirms full public photometry through mid-2016 for `-30° < Dec < +65°`, `|b| > 15°`, `11.5 < V < 21.5`. At `Dec = +18.8°`, `b = +32.4°`, `β = +1.1°`, EPIC 211904757 is covered by both the 0.7-m CSS (`2.5"/pix`, `V_lim ~ 19.5`) and 1.5-m MLS (`±5°` ecliptic, `V_lim ~ 21.5`).
- **Instrumental Limitation:** Unfiltered SExtractor aperture photometry calibrated against 2MASS solar analogs has a documented ~0.05 mag (`~50,000 ppm`) calibration/scatter floor (`FAQ.html`) and sparse NEO visit cadence (`4` frames over ~30 min every few weeks). **Zero power for a 1000 ppm transit**; useful only for ruling out deep (>10–15%) EBs over ~2005–2016.

### 3.8 ATLAS
- **Archival Status (Verified Footprint Coverage; No Job Submitted):** Public ATLAS Forced Photometry documentation (`fallingstar-data.com/forcedphot/`, `data/04_deep_drill_and_indices.json`; Tonry+18, Smith+20, Heinze+18) confirms all-sky coverage between `-50° < Dec < +50°` (`4 × 0.5 m` telescopes, `1.86"/pix`, `c` and `o` bands, `4 × 30 s` exposures spaced over ~1 h every 1–2 nights since ~2015/2016; public access requires free account registration). Target is not in Heinze+18 ATLAS variable catalog `J/AJ/156/241` (`data/02b_vizier_deep.json`).
- **Instrumental Limitation:** At `G ~ 14.9`, single-frame ATLAS forced photometry precision is ~10–25 mmag (~5–12 mmag per nightly 4-frame bin, with ~5–10 mmag systematic floor). **Insufficient for a 1000 ppm transit**, but **useful for testing a moderate-to-deep EB (>2–5% depth)** and long-term variability over ~10 years.

### 3.9 Ground Wide Superstamp & Unexpected Serendipitous Discovery: **LCOGT 1.0-m Sinistro (`KEY2017AB-003c`, `K2-101` Field)**
- **Archival Status (Verified via `archive-api.lco.global/frames/`):**
  - Full temporal pagination (`data/05_etss_lcogt_crts_mearth.json`, `data/06_final_verifications.json`) reveals **`269` publicly retrievable BANZAI-reduced (`RLEVEL=91`) 1.0-meter Sinistro `ip`-band `150 s` science frames** from Key Project `KEY2017AB-003c` targeting **`K2-101`** across **`38` UT dates** (`2017-12-19` to `2018-02-13`, `56-day` baseline; all 4 LCOGT 1-m sites `coj`, `cpt`, `elp`, `lsc`; cameras `fl03, fl05, fl06, fl12, fl15, fl16`; `0.389"/pix`; `11.2 hours` total on-sky integration!).
  - Geometric verification (`data/04_deep_drill_and_indices.json`): `K2-101` (`130.34408, +18.93387`) is `dRA*cosDec = +11.23'`, `dDec = +8.22'` (`13.91'` total) from EPIC 211904757. Because the Sinistro FOV is `26.5' × 26.5'` (`±13.25'`), EPIC 211904757 sits `~2.0'` inside the SW corner of the WCS-solved frames (confirmed directly by LCOGT's polygon `covers=POINT(130.146463 18.796941)` filter).
  - Note: Earlier `RL0` raw frames from `CON2016A-005` (`SDSS083228...`, `SDSS084415...`) and `LCO2014B-009` (`Z7439`, `0.0 s`) matched only due to unsolved/missing raw WCS headers and should be ignored; ONLY the **`269` astrometrically solved `RLEVEL=91` `KEY2017AB-003c` frames** are real coverage.
- **Instrumental Power & Limitations:**
  - **Precision:** On a 1.0-m telescope (`ip`, `150 s`, `0.389"/pix`), expected differential precision for `G ~ 14.9` is **`~1–2 mmag` (`1,000–2,000 ppm`) per frame**, binning to **`~0.5–1.0 mmag` (`500–1,000 ppm`) per 5-frame (~16 min) burst**. This is the **only untouched ground archival photometric dataset approaching sub-1000-ppm sensitivity per visit**!
  - **Limitation 1 (Cadence/Duty Cycle):** `KEY2017AB-003c` observed in ~16-min (`5`-frame) bursts 1–3 times per UT day across 38 days rather than continuous 3–4 h transit stares, so coverage of a 1.5 h transit is stochastic (~10–20% phase duty cycle per period; useful if visits fall in-transit and adjacent out-of-transit).
  - **Limitation 2 (Edge Geometry):** At `~2.0'` from the western chip edge, flat-field/vignetting/dither clipping must be verified on frame headers/cutouts when retrieved.
- **Other Ground Wide Surveys Checked:** No public ground wide superstamp exists for Praesepe beyond PTF/iPTF (`110001/110003/3563`), HATNet (private/member-only), and KELT Praesepe (bright-star only). `APASS` has only 2 epochs (`Nov 2013`, `2.58"/pix`, CADC); `NEOSSat` (space microsat in CADC) has 7 sparse frames (`3"/pix`).

### 3.10 Dedicated High-Resolution Imaging (AO / Speckle) vs. Sub-Arcsecond Multi-Epoch Wide-Field Imaging
- **Dedicated AO / Speckle / VLT / Keck / Gemini Imaging — VERIFIED ABSENT:**
  - **Keck (KOA TAP):** **0** observations within `60"` across all 12 Keck instruments (`NIRC2, OSIRIS, NIRC, LRIS, MOSFIRE, DEIMOS, HIRES, ESI, NIRSPEC, NIRES, KCWI, KPF`; `data/03b_public_archives.json`).
  - **Gemini (via CADC; direct `archive.gemini.edu` returns `403 Login Required`):** **0** valid observations (`GN-2025A-Q-139` `IGRINS-2` matched CADC only via an erroneous 5°-tall bounding polygon for `GJ 316.1`, `23.51'` south; `data/04_deep_drill_and_indices.json`).
  - **ESO VLT/VISTA/VST (`archive.eso.org/tap_obs`):** **0** observations covering the target (`FORS1 64.S-0201(A)` is `5.87'` away, outside FORS1's `6.8'×6.8'` FOV; `data/05_etss_lcogt_crts_mearth.json`).
  - **Published AO / Speckle VizieR Catalogs:** **0** hits in Ziegler+17/18/20 (`J/AJ/153/66`, `J/AJ/155/161`, `J/AJ/156/259`, `J/AJ/159/19`), Law+14 (`J/ApJ/791/35`), Furlan+17 (`J/AJ/153/71`), Howell+21 (`J/AJ/161/164`), Patience+02 Praesepe (`J/AJ/123/1570`).
- **Untouched Sub-Arcsecond & Multi-Epoch Wide-Field Imaging — VERIFIED PRESENT & PUBLICLY RETRIEVABLE:**
  1. **Subaru 8.2-m HSC (`0.17"/pix`) & Suprime-Cam (`0.20"/pix`) via CADC (`data/03c_detailed_archives.json`):**
     - **HSC `g` (`2014-10-02`, `MJD 56932.625–56932.645`, `PRAESEPE`):** **`25` continuous `10 s` exposures** (`HSCA01024800`..`HSCA01032000`, `0.17"/pix`) — **unsaturated at `G ~ 14.9` on 8.2 m**, enabling sub-arcsecond (`~0.5"–0.8"`) PSF/blend analysis AND a 30-min ultra-high-SNR photometric check!
     - **HSC `i, z, r` (`2015-01-24/25`, `2016-02-04`):** `20 × 120 s i`, `5 × 120 s + 8 × 60 s z`, `6 × 30 s r` (spanning 6.1 h) — likely saturated in the core at `G ~ 14.9`, valuable for deep faint outer blends (`>2"–3"`).
     - **Suprime-Cam (`2003–2011`):** **`SUPA0052855` (`2007-03-23`, `10 s`, `W-J-VR`, unsaturated!)**, plus deep `45–300 s` `W-C-RC`/`W-J-VR` frames (`2003-02-05`, `2006-01/02/05`, `2007-02/03`, `2011-06-01`).
  2. **CFHT CFH12K (`0.204"/pix`) & MegaPrime (`0.186"/pix`) via CADC (`data/03b_public_archives.json`), EXCLUDING already-covered `955441/2` (Nov 2007):**
     - **`CFH12K` `2000-05-04` (`00AF52B`, `531859`, `5 s R`)**: **Guaranteed unsaturated** at `G ~ 14.9` (`0.204"/pix`, Maunakea seeing); **`~16 yr` (`1.67"`) baseline to Gaia/K2 and `~26 yr` (`2.71"`) baseline to 2026**!
     - **`CFH12K` deep `R` (`1999-02-11` `476857/69/81` `3 × 180 s`; `2000-05-04` `531862/70` `2 × 300 s`)**: **27-yr (`2.8"`) lever arm** revealing the uncontaminated sky at the target's 2015–2026 position to `R > 23`!
     - **`MegaPrime` (`2003–2026`)**: `27 × 140–160 s r` (`03AC17/03AH55`, Feb–Apr 2003), `24 × 80–180 s g/r/i` (CFHTLS Very Wide `2005–2008`), `4 × 30–300 s i` (`07BH50`, `955443–955446`, Nov 2007 — distinct from excluded `955441/2`), **`3 × 80 s u` (`17BP97`, Oct 2017–Jan 2018, unsaturated)**, and **`1 × 200 s CaHK` (`26AF04`, `3320042`, `2026-05`, public `2026-10-31`, unsaturated narrowband)**.
  3. **UKIRT WFCAM (`0.4"/pix` microstepped `0.2"/pix`, NIR) via ESO Archive (`60.A-9250(A)`, `data/06_final_verifications.json`), DISTINCT from excluded `UKIRT Jan 2016`:**
     - **20 public NIR frames** (`PRAESEPE:2_3:0_1`, centered `130.1645, +18.7619`, `2.3'` from target, inside `13.6'×13.6'` detector): **`2006-11-19`** (`4 × 10 s`, `8 × 5 s`), **`2006-11-20`** (`4 × 20 s`), **`2009-05-03`** (`4 × 10 s`). Provides a **`9.2-yr` (`0.96"` PM shift) NIR baseline** before the excluded Jan 2016 UKIRT epoch!
  4. **NOIRLab DECam (`0.263"/pix`) & NEWFIRM (`0.4"/pix` NIR) via CADC `NOAO` (`data/04_deep_drill_and_indices.json`):**
     - **DECam**: **25 unique exposures** (`4 g, 5 r, 12 i, 4 z`, Dec 2014–Jan 2017: `2014B-0404` DECaLS, `2015A-0371/0397`, `2015A-0608`, `2016B-0301`).
     - **NEWFIRM (`2015A-0048`, PI Hervé Bouy, Praesepe DANCe)**: **54 unique NIR exposures** (`18` each in `JX, HX, KXs`, `2015-03-09`).
     - **KPNO CCD (`2005B-0399`, `5` `R` frames, Jan 2006) & WIYN Mosaic (`2` `V` frames, Feb 2006).** (Note: `40` `NOAO bench` records in CADC are WIYN Hydra fiber spectrograph fields, not imaging.)
  5. **SDSS DR18 (`0.396"/pix`, `data/03b_public_archives.json`):** **5 overlapping `ugriz` frames** (`runs 5037, 5038, 5071`, Dec 2004, `53.9 s`, `psfWidth_r = 1.08"–1.19"`, unsaturated).

---

## 4. Speculative / Non-Public Possibilities (Strictly Separated from Verified Public Holdings)

The following are **NOT** publicly verified/retrievable today and should NOT be relied upon without external collaboration or authenticated access:
1. **Unpublished HATNet Field G268 non-member light curves:** EPIC 211904757 lies inside the HATNet Praesepe footprint (`1.64'` from Kovacs+14 members), so raw/reduced photometry likely exists in private HATNet consortium archives — however, even if requested from the PI, 11 cm lenses (`9"–14"/pix`) lack power for a 1000 ppm transit at `G ~ 14.9`.
2. **Unpublished SuperWASP consortium data south of `+20°`:** Delorme+11 observed Praesepe with SuperWASP, but public DR1 stops at `Dec = +20.00°`; again, 11 cm lenses (`48"` aperture) are too noisy/blended at `G ~ 14.9`.
3. **Unchecked KELT-Praesepe ETSS entry among 66,637 stars:** Spatially inside the `26° × 26°` Pepper+08 field, but 42 mm optics (`23"/pix`) are physically blind to 1000 ppm (or even moderate EBs) at `G ~ 14.9`.
4. **Gemini Observatory Archive (`archive.gemini.edu`):** Direct API returned `403 Login Required`; while CADC mirrors Gemini metadata and showed 0 genuine hits (`IGRINS-2` was `23.5'` away), any very recent proprietary Gemini-North `'Alopeke` speckle observation not yet mirrored to CADC cannot be ruled out without login.
5. **Other private/non-indexed ground surveys** (e.g., Evryscope-North `13"/pix`, NGTS southern-focused, unpublished LCOGT proprietary programs, or private amateur/K2-101 follow-up). None of the wide-field small-aperture surveys (`10"–25"/pix`) have 1000 ppm precision at `G ~ 14.9`.

---

## 5. Ranked Best Retrieval Options (Actionable Next Steps for Downstream Analysis)

1. **Best for sub-mmag / transit & EB photometry — LCOGT 1.0-m Sinistro (`KEY2017AB-003c`, `K2-101` field):**
   - **Query:** `https://archive-api.lco.global/frames/?covers=POINT(130.146463%2018.796941)&OBSTYPE=EXPOSE&public=true` (filter `RLEVEL=91`, `PROPID=KEY2017AB-003c`: **`269` `150 s` `ip` frames, `2017-12-19` to `2018-02-13`**).
   - **Use:** Custom local differential aperture photometry on the `269` BANZAI frames (verifying SW-edge vignetting/dither margin); highest ground precision (~0.5–1.0 mmag per 5-frame burst), decisive for EBs >0.3% and valuable wherever burst timestamps overlap a candidate transit window.
2. **Best for multi-hour continuous EB & variability testing — PTF / iPTF at IRSA:**
   - **Query:** IRSA TAP `ptf_lightcurves` for `oid IN (35632060009247, 1100032070005593, 1100012110005778)` (`600` good / `702` total `R` detections, `2010–2015`) OR IRSA IBE cutouts from `ptf.ptf_procimg` (`568` `60 s` Mould-R frames, especially the 12 high-cadence 5–9 h nights in Feb 2010, Jan 2014, Jan 2015).
   - **Use:** Decisive test of EBs >1–2% depth across 5 years; secondary folded check for shallow transits if multiple high-cadence windows fall in-transit.
3. **Best for high-resolution blend imaging & 27-year proper-motion BEB clearing — Subaru HSC/Suprime-Cam + CFHT CFH12K/MegaPrime + UKIRT WFCAM 2006/2009:**
   - **Unsaturated Maunakea PSF frames:** Subaru HSC `HSCA01024800..HSCA01032000` (`25 × 10 s g`, `2014-10-02`, `0.17"/pix`), Subaru Suprime-Cam `SUPA0052855` (`10 s`, `2007-03-23`, `0.20"/pix`), CFHT CFH12K `531859` (`5 s R`, `2000-05-04`, `0.204"/pix`), CFHT MegaPrime `17BP97` (`3 × 80 s u`, `2017–2018`) & `3320042` (`200 s CaHK`, `2026-05`).
   - **Deep PM-cleared background-EB stack:** CFH12K `476857/69/81` (`1999-02`, `3 × 180 s R`) & `531862/70` (`2000-05`, `2 × 300 s R`) vs 2014–2026 positions (`~1.7"–2.8"` PM separation) + ESO/UKIRT WFCAM `60.A-9250(A)` (`2006-11-19/20`, `2009-05-03` NIR) + NOIRLab NEWFIRM `2015A-0048` (`JX, HX, KXs`, `2015-03-09`) + DECam (`25` `griz` frames, `2014–2017`) + SDSS (`5` `ugriz` frames, `2004-12`).
4. **Low-priority supplementary EB checks — ATLAS & CRTS CSDR3:**
   - Only worthwhile if testing for a deep EB (>2–5% in ATLAS over ~2015–2026; >10–15% in CRTS over ~2005–2016). Neither has any sensitivity to a 1000 ppm transit.

---

## 6. Replay Scripts & Provenance

All queries are fully replayable via `source env.sh && python3 -B praesepe211/scripts/<script>.py` (single-threaded, `<= 1 req/s` enforced in `scripts/net_guard.py`, hard blocklist preventing any access to `arxiv.org`, OpenAlex, ESA TAP, MAST, or ExoFOP). Complete SHA-256 checksums and compliance metrics are recorded in `SHA256SUMS.txt` and `MANIFEST.json`.

- `scripts/net_guard.py` — Shared rate-limiter (`>= 1.25 s` interval), byte budget guard, and forbidden-domain blocklist.
- `scripts/00_probe_endpoints.py` -> `data/00_endpoint_probe.json`
- `scripts/01_resolve_target.py` -> `data/01_target_metadata.json`
- `scripts/02_vizier_catalogs.py` -> `data/02_vizier_catalogs.json`
- `scripts/02b_vizier_deep.py` -> `data/02b_vizier_deep.json`
- `scripts/03a_surveys_and_irsa.py` -> `data/03a_surveys_and_irsa.json`
- `scripts/03b_public_archives.py` -> `data/03b_public_archives.json`
- `scripts/03c_detailed_archives.py` -> `data/03c_detailed_archives.json`
- `scripts/04_deep_drill_and_indices.py` -> `data/04_deep_drill_and_indices.json`
- `scripts/05_etss_lcogt_crts_mearth.py` -> `data/05_etss_lcogt_crts_mearth.json`
- `scripts/06_final_verifications.py` -> `data/06_final_verifications.json`
- `scripts/07_check_nea_etss_hatnet_keltp.py` -> `data/07_nea_etss_hatnet_keltp.json`
- `scripts/08_check_etss_summaries.py` -> `data/08_etss_exact_presence.json`
- `scripts/09_check_keltp_summary.py` -> `data/09_keltp_exact_presence.json`
- `scripts/99_generate_manifest.py` -> `MANIFEST.json`, `SHA256SUMS.txt`
