# Metadata-Only Prior-Literature & Archive Audit: TIC 332477926 / TOI-1754.01

- **Audit Date (UTC):** 2026-12-14
- **Scope:** Preliminary screening only (**METADATA ONLY**). No light curves, fluxes, pixel data, images, RV time series, spectra, or individual transit-timing tables (published or unpublished) were downloaded. All reserves preserved. No discovery claims.
- **Workspace & Budget:** All scripts and receipts stored strictly under `./bib1754/` (~11 MB total, `< 70 MB`, `PYTHONDONTWRITEBYTECODE=1`, single-threaded, no git, no subagents).
- **Static Roster Reference:** `./outer/target_list.csv` (line 366): `tic=332477926`, `name=TOI-1754.01`, `Tmag=11.7229`, `R*=0.5933 R_sun`, `M*=0.5826 M_sun`, `Teff=3849 K`, `Rp=2.824 R_earth`, `n=40` (SPOC), `fop_seen=True`, `p_in=47.59 d`, `p_gh=67.84 d`, `p_max=178.90 d`, `p_out=193.80 d`.

---

## 1. Executive Summary

1. **Prior TTV Claim Already Public (Non-Peer-Reviewed, 5 Days Old):**
   - **Giorgio Santoni (2026)** posted a Zenodo preprint/record (**[DOI 10.5281/zenodo.25025663](https://doi.org/10.5281/zenodo.25025663)**, v1.1, **2026-12-09**, replacing `25025418`; concept DOI `10.5281/zenodo.24890337`) and an **ExoFOP Observing Note** (entered 2026-12-06, updated **2026-12-12**, `data tag 486612`) reporting:
     - Statistical validation of TOI-1754.01 via TRICERATOPS (`FPP = 0.0017 ± 0.0007`, `NFPP ~ 7e-10`; flat-bottomed once aligned on TTVs, resolving ExoFOP's `"v-shaped"` note).
     - **Preliminary TTVs across 40 TESS transits (Sectors 14–86, 2019–2024)** with `O–C` from **−45 to +35 min** and a **~1100 d coherent oscillation** — closely matching the `~1083 d` timescale under screening. Crucially, Santoni v1.1 explicitly retracts linear-ephemeris `χ²` (`565 / 38 dof`) as standalone proof (formal errors underestimated; 59/280 null injections match it), reports only moderate permutation-test coherence significance (**FAP ~ 0.4–0.8%**, rising to **0.5–5%** if 2 poorly covered transits are included), and notes a competing periodogram peak at **146 d** (`Δ ln L ~ 10`).
     - Santoni (2026) discusses a **near-2:1 perturber (`P ~ 32.0` or `32.9 d`)** as one possible explanation; **no prior public source claims a near-3:1 (`~48–49 d`) HZ perturber**, nor any additional transiting planet.
   - **Peer-Reviewed Literature / Official Catalogs:** TOI-1754.01 remains an unconfirmed **TESS Planet Candidate (`PC`)** in NEA (`toi` table; 0 rows in `ps`/`pscomppars`), ExoFOP (1 TOI, 0 CTOIs), and SIMBAD (`Pl?`, 19 total references across `TOI-1754` and `TOI-1754.01`; zero confirmation or TTV papers).
2. **Prior Gaia Giant Claim Refuted by Gaia DR4 (Released 2026-12-02) & Multi-Modal Data:**
   - **Kiefer et al. (2025, A&A 702, A77; `arXiv:2409.16993`; VizieR `J/A+A/702/A77/tableb1`, Seq 2678)** proposed a minimum-mass circular-orbit giant companion of **`5.8 M_Jup` at `1.82 AU`** (`ρ = 22.42 mas`, `P ~ 1110–1175 d`; indexed in `exoplanet.eu`'s unconfirmed/candidate index as `TOI-1754 c`, 0 rows in confirmed TAP/CSV).
   - That claim rested **solely** on a marginal **2.7σ** Gaia DR3 `RUWE = 1.280` (`AEN = 0.107 mas`, `pRUWE = 6.50e-3`; non-Hipparcos star so no PMa, DR3 `NSSflag = 0`).
   - **Gaia DR4 (66 months ≈ 1.7–1.8 orbits)** directly refutes it: `RUWE` collapsed from `1.280` → **`1.0697`**, `astrometric_excess_noise` fell 4.3× from `0.1068` → **`0.0251 mas`**, `astrometric_gof_al = 2.41`, and **0 rows** appear across all Gaia DR4 NSS / `gaia_exoplanet_candidates` tables (predicted `α_0 = 0.190–0.213 mas` is ~8× DR4 `AEN` and ~20× `sigma5d_max`). It is also inconsistent with DR2–DR3–DR4 proper-motion stability, APOGEE DR17 (`s_HRV = 7.6 m/s`, 3 visits) + Gaia DR4 RVS (`rv_renormalised_gof = 1.55`, 32 transits) + TRES RV quietness, and yields an LTTE TTV amplitude of only **8.6 s (0.144 min)** (~280× too small for a ~35–45 min TTV).
3. **Stellar Parameters & Kopparapu (2014) Habitable Zone:**
   - Credible reddening-free spectroscopic & empirical determinations tightly constrain `R* = 0.590–0.593 R_sun`, `M* = 0.581–0.619 M_sun`, `[Fe/H] ≈ -0.10 to +0.10`, and `Teff = 3800–4028 K` (`M0V–M1.4V`, `d_DR4 = 81.33 pc` raw / `80.94 pc` ZP-corrected).
   - **Warning:** Gaia DR3 (`4162 K`, `A_0 = 0.70`) and DR4 (`4495 K`, `A_0 = 1.48`, `L_flame = 0.145 L_sun`) GSP-Phot values are severely biased by spurious extinction at `d = 81 pc`, `b = +31.8°` (true `E(B-V) ≤ 0.014–0.042`).
   - A putative **near-3:1 (`~48–49 d`) perturber** (`47.93` or `49.38 d` for `P_TTV = 1083 d`) is **always interior to the conservative Runaway Greenhouse HZ (`P_RG = 63.0–76.8 d`)** and **straddles the optimistic Recent Venus inner edge (`P_RV = 44.2–53.9 d`)**: just inside optimistic HZ for `Teff ≲ 3890 K` (TIC v8.2, Birky+2020, Turtelboom+2026), but interior even to Recent Venus for `Teff ≳ 3920 K` (Gaia DR4 GSP-Spec calib, APOGEE DR17, TRES).
4. **Archival Observations & Community Ledgers:**
   - **No public precision RV time series exists** (Keck/HIRES has only 1 iodine-OUT template exposure; Keck/KPF = 0, NEID = 0, CARMENES DR1 = 0, ESO = 0; FLWO/TRES has 2 recon spectra; APOGEE DR17 has 3 visits; LAMOST DR7 LRS has 2 visits; IRTF/SpeX observed in Turtelboom+2026).
   - **Photometry:** **41 TESS sectors** through S86 (Northern CVZ, `β = +80.66°`; future S117–130 & S132 in May 2027–Jul 2028) + **10 ExoFOP TFOP SG1 ground-based transit uploads** across 7 nights (`2020-04-25` to `2026-05-26`, including **2 active proprietary MuSCAT2/MuSCAT3 transits from April–May 2026**!). **0 HST, 0 JWST** in MAST CAOM.
   - **High-Res Imaging:** 6 ExoFOP observations across 4 facilities (Keck2/NIRC2 AO `Δm = 7.45 @ 0.5″`, CAHA/AstraLux `Δm = 5.3 @ 1″`, SAI-2.5m speckle `Δm = 3.1 @ 1″`, WIYN/NESSI 562/832 nm speckle) — **zero companions detected**.
   - **H Company / Skydex / Exofinder:** All **negative** for TIC 332477926 / TOI-1754. GitHub `derek/transit-trials` PR #329 (2026-12-01) audited the star and found no additional transiting planet.

---

## 2. Target Identity, Aliases & Spelling Variants Audited

All variants below were cross-checked across NEA, ExoFOP, SIMBAD, Gaia DR2/DR3/DR4, VizieR, arXiv, OpenAlex, Crossref, Zenodo, GitHub, and web search:

| Identifier / Alias | Source | Notes |
|---|---|---|
| `TIC 332477926` / `TIC 332477926.01` | TIC v8.2, ExoFOP, NEA | Primary TESS identifier (`Tmag = 11.7229 ± 0.0073`, `contratio = 0.0265`) |
| `TOI-1754` / `TOI 1754` / `TOI-1754.01` | ExoFOP, NEA, SIMBAD | Alerted `2020-02-27`, `TFOPWG = PC`, `P = 16.2143217 ± 6.85e-5 d`, `Rp = 2.824 ± 0.141 R_earth` |
| `TOI-1754 c` | `exoplanet.eu` (unconfirmed index) | Candidate placeholder linked to Kiefer+2025 Gaia candidate; 0 rows in confirmed TAP/CSV |
| `Gaia DR2/DR3/DR4 1422202558064520576` | ESA Gaia TAP, ExoFOP | Identical `source_id` across DR2, DR3, and DR4 (`α=265.594301°`, `δ=+57.447764°` J2017.5) |
| `2MASS J17422264+5726521` / `2M17422264+5726521` | 2MASS, APOGEE DR17, SIMBAD | `J=10.484`, `H=9.810`, `Ks=9.657` |
| `WISE J174222.64+572652.0` | AllWISE, ExoFOP, SIMBAD | `W1=9.559`, `W2=9.560`, `W3=9.442`, `W4=9.147` |
| `LAMOST J174222.65+572652.2` | LAMOST DR7, SIMBAD | 2 LRS spectra (`ObsID 142312148`, `562812148`) |
| `AP J17422264+5726521` | SIMBAD | APOGEE-2 identifier |
| `Karmn J17423+574` | Cifuentes et al. (2024, 2025) | CARMENES Input Catalogue (Carmencita); not in CARMENES DR1 RVs |
| `UCAC4 738-057769`, `APASS 57397932` | ExoFOP, SIMBAD | Optical photometry (`V=13.261±0.195`, `B=14.875±0.028`) |
| `SDSS DR9 1237655747242688521` / `SDSS J174222.65+572652.1` | ExoFOP, Zhang+2023 | `u=16.780`, `g=15.122`, `r=12.977`, `i=12.312`, `z=12.597` |
| `T001754` | KOA (Keck/HIRES) | TKS `2021A_U111` target name |
| `TIC 332477928` *(typo)* | ExoFOP 2024-06-11 LCO uploads | Mis-typed in filenames for tags `441190`/`441191` (`relles`); checked in arXiv (0 hits) |

*(Disambiguation: `Kepler-1754 b` / `KOI-1494` / `TIC 27532561` and `KOI-1754` / `Kepler-1768` are unrelated Kepler systems.)*

---

## 3. Prior Literature, TTV Claims & Community Ledger Audit

### 3.1 Direct TTV / Companion / Re-Search Claims

| Source | Date | Status | Exact Claim / Finding | Relevance to Screening |
|---|---|---|---|---|
| **Santoni (2026)**, Zenodo `10.5281/zenodo.25025663` (v1.1; concept `24890337`) & ExoFOP note `tag 486612` | 2026-12-06 to 2026-12-12 | Non-peer-reviewed Zenodo note (AI-assisted w/ Claude) | TRICERATOPS validation (`FPP=0.0017±0.0007`, flat-bottomed aligned transit); **40 TESS transits (S14–86) show O–C −45 to +35 min, coherent ~1100 d oscillation**; v1.1 retracts linear `χ²=565/38` as proof (59/280 null injections match), permutation FAP **0.4–0.8%** (**0.5–5%** w/ 2 poorly covered transits), competing **146 d** peak (`Δ ln L ~ 10`); notes possible **near-2:1 (`~32.0` or `32.9 d`)** perturber; excludes Kiefer+2025 giant with Gaia DR4. | **Directly overlaps the ~1083 d TTV signal** (priority/novelty impact!). Does **not** claim a near-3:1 (~48–49 d) HZ perturber. Note: individual timing tables were NOT downloaded. |
| **Kiefer et al. (2025)**, A&A 702, A77 (`arXiv:2409.16993`, `J/A+A/702/A77/tableb1` Seq 2678) | 2025-10 | Peer-reviewed catalog (GaiaPMEX) | Gaia DR3 `RUWE = 1.280` (`s_RUWE = 2.7σ`, `pRUWE = 6.5e-3`, non-Hipparcos, `NSSflag=0`) → candidate minimum-mass companion `5.8 M_Jup` at `1.82 AU` (`P ~ 1110–1175 d`). | **Refuted by Gaia DR4** (`RUWE = 1.070`, `AEN = 0.025 mas`, 0 NSS rows); see §4. |
| **GitHub `derek/transit-trials` PR #329** | 2026-12-01 | Public repo log | Automated NEP red-dwarf re-search (DIPLO 0.2.0): recovered only known `16.21 d` TOI-1754.01; rejected 2 shallow short-period signals (`1.474 d`, `1.247 d`) on `G1b_consistency`. | Confirms no obvious additional short-period transiting planet found in automated sweep. |
| **H Company (`H.Astronomist`, P. Barbaste)** | 2026-11 / 12 | Zenodo `24033274`, `24031982`, `24031885`; `hcompany.ai`, `paulbarbaste.com` | Exoplanet release (`24033274`) covers **only TOI-2215, TOI-2289, TOI-6871**; other releases are FASHI H I galaxies. | **Negative** (0 mentions of TIC 332477926 / TOI-1754). |
| **Skydex** (`skydex.org`, `macrogrants/skydex`) | Checked 2026-12-14 | Full 16,146-entry repo tree + homepage | 0 entries matching `332477926`, `TOI-1754`, `1422202558064520576`, or `ttv`. | **Negative**. |
| **Exofinder** (`exofinder.com`, `colindm/exofinder`) | Checked 2026-12-14 | Full 8,312-entry repo tree + homepage | 0 entries for `332477926` / `TOI-1754` (substring `1754` hits belong to unrelated TICs). | **Negative**. |

### 3.2 Peer-Reviewed Literature (SIMBAD 19 References, arXiv, OpenAlex, Crossref)

- **arXiv API (`all:"TOI-1754"` / `"332477926"` / Gaia ID / 2MASS ID):** 0 direct abstract/title hits (appears only in bulk tables).
- **SIMBAD (`oid=17843225` `TOI-1754` [17 refs] + `oid=22820811` `TOI-1754.01` [2 refs]):**
  - **2026:** Turtelboom et al. (`2026AJ....172..121T`, IRTF/SpeX NIR metallicity of M-dwarf hosts: `Teff=3887 K`, `logg=4.66`, `[Fe/H]=-0.06`).
  - **2025:** Matson et al. (`2025AJ....169...76M`, M-dwarf binary host demographics: `nHRi=0, nPM=0, nComp=0`); Parc et al. (`2025A&A...703A...8M`, radius valley scaling, HU23 stellar params); Cifuentes et al. (`2025A&A...693A.228C`, CARMENES IX multiplicity: `Comp = -`, single star).
  - **2024:** Li et al. (`2024MNRAS.533..395L`, 100 pc APOGEE parameters/abundances); Lester et al. (`2024AJ....167...74L`, TESS control high-res imaging); Cifuentes et al. (`2024A&A...692A.206C`, CARMENES VIII kinematics); Lillo-Box et al. (`2024A&A...686A.232L`, AstraLux-TESS survey, observed 2020-08-07, no companion).
  - **2023:** Zhang et al. (`2023ApJS..264...17Z`, LAMOST TESS stellar params, Hα inactive `E=N`, `VarRV=N`); Rekhi/Rektsini et al. (`2023ApJ...955...24R`, GALEX NUV flares); Gan et al. (`2023AJ....165...17G`, hot Jupiter occurrence around early M dwarfs).
  - **2020–2022:** Howard (`2022MNRAS.512L..60H`, TOI flare rates: **`Nfl = 0`**); Abdurro'uf et al. (`2022ApJS..259...35A`, APOGEE DR17); Sprague et al. (`2022AJ....163..152S`, APOGEE Net — anomalous `5542 K` artifact); Guerrero et al. (`2021ApJS..254...39G`, TESS Prime Mission TOI catalog); Kaltenegger et al. (`2021AJ....161..233K`, Revised TESS HZ Catalog); Birky et al. (`2020ApJ...892...31B`, APOGEE M-dwarf calibration); Jönsson et al. (`2020AJ....160..120J`, APOGEE DR16).

---

## 4. Characterization & Consistency of the Gaia Giant Claim (Kiefer et al. 2025)

### 4.1 Exact Claim (VizieR `J/A+A/702/A77/tableb1`, Seq 2678)
- `GaiaDR3 = 1422202558064520576`, `Alias = TOI-1754`, `HIP = [none]`, `NSSflag = 0`, `MstarFlame = 0.652 M_sun`.
- Input observables: `RUWE = 1.280`, `AEN = 0.107 mas`, `NFOV = 33`, `NAL = 9`, `sigmaAL = 0.041 mas`, `alphaU = 0.083 mas` → **`pRUWE = 6.50 × 10⁻³` (`s_RUWE = 2.7σ`)**.
- Inferred circular-orbit minimum-mass companion: **`Mplmin = 5.8 M_Jup`**, **`smaPlmin = 1.82 AU`**, **`rhoPlmin = 22.42 mas`** (`P = 1110 d` for `0.652 M_sun` or `1175 d` for `0.583 M_sun`).

### 4.2 Gaia DR2 → DR3 → DR4 Astrometric Evolution & Consistency Tests

| Parameter | Gaia DR2 (22 mo) | Gaia DR3 (34 mo) | Gaia DR4 (66 mo, rel. 2026-12-02) | 5.8 M_Jup @ 1.82 AU Prediction |
|---|---|---|---|---|
| Parallax (mas) | `12.2333 ± 0.0226` | `12.3103 ± 0.0132` | `12.2964 ± 0.0053` *(ZP −0.0584)* | — |
| `pmRA` (mas/yr) | `-8.123 ± 0.051` | `-8.145 ± 0.018` | `-8.190 ± 0.004` | Max `Δμ ≈ ±0.415 mas/yr` (`0.83` p–p) |
| `pmDE` (mas/yr) | `-12.378 ± 0.047` | `-12.400 ± 0.017` | `-12.419 ± 0.004` | (for `M* = 0.583 M_sun`) |
| `RUWE` | — | **`1.2801`** | **`1.0697`** | `RUWE >> 2` over 1.7–1.8 orbits |
| `astrometric_excess_noise` (mas) | `0.000` (`sig=0`) | **`0.1068`** (`sig=12.66`) | **`0.0251`** (`gof_al=2.41`, `χ²=704.3/601`) | `α_0 = 0.190–0.213 mas` (`0.38–0.43` p–p) |
| `ipd_frac_multi_peak` / `odd_win` | — | `0` / `0` | `0` / `0` (`harm_amp = 0.045`) | — |
| NSS / Exoplanet Tables | N/A | **0 rows** (all 4 NSS tables) | **0 rows** (all 20 NSS + `gaia_exoplanet_candidates`) | Strong astrometric two-body orbit |
| Gaia RVS RV (km/s) | `-3.48 ± 1.24` (7 tr) | `-3.83 ± 0.81` (17 tr) | `-3.36 ± 0.44` (32 tr, `rgof=1.55`, 1794 d) | `K sin i ≈ 160 m/s` (`320 m/s` p–p) |

**Four-way refutation / inconsistency:**
1. **DR4 Astrometry:** Over 66 months (69 matched transits, 606 good AL obs; ~1.71–1.81 full orbits), `RUWE` collapsed to `1.070`, `AEN` fell 4.3× to `0.0251 mas`, and zero Gaia DR4 NSS/exoplanet solutions were triggered. The expected photocenter reflex semi-major axis `α_0 = 0.213 mas` (`0.190 mas` for `0.652 M_sun`) exceeds DR4 `AEN` by ~8× and `astrometric_sigma5d_max` (`0.0099 mas`) by ~20×. (Santoni 2026 independently confirms exclusion via DR4 epoch astrometry, placing ~1–2 M_Jup limits at 700–3000 d.)
2. **Proper-Motion Stability:** DR3→DR4 proper-motion shift is only `(-0.045 ± 0.018, -0.019 ± 0.017) mas/yr`, ~9× smaller than the ~0.415 mas/yr reflex velocity signature expected for `5.8 M_Jup` at `1.82 AU`.
3. **RV Quietness:** APOGEE DR17 (3 visits, `SNR = 252`) shows `HRV = -3.9399 km/s` with visit scatter `s_HRV = 0.0076 km/s` (`7.6 m/s`); TRES (2 epochs 7 mo apart) differs by only `88 m/s` (`SNR 10–13`); Gaia DR4 RVS (`rv_renormalised_gof = 1.55`, `rv_assumed_sb2 = False`) shows no significant RV orbit.
4. **Inability to Explain a ~1083 d TTV:** Even though `P_giant ~ 1110–1175 d` superficially resembles `~1083–1100 d`, a `5.8 M_Jup` companion at `1.82 AU` produces an edge-on Light-Travel-Time Effect (LTTE) semi-amplitude of only **8.6 s (0.144 min)** — ~280× too small to explain a ~35–45 min O–C TTV, and `a_in / a_out = 0.058` makes secular/dynamical TTVs negligible unless extreme eccentricity is invoked.

---

## 5. Stellar Parameters, Extinction Diagnostic & Kopparapu (2014) Habitable Zone

### 5.1 Stellar Parameter Synthesis

| Source / Method | `Teff` (K) | `R*` (`R_sun`) | `M*` (`M_sun`) | `log g` | `[Fe/H]` or `[M/H]` | Notes / Caveats |
|---|---|---|---|---|---|---|
| **TIC v8.2** (ExoFOP/NEA) | `3849 ± 157` | `0.5933 ± 0.0176` | `0.5826 ± 0.0203` | `4.657 ± 0.011` | — | `L=0.0696 L_sun`, `E(B-V)=0`, DR2 `d=81.55 pc` |
| **Mann+2015/2019 + Gaia DR4** | — | **`0.5902–0.5916`** | **`0.5814–0.5815`** | — | `[0.00, +0.055]` | From `M_Ks = 5.106` (`d_DR4 = 81.325 pc`, `Ks = 9.657`) |
| **Cifuentes+2025** (CARMENES IX) | `3800` | `0.5908` | `0.6191` | `5.00` | `+0.10` | `SpT = M0.0 V`, `L_bol = 0.0711 L_sun` |
| **Parc+2025 / HU23** (`A&A 703 A8`) | `3808` | `0.592` | `0.586` | — | — | `d_DR3 = 81.230 pc` |
| **Birky+2020** (APOGEE M-dwarf) | `3860` | — | — | — | `+0.10` | `SpT = M1.4`, calibrated APOGEE M-dwarf scale |
| **Turtelboom+2026** (IRTF/SpeX) | **`3887`** | — | — | `4.66` | **`-0.06`** | Uniform M-dwarf host NIR spectroscopy (`AJ 172, 121`) |
| **Gaia DR4 GSP-Spec** (RVS) | **`3923 ± 11`** *(raw `3802`)* | — | — | `4.912` | **`+0.055 ± 0.048`** | Reddening-free RVS (`ANN = 4150 ± 25 K`) |
| **APOGEE DR17** (ASPCAP) | `3985.6 ± 7.5` | — | — | `4.631 ± 0.017` | `-0.096 ± 0.008` | `v sin i = 1.50 km/s`, `[α/M] = -0.039`, `SNR = 252` |
| **APOGEE DR16** (`2020AJ...160..120J`) | `4028` | — | — | `4.734` | `-0.051` | ASPCAP DR16 |
| **FLWO/TRES** (ExoFOP Latham) | `4000 / 4250 ± 125` | — | — | `4.0–5.0 ± 0.25` | `0.00 ± 0.25` | 2 low-SNR recon spectra (`SNR 13.2 / 10.1`), `vrot=2–4 km/s` |
| **Li+2024** (`MNRAS 533, 395`) | `4122 (+35/-31)` | — | — | `4.83` | `-0.09 ± 0.03` | 100 pc APOGEE re-analysis |
| **Gaia DR3 GSP-Phot** *(BIASED)* | `4162` | `0.620` | `0.652` (FLAME) | `4.678` | `+0.133` | **Unphysical `A_0 = 0.698 mag`** at 81 pc (`b=+31.8°`) |
| **Gaia DR4 GSP-Phot** *(BIASED)* | `4495` | `0.635` | `0.662` (`0.671` FLAME) | `4.651` | `-0.142` | **Grossly unphysical `A_0 = 1.478 mag`** (`E(BP-RP)=0.566`) |

- **Key Catalog Anomalies Identified:** (a) Gaia DR3/DR4 GSP-Phot suffer severe `Teff`–extinction degeneracy (`A_0 = 0.70–1.48 mag` vs Kervella+2022 `E(B-V) = 0.014` and full-column SFD `E(B-V) = 0.042`); (b) Sprague+2022 APOGEE Net `Teff = 5542 K` is a pipeline failure; (c) Kaltenegger+2021 swapped TIC Mass (`0.583`) and Radius (`0.593`); (d) SIMBAD classifies the star as `Em*`, but LAMOST Zhang+2023 explicitly flags Hα **inactive** (`EW = -0.31/+0.015 Å`, `E=N`, `VarHa=N`) and Howard+2022 finds **0 flares** in TESS 2-min data.

### 5.2 TTV Super-Period Mapping & Kopparapu (2014) Habitable Zone

For `P_in = 16.21432 d` and `P_TTV = 1083 d` (`1100 d`):
- Near **2:1** (`exact = 32.429 d`, Santoni 2026 hypothesis): `P_out = 31.950 d` or `32.922 d` (`31.958 / 32.914 d`).
- Near **3:1** (`exact = 48.643 d`, putative HZ perturber): `P_out = 47.925 d` or `49.382 d` (`47.936 / 49.371 d`).
- Near **4:1** (`exact = 64.857 d`): `P_out = 63.901 d` or `65.843 d`.

Kopparapu et al. (2014, ApJL 787, L29) HZ orbital periods (`./bib1754/scripts/08_stellar_hz_gaia_audit.py`):

| Stellar Scenario | `Teff` (K) | `R*` (`R_sun`) | `M*` (`M_sun`) | `L*` (`L_sun`) | `P_RV` (Opt. In) | `P_RG` (1 M_e Cons. In) | `P_MG` (Cons. Out) | `P_EM` (Opt. Out) | `S(48.64 d)` (`S_e`) | 48–49 d HZ Status |
|---|---|---|---|---|---|---|---|---|---|---|
| Cifuentes+2025 | 3800 | 0.5908 | 0.6191 | 0.0656 | **44.20 d** | 63.01 d | 166.78 d | 180.67 d | 1.327 *(RV=1.508)* | Inside Opt. HZ |
| Parc+2025 / HU23 | 3808 | 0.5920 | 0.5860 | 0.0664 | **45.85 d** | 65.36 d | 172.90 d | 187.29 d | 1.394 *(RV=1.509)* | Inside Opt. HZ |
| TIC v8.2 (baseline) | 3849 | 0.5933 | 0.5826 | 0.0696 | **47.59 d** | 67.84 d | 178.90 d | 193.80 d | 1.467 *(RV=1.511)* | Just inside Opt. HZ |
| Birky+2020 + Mann | 3860 | 0.5902 | 0.5815 | 0.0697 | **47.65 d** | 67.92 d | 178.98 d | 193.88 d | 1.470 *(RV=1.511)* | Just inside Opt. HZ |
| Turtelboom+2026 + Mann | 3887 | 0.5902 | 0.5815 | 0.0716 | **48.61 d** | 69.30 d | 182.25 d | 197.42 d | 1.512 *(RV=1.513)* | **Exact RV boundary** |
| Gaia DR4 GSP-Spec cal + Mann | 3923 | 0.5916 | 0.5814 | 0.0747 | **50.11 d** | 71.44 d | 187.36 d | 202.96 d | 1.577 *(RV=1.515)* | Interior to Opt. HZ |
| APOGEE DR17 + Mann | 3986 | 0.5902 | 0.5815 | 0.0792 | **52.25 d** | 74.49 d | 194.44 d | 210.63 d | 1.671 *(RV=1.519)* | Interior to Opt. HZ |
| TRES Oct 2020 + Mann | 4000 | 0.5902 | 0.5815 | 0.0803 | **52.79 d** | 75.26 d | 196.25 d | 212.59 d | 1.695 *(RV=1.520)* | Interior to Opt. HZ |
| Li+2024 + Mann | 4122 | 0.5902 | 0.5815 | 0.0906 | **57.53 d** | 82.01 d | 211.91 d | 229.56 d | 1.912 *(RV=1.529)* | Interior to Opt. HZ |
| *Gaia DR4 GSP-Phot (biased)* | *4495* | *0.6352* | *0.6619* | *0.1484* | *76.78 d* | *109.46 d* | *275.36 d* | *298.29 d* | *2.873* | *Biased by A_0=1.48* |

**Takeaway:** A `48–49 d` orbit is **never** in the conservative HZ (`63–200 d`) and sits on a knife-edge at the optimistic Recent Venus boundary (`P_RV = 44.2–53.9 d`), depending directly on whether `Teff` is near `3800–3887 K` (M-dwarf NIR/photometric scales) or `3923–4028 K` (Gaia RVS / APOGEE ASPCAP / TRES).

---

## 6. Archival Observations Inventory (METADATA ONLY)

### 6.1 Precision Radial Velocities & Spectroscopy

| Facility / Instrument | Archive Checked | Count | Details (Metadata Only) | Status |
|---|---|---|---|---|
| **Keck I / HIRES** | KOA TAP (`koa_hires`) | **1** | `HI.20210621.29735.fits` (`2021-06-21`, `439.7 s`, `R=47,700`, `SNR=23`, **`iodin=F, iodout=T`**), TKS `2021A_U111` (PI Batalha, obs. Chontos/Rubenzahl). Single iodine-free template; **no RV series**. | Public (`propint=18 mo`) |
| **Keck I / KPF, NIRSPEC, OSIRIS** | KOA TAP | **0** | 0 exposures by cone and target-name search | Checked |
| **WIYN / NEID** | NEID Archive TAP (`neidl0`, `neidl2_all`) | **0** | 0 exposures for TIC 332477926 (116 substring hits were unrelated TICs) | Checked |
| **CAHA / CARMENES** | VizieR DR1 (`J/A+A/670/A139`) | **0** | Listed in Carmencita input catalog (`Karmn J17423+574`), not in DR1 RVs | Checked (DR1); CALTO TAP HTTP 403 |
| **ESO (HARPS/ESPRESSO/UVES)** | ESO ObsCore TAP | **0** | Target at `δ = +57.45°` (inaccessible from Chile) | Checked |
| **FLWO 1.5m / TRES** | ExoFOP metadata | **2** | Recon spectra (`R=44,000`): `2020-03-05` (`SNR=10.1`, tag `18002`) & `2020-10-09` (`SNR=13.2`, tag `36328`); Latham: "No more TRES recon spectra are needed." | Public on ExoFOP |
| **SDSS APOGEE-2 (APO 2.5m)** | MAST CAOM, VizieR `III/286` | **3 visits** | Combined `SNR = 251.8`, `HRV = -3.9399 km/s`, `s_HRV = 0.0076 km/s` | Public (DR17) |
| **LAMOST LRS** | VizieR `V/156/dr7lrs`, Zhang+2023 | **2** | `ObsID 142312148`, `562812148` (`snri = 128–130`), 0 MRS | Public (DR7) |
| **IRTF / SpeX** | Turtelboom+2026 (`2026AJ...172..121T`) | **≥1** | Medium-res NIR characterization spectrum | Published params |
| **Gaia DR4 RVS** | ESA Gaia TAP | **32 transits** | `1794 d` baseline, `RV = -3.36 ± 0.44 km/s`, `rv_renormalised_gof = 1.55` | Public (DR4) |
| **Gemini-N / CFHT / TNG / OHP / NOIRLab** | Direct endpoints / CADC | *Unverified* | Gemini Archive HTTP 403 (login required); CADC non-TESS (CFHT/Gemini/Subaru), TNG IA2 & NOIRLab timed out; OHP/SOPHIE HTTP 403. Zero literature/ExoFOP mentions of MAROON-X, HARPS-N, SPIRou, HPF, or SOPHIE. | Access-limited |

### 6.2 Space & Ground-Based Photometry

- **TESS (MAST TESSCut & CAOM):** **41 sectors observed** through Sector 86 (`S14–21, 23–26, 40–41, 47–60, 73–82, 84–86`, Jul 2019 – Dec 2024; 40 SPOC 2-min sectors in `./outer/target_list.csv`; 177 TESS/HLSP CAOM metadata records incl. GI programs `G011160/G011155/G011188`, `G04039/G04148/G04178/G04242`, `G07036`). Scheduled future coverage: **S117–130 & S132 (May 2027 – Jul 2028)**.
- **HST / JWST (MAST CAOM):** **0 HST, 0 JWST** observations.
- **ExoFOP TFOP SG1 Ground-Based Transit Follow-Up (10 logged entries across 7 nights; NO files downloaded):**
  1. `2020-04-25` — TCS 1.52m MuSCAT2 (`g, r, i, z_s`, Full, 323 min, murgas, tag `18939`, public)
  2. `2021-05-20` — LCO-McD 1.0m Sinistro (`ip`, Full, 345–349 min, pessanha/collins, tags `97368`/`97389`, public)
  3. `2021-06-05` — LCO-HAL 2.0m MuSCAT3 (`gp, rp, ip, zs`, Full, 377 min, schwarz, tag `97520`, public)
  4. `2021-08-09` — LCO-HAL 2.0m MuSCAT3 (`gp, rp, ip, zs`, Full, 332 min, schwarz, tag `98921`, public)
  5. `2023-08-08` — LCO-Teid 1.0m Sinistro (`gp, ip`, Full, 320 min, gardner, tag `430522`, public)
  6. `2024-06-11` — LCO-Teid 1.0m Sinistro (`ip`, 2× Full, 364–373 min, relles, tags `441190`/`441191`, public; filenames carry typo `TIC332477928`)
  7. **`2026-04-23`** — TCS 1.52m MuSCAT2 (`g, r, i, z_s`, Egress, 291 min, murgas, tag `464153`, **`tfopwg` proprietary**)
  8. **`2026-05-26`** — LCO-HAL 2.0m MuSCAT3 (`gp, rp, ip, zs`, Full, 356 min, schwarz, tag `474856`, **`tfopwg` proprietary**)
  *(Note: The active April–May 2026 TFOP SG1 MuSCAT2/MuSCAT3 transits indicate ongoing TFOP follow-up and will become public after their 1-yr proprietary window; the 2020–2024 public SG1 ground transits offer independent multi-band timing epochs when/if authorized beyond metadata screening.)*

### 6.3 High-Resolution Imaging (All Clean — Zero Companions Detected)

| Date | Telescope / Instrument | Mode / Filter | Contrast / PSF | Observer / Reference | ExoFOP Tag |
|---|---|---|---|---|---|
| `2020-05-28` | Keck2 (10 m) / NIRC2 | AO / `Brγ` | `Δm = 7.454 mag @ 0.5″` (`PSF 0.053″`; 9 raw frames in KOA `N083`) | Gonzales / Ciardi | `19392` |
| `2020-08-07` | CAHA (2.2 m) / AstraLux | Lucky / `SDSS z` | `Δm = 5.3 mag @ 1″` | Lillo-Box+2024 (`A&A 686, A232`) | `35903` |
| `2021-03-05` | SAI (2.5 m) / Speckle Polarimeter | Speckle / `I` | `Δm = 3.1 mag @ 1″` (`PSF 0.083″`) | Safonov | `96477` |
| `2021-04-25` | WIYN (3.5 m) / NESSI | Speckle / `562 & 832 nm` | `PSF 0.040″ / 0.060″`; "No secondary sources detected" | Everett | `417357` |
| `2022-04-18` | WIYN (3.5 m) / NESSI | Speckle / `832 nm` | `PSF 0.060″`; "No secondary sources detected" | Everett | `417061` |

Wide-binary & field contamination checks: `tic_contamination_ratio = 0.0265`; El-Badry+2021 wide binary catalog = **0 matches**; Matson+2025 = `nHRi=0, nPM=0, nComp=0`; Cifuentes+2025 = `Comp = -`; nearest Gaia DR3 neighbor within 36″ is `G = 17.05` (`ΔG = 4.37 mag`, background `plx = 2.06 mas`).

---

## 7. Reproducible Scripts & Receipts Index (Relative Paths)

All scripts run single-threaded with `PYTHONDONTWRITEBYTECODE=1`:

- `./bib1754/scripts/01_identity_and_fop.py` → `./bib1754/receipts/exofop_tic332477926.json`, `nea_toi.json`, `nea_ps.json`, `nea_pscomppars.json`, `gaia_dr3_cone.json`, `01_fetch_log.json`
- `./bib1754/scripts/02_gaia_simbad_fop.py` → `./bib1754/receipts/gaia_tap_tables.json`, `gaiadr3_astrophysical_parameters*.json`, `gaiadr3_nss_*.json`, `gaia_dr2_source.json`, `exofop_tic332477926.html`
- `./bib1754/scripts/03_gaiadr4_exoplaneteu_obsnotes.py` → `./bib1754/receipts/gaiadr4_gaia_source.json`, `gaiadr4_gaia_exoplanet_candidates.json`, `gaiadr4_nss_*.json`, `gaiadr4_ap_*.json`, `gaiadr4_vari_rad_vel_statistics.json`, `gaiadr4_spurious_signal.json`, `exoplanet_eu_tap.json`, `exofop_obsnotes.html`
- `./bib1754/scripts/04_lit_vizier_community.py` → `./bib1754/receipts/arxiv_*.xml`, `openalex_*.json`, `crossref_*.json`, `zenodo_toi1754.json`, `zenodo_tic332477926.json`, `skydex_tree.json`, `exofinder_tree.json`, `gh_issues_332477926.json`, `paulbarbaste_home.html`, `04_fetch_log.json`
- `./bib1754/scripts/05_archive_obs_metadata.py` → `./bib1754/receipts/mast_tic82.json`, `koa_tables.json`, `koa_hires.json`, `koa_kpf.json`, `koa_nirc2.json`, `neid_tables.json`, `eso_obscore.json`, `05_archive_log.json`
- `./bib1754/scripts/06_kiefer_simbad_vizier_zenodo.py` → `./bib1754/receipts/kiefer2025_crossref.json`, `kiefer2025_openalex.json`, `arxiv_2612_06191.xml`, `zenodo_rec_25025663.json`, `zenodo_rec_24890337.json`, `zenodo_rec_24888780.json`, `pb_*.html`, `simbad_harv_basic.json`, `simbad_harv_ident.json`, `exofop_changelog.html`, `06_fetch_log.json`
- `./bib1754/scripts/07b_fast_queries.py` → `./bib1754/receipts/viz_kiefer25.tsv`, `viz_apogee17.tsv`, `viz_lamost7.tsv`, `viz_kervella22.tsv`, `viz_elbadry21.tsv`, `viz_bj21.tsv`, `zenodo_h_*.json`, `hcompany_news.html`, `mast_tess_sectors.json`, `koa_name_koa_hires.json`, `simbad_bib_harv.json`, `simbad_mes_*.json`, `07b_fetch_log.json`
- `./bib1754/scripts/08_stellar_hz_gaia_audit.py` → `./bib1754/receipts/08_stellar_hz_gaia_audit.json`
- `./bib1754/scripts/09_final_archives_check.py` → `./bib1754/receipts/neid_l0_meta.json`, `neid_l2_all_meta.json`, `mast_caom_box.json`, `viz_birky20.tsv`, `viz_cifuentes25.tsv`, `viz_kaltenegger21.tsv`, `viz_lillobox24.tsv`, `viz_matson25.tsv`, `viz_zhang23.tsv`, `viz_li24_100pc.tsv`, `viz_parc25.tsv`, `viz_carmenes_dr1.tsv`, `viz_carmenes_viii.tsv`, `09_fetch_log.json`
- `./bib1754/scripts/10_gemini_cfht_check.py` → `./bib1754/receipts/viz_howard22_flares.tsv`, `viz_guerrero21.tsv`, `cadc_obscore_clean.csv`, `10_fetch_log.json`
