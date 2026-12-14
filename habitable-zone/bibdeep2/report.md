# Static Metadata Prior-Art, Alias, Blend, Rotation, Cluster & Multiplicity Audit (`bibdeep2`)

> **Scope & Blindness Statement:** Static metadata ONLY, strictly restricted to K2 Campaigns 5 and 18 (`C5+C18`). Strictly blind to K2 Campaign 16 (`C16`, including footprint, coverage, times, citizen-science threads, and catalog hints), all TESS exposures/periods/dates/light curves/TCEs, images, flux time series, transit times (`T0`/`t0`/`Epoch`), spectra, and radial velocities. Zero requests to `arxiv.org`, OpenAlex, ESA TAP, MAST, NEA, ExoFOP, SciX/ADS, H Company, Exofinder, or Skydex. **No conclusions are drawn regarding planetary confirmation or validation.**

## 1. Input Targets & Verified Static Identities

Static columns (`epic, tid, Gaia, tm_name, ra, dec, pmra, pmdec, G, Tmag, r, mass`) were extracted strictly for the two target rows from `k2/design/deep/clear.csv` into `targets_static.json`.

| Quantity | Target A | Target B | Source (Static) |
| :--- | :--- | :--- | :--- |
| EPIC ID | `211401870` | `212005981` | `targets_static.json`, Huber+16 `J/ApJS/224/2/table5`, Zink+20 `J/AJ/159/154/table1` |
| TIC ID | `396847411` | `197215399` | TIC v8.2 (`IV/39/tic82`, static pre-launch input catalog) |
| Gaia DR3 Source | `604768508089852672` | `660867343686543232` | Gaia DR3 (`I/355/gaiadr3`) |
| 2MASS PSC | `08562430+1140080` (`d=0.080"`) | `08524398+2021140` (`d=0.027"`) | 2MASS (`II/246/out`, `Qflg=AAA, Bflg=111, Cflg=000, Xflg=0`) |
| AllWISE | `J085624.31+114008.8` (`ex=0, ccf=d000`) | `J085243.94+202112.9` (`ex=0, ccf=0000`) | AllWISE (`II/328/allwise`) |
| SDSS DR16 (`class=6`) | `g=18.30, r=16.92, i=15.52, z=14.76` | `g=17.68, r=16.28, i=14.95, z=14.25` | SDSS DR16 (`V/154/sdss16`) |
| SIMBAD CfA | **Not in SIMBAD** (0 ID matches, 0 within 59.6") | **Not in SIMBAD** (0 ID matches, 0 within 100") | `simbad.cfa.harvard.edu` TAP (`raw/02_simbad_cfa.json`) |
| Exploratory Clock $P$ | `19.91412856 d` | `19.20839720 d` | User brief |
| Gaia DR3 $\varpi$ / $d$ | `8.5031 ± 0.0536 mas` (`117.6 pc`) | `8.7207 ± 0.0444 mas` (`114.7 pc`) | `I/355/gaiadr3` |
| Bailer-Jones+21 $r_{\rm geo}$ / $r_{\rm pgeo}$ | `117.04` / `116.87 pc` | `114.13` / `113.76 pc` | `I/352/gedr3dis` |
| Gaia DR3 $\mu_\alpha^*, \mu_\delta$ (`PM`) | `-2.322, +82.437 mas/yr` (`82.47 mas/yr`, $v_\perp \approx 46.0\text{ km/s}$) | `-60.035, -100.163 mas/yr` (`116.78 mas/yr`, $v_\perp \approx 63.5\text{ km/s}$) | `I/355/gaiadr3` |
| Gaia DR3 $G$, $BP-RP$, $M_G$ | `16.235`, `2.731`, `10.883` | `15.653`, `2.650`, `10.356` | `I/355/gaiadr3` |
| 2MASS $J, H, K_s$ | `13.412, 12.864, 12.673` | `12.857, 12.320, 12.047` | `II/246/out` |
| AllWISE $W1, W2$ ($W1-W2$) | `12.511, 12.290` (`+0.221`) | `11.930, 11.748` (`+0.182`) | `II/328/allwise` |
| Static Stellar Params | `Teff=3318 K, R=0.280 Rsun, M=0.254 Msun` (TIC82); `Teff=3706 K, R=0.271, M=0.281` (Huber+16) | `Teff=3351 K, R=0.341 Rsun, M=0.324 Msun` (TIC82); `SpT=M3, Teff=3574±138 K, [Fe/H]=-0.044, R=0.341±0.011, M=0.324±0.011` (Hardegree-Ullman+20 `Camp=5,18`) | `IV/39/tic82`, `J/ApJS/224/2/table5`, `J/ApJS/247/28/table1` |

---

## 2. Gaia DR3 100" Static Neighborhood, Deep Blend & Dilution Audit

Full tables preserved at `tables/gaia_dr3_100as_A.csv` and `tables/gaia_dr3_100as_B.csv`. Separations were propagated using static Gaia DR3 positions and proper motions to epochs `2000.0` (2MASS), `2015.4` (C5), `2016.0` (Gaia DR3), and `2018.4` (C18). One K2 pixel is `3.98"`.

### Target A (`EPIC 211401870`, TIC `Rcont = 0.0597`)
- **Counts within 100" (excl. self):** `12` total; **`0` within 4"**, **`0` within 10"**, **`1` within 20"**, **`2` within 40"**, `5` within 60".
- **Notable Gaia DR3 neighbors:**
  - `604768503794369280` at **`12.78"`** (`~3.2` K2 px; C5 `12.78"`, C18 `12.81"`, J2000 `12.72"`): `G=18.43` ($\Delta G = +2.19$, $\Delta RP = +2.72$, max full-aperture blend depth $\delta_{\max,RP} = 0.0756$), `Plx=0.346`, `RUWE=0.993`, `VarFlag=NOT_AVAILABLE`, `NSS=0`.
  - `604768297635936640` at **`24.03"`** (`~6.0` K2 px; C5 `23.99"`, C18 `24.19"`): `G=16.49` ($\Delta G = +0.26$, $\Delta RP = +0.88$, $\delta_{\max,RP} = 0.308$ if fully inside aperture; principal contributor to `TIC Rcont=0.0597`), `Plx=0.631`, `RUWE=1.005`, `VarFlag=NOT_AVAILABLE`, `NSS=0`.
  - `604768130132732288` (`UCAC4 509-047655` in SIMBAD) at **`60.67"`** (`~15.2` K2 px): bright `G=12.27` ($\Delta G = -3.97$, $\Delta RP = -3.17$), `Plx=2.300`, `RUWE=1.226`, `VarFlag=NOT_AVAILABLE`, `NSS=0`. Outside normal K2 apertures; relevant only for column-bleed/scattered-light checks.
  - `604768091477499776` at **`99.86"`** (`~25` K2 px): `G=19.12`, SIMBAD `AGN`, Gaia `VarFlag=VARIABLE` (`I/358/vclassre`: `Class=AGN, ClassSc=0.883`). Negligible blend risk at 100".
- **Deep SDSS DR16 (`<15"`) & AllWISE (`<15"`):** Only Target A, the known `12.7"` Gaia neighbor, and a single-run `class=1` (unknown/artifact, `r=22.53, g=25.59, i=23.80`) at `8.87"`. No resolved faint stars brighter than $r \approx 22.5$ within `12.7"`.

### Target B (`EPIC 212005981`, TIC `Rcont = 0.0036`)
- **Counts within 100" (excl. self):** `12` total; **`0` within 4"**, **`0` within 10"**, **`0` within 20"**, **`0` within 30"**, **`2` within 40"**, `4` within 60". **Exceptionally isolated in Gaia DR3 (>7.5 K2 px to nearest Gaia source).**
- **Notable Gaia DR3 neighbors:**
  - Nearest two Gaia sources: `660867378046281344` at **`30.84"`** (`G=20.99, dG=+5.33, dRP=+3.94, dmaxRP=0.0258`) and `660867339390613120` at **`31.52"`** (`G=21.18, dG=+5.52, dRP=+3.45, dmaxRP=0.0399`), both ~7.8 K2 px away with `NSS=0`, `VarFlag=NOT_AVAILABLE`.
  - Brightest Gaia source within 100": `660867068808636416` at **`81.69"`** (`~20.5` K2 px; `G=14.91, dG=-0.74, dRP=-0.06`), `NSS=0`, `VarFlag=NOT_AVAILABLE`.
  - **Zero** Gaia `VARIABLE` or `NSS` sources within 100".
- **Deep SDSS DR16 (`<15"`) & AllWISE (`<15"`):** Only Target B, one faint extended background galaxy (`class=3`, `r=21.1-21.3, i=20.7-21.0`, flux ratio `<0.005`) at `11.25"`, and one ultra-faint `r=23.42, i=22.30` single-run object (flux ratio `<0.0012`) at `10.02"`. Zero background stars brighter than $r \approx 22$ within 30".

---

## 3. Published Astrometry & Multiplicity Audit

| Diagnostic | Target A (`211401870`) | Target B (`212005981`) | Interpretation (Static) |
| :--- | :--- | :--- | :--- |
| Gaia DR3 `RUWE` | `1.004` | `0.980` | Consistent with single-star astrometric fit (`<1.4`) |
| `epsi` / `sepsi` | `0.000` / `0.0` | `0.000` / `0.0` | Zero excess astrometric noise |
| `IPDfmp` / `IPDfow` / `IPDgofha` | `0` / `0` / `0.00754` | `0` / `0` / `0.0181` | Zero resolved close-pair IPD peak asymmetry |
| `Dup` / `NSS` / `E(BP/RP)` | `0` / `0` / `1.456` | `0` / `0` / `1.442` | Normal mid-M `E(BP/RP)`; no Gaia DR3 NSS entry |
| Gaia NSS (`I/357`: `tbooc, acc7, acc9, tboeb`) | `0` within 100" | `0` within 100" | No astrometric orbit, acceleration, or Gaia NSS EB |
| WDS (`B/wds/wds`, `<100"`) | `0` | `0` | No visual double-star entry |
| El-Badry+21 (`J/MNRAS/506/2269`, `<100"`) | `0` | `0` | No cataloged wide binary |
| Kervella+22 PMa (`J/A+A/657/A7/tablea3`, `<100"`) | `0` | `0` | No cataloged CPM companion |
| Direct Gaia DR3 co-moving scan (`<300"`) | `0` ($\Delta\mu \le 20\text{ mas/yr}$) | `0` ($\Delta\mu \le 20\text{ mas/yr}$) | No wide co-moving companion within ~34–35 kAU |
| Static HR-diagram locus ($M_G$ vs $BP-RP$) | `M_G=10.88` at `BP-RP=2.73` | `M_G=10.36` at `BP-RP=2.65` | A lies on the single-star M3.5–M4V main sequence; B is ~0.3–0.4 mag brighter than solar-metallicity mean M3.5V (compatible with metallicity/age scatter or an unresolved companion below Gaia's RUWE/IPD sensitivity, though `RUWE=0.980` shows no astrometric binarity) |

---

## 4. Rotation, Variability, Eclipsing Binary & Cluster Membership Audit

### Variability, EBs & Rotation (100" around A and B; 300" for VSX & Gaia `veb`)
- **Zero detections for Target A or Target B** across:
  - AAVSO VSX (`B/vsx/vsx`, 100" & 300") — 0 within 100"; at 300": `AM Cnc` (`RRAB/BL, P=0.5580 d` at `217.9"` from A), `Gaia DR3 661618825524139008` (`ROT` at `257.3"` from B), `Gaia DR3 661618791164409088` (`DSCT|GDOR|SXPHE` at `232.1"` from B) — **none** match $P$, $P/2$, $2P$, or $P/3$.
  - Gaia DR3 Variability (`I/358/vclassre, veb, vrm, vpltrans`, 100" + `veb` 300") — only the `99.0"` background `AGN` near A.
  - ZTF periodic & suspected variables (`J/ApJS/249/18/table2, table3`, 100"): `0`.
  - ATLAS variable stars (`J/AJ/156/241/table4`, 100"): `0`.
  - Catalina Surveys periodic variables (`J/ApJS/213/9/table3`, 100"): `0`.
  - **Reinhold & Hekker 2020 K2 rotation** (`J/A+A/635/A43/table2`, strictly server-side filtered to `Campaign=5` and `Campaign=18` separately; both EPIC lookup and 100" cone): **`0` in C5, `0` in C18** for both A and B.
  - Praesepe/M67 C5 rotation catalogs (`J/ApJ/842/83/table3` Douglas+17, `J/ApJ/839/92/table1` Rebull+17, `J/MNRAS/459/1060/table2` Gonzalez 2016, `J/MNRAS/463/1831` Nardiello+16): `0`.

### Open Cluster Membership (Static Gaia Astrometry)
- **Zero matches** in Hunt & Reffert 2023 (`J/A+A/673/A114/members`), Hunt & Reffert 2024 (`J/A+A/686/A42/members`), Cantat-Gaudin+ 2020 (`J/A+A/640/A1/nodup`), Lodieu+ 2019 Praesepe (`J/A+A/628/A66/praesepe`), and Gao 2018 M67 (`J/ApJ/869/9/table3`).
- **Direct kinematic rejection against Hunt & Reffert 2023 cluster benchmarks:**
  - **Target A vs M67 (`NGC_2682`, $r_t = 0.596^\circ$):** $\Delta\theta = 1.234^\circ$, $\Delta\varpi = +7.353\text{ mas}$ (`117.6 pc` vs `870 pc`), **$\Delta\mu = 85.78\text{ mas/yr}$**.
  - **Target B vs Praesepe (`NGC_2632`, $r_t = 3.272^\circ$):** $\Delta\theta = 2.989^\circ$ (in sky projection only), $\Delta\varpi = +3.317\text{ mas}$ (`114.7 pc` vs `185 pc`), **$\Delta\mu = 90.52\text{ mas/yr}$**.
  - Both targets are unambiguous **nearby field M dwarfs** ($v_\perp \approx 46$ and $64\text{ km/s}$), unrelated to M67 or Praesepe.

---

## 5. K2 C5 & C18 Planet Searches, Citizen Science & Unindexed Prior-Art Audit

All K2 surveys were schema-verified before querying; multi-campaign tables were strictly server-side filtered to `C5` or `C18` only. Any catalog mentioning C16 or TESS (e.g., `J/AJ/158/25` Yu+ 2019 TESS vetting; `II/366` ASAS-SN ReadMe mentioning TESS; C16-mentioning Zenodo hits) was excluded without inspecting data rows.

| Catalog / Source | Campaign Filter / Scope | Target A (`211401870`) | Target B (`212005981`) |
| :--- | :--- | :--- | :--- |
| **Zink+ 2020 (`J/AJ/159/154`)** | Pure K2 C5 (`table1` target list, `table3` candidates) | **Present in `table1` (`Np=0`)**; `0` in `table3` (300" & EPIC) | **Present in `table1` (`Np=0`)**; `0` in `table3` (300" & EPIC) |
| **Hardegree-Ullman+ 2020 (`J/ApJS/247/28/table1`)** | Server-side `Camp=5` & `Camp=18` ONLY | `0` (`Camp=5, 18`) | **Present in `Camp=5` AND `Camp=18` (`Np=0`, `SpT=M3`)** |
| **Kruse+ 2019 (`J/ApJS/244/11`)** | `stars` (C0–C8) & `table7` server-side `C=5` (300") | `0` | `0` |
| **Petigura+ 2018 (`J/AJ/155/21`)** | Server-side `Camp=C5` (`table1` 300", `table2` EPIC) | `0` | `0` |
| **Barros+ 2016 (`J/A+A/594/A100`)** | Pure C1–C6 (`table3` PC, `table5` EB, 100") | `0` | `0` |
| **Dressing+ 2017 (`J/AJ/154/207/table3`)** | Pre-C16 K2 low-mass stars (100") | `0` | `0` |
| **Mayo+ 2018 (`J/AJ/155/136/table3`)** | Pure C0–C10 (100") | `0` | `0` |
| **Livingston+ 2018 (`J/AJ/156/277/table1`)** | Pure C5–C8 (100") | `0` | `0` |
| **Rizzuto+ 2017 (`J/AJ/154/224/Transit`)** | Pure C5 Praesepe (100") | `0` | `0` |
| **Zooniverse Exoplanet Explorers (`project-3757`)** | Server-side scoped `EPIC + (C5 / Campaign 5 / C18 / Campaign 18)` | `0` (`0` blind-excl) | `0` (`0` blind-excl) |
| **Zenodo API (`zenodo.org/api/records`)** | Exact EPIC, Gaia, 2MASS, TIC | `0` (`0` blind-excl) | `0` (`0` blind-excl) |
| **DataCite API (`api.datacite.org/dois`)** | Exact EPIC, Gaia, 2MASS | `0` (`0` blind-excl) | `0` (`0` blind-excl) |
| **Crossref API (`api.crossref.org/works`)** | Exact EPIC, Gaia, 2MASS, TIC (non-astro false hits on generic words `EPIC`/`TIC`/`1140080` verified unrelated) | `0` astro hits | `0` astro hits |

**Prior-art summary:** Neither Target A nor Target B appears as a published planet candidate, validated planet, eclipsing binary, or C5/C18 citizen-science candidate in any audited catalog or unindexed repository. Both targets are confirmed to have been searched in Zink+ 2020 C5 with `Np = 0`, and Target B is independently cataloged in Hardegree-Ullman+ 2020 in both `Camp = 5` and `Camp = 18` with `Np = 0`.

---

## 6. Static Period-Alias Audit (Pure Arithmetic, Zero Time-Series Data)

| Static Alias Quantity | Target A (`P = 19.91412856 d`) | Target B (`P = 19.20839720 d`) |
| :--- | :--- | :--- |
| Low harmonics ($P/3$, $P/2$, $2P$, $3P$) | `6.6380`, `9.9571`, `39.8283`, `59.7424 d` | `6.4028`, `9.6042`, `38.4168`, `57.6252 d` |
| Ratio to K2 thruster cadence (`0.2453 d`) | `81.1827` (offset `+0.183` from integer) | `78.3057` (offset `+0.306` from integer) |
| Approx. cycles in C5 (~74.8 d) / C18 (~50.8 d) | `3.76` / `2.55` | `3.89` / `2.64` |
| Approx. C5→C18 (~1110 d) gap cycles $N$ & adjacent comb $\Delta P \approx P^2/\Delta T$ | $N \approx 55.74$, **$\Delta P_{\rm alias} \approx 0.357\text{ d}$** ($\pm 1.8\%$) | $N \approx 57.79$, **$\Delta P_{\rm alias} \approx 0.332\text{ d}$** ($\pm 1.7\%$) |
| Cross-target ratio $P_A / P_B$ | `1.03674` ($\Delta P = 0.7057\text{ d}$; not a shared clock or low-integer harmonic) | — |
| Published catalog period matches within 300" ($1\times, 0.5\times, 2\times, 0.333\times \pm 5\%$) | `0` | `0` |

- **Static astrophysical note on rotation aliasing:** Both clocks lie in the `19–20 d` regime (and $2P \approx 38–40\text{ d}$). Field mid-M dwarfs ($0.25–0.34\,M_\odot$) exhibit a bimodal rotation distribution (fast $\lesssim 5\text{ d}$ and slow $\sim 40–130\text{ d}$), so `19–20 d` falls in the sparser intermediate-rotator region or near $P_{\rm rot}/2$ of a $\sim 38–40\text{ d}$ slow rotator; no published rotation period exists for either star. Because the C5–C18 baseline gap is ~1110 d, any C5+C18-only clock near 19–20 d inherently carries a dense cycle-count alias comb spaced by `~0.33–0.36 d`.

---

## 7. Positive Controls, Failures & Limitations

### Positive Controls (All Passed After Fixing Schema/Query Formatting)
1. **SIMBAD CfA TAP (`K2-25` / `EPIC 210490365`, C4):** `2` rows (`main_id='K2-25'`, `M4.5V`, `nbref=117`).
2. **Huber+ 2016 EPIC (`J/ApJS/224/2/table5`, `210490365`):** `1` row (`Teff=3631 K, Rad=0.288, Mass=0.308`).
3. **WDS (`B/wds/wds`, Castor):** `5` rows (`07346+3153`, `STF1110 AB sep=5.40"`).
4. **VSX (`B/vsx/vsx`, Algol):** `1` row (`bet Per`, `EA/SD`, `P=2.867343 d`).
5. **Reinhold & Hekker 2020 (`J/A+A/635/A43/table2`, `Campaign=5` Praesepe cone):** `4` rows, all verified `Campaign == '5'`.
6. **Hunt & Reffert 2023 (`J/A+A/673/A114/members`, M67 center):** `5` rows (`NGC_2682`, `Prob=0.84-1.00`).
7. **Kruse+ 2019 (`J/ApJS/244/11/table7`, `C=5`):** `5` rows, all verified `C == '5'`.
8. **Petigura+ 2018 (`J/AJ/155/21/table1`, `Camp=C5`):** `5` rows, all verified `Camp == 'C5'` (positive control caught initial `Camp=5` vs `Camp=C5` mismatch!).
9. **Zink+ 2020 (`J/AJ/159/154/table3` & `table1`, pure C5):** `3` rows each.
10. **SDSS DR16 (`V/154/sdss16`, Target A 15"):** `5` rows (`class=6` star confirmed).
11. **DataCite (`210490365`):** `1` row (`ZEIT I`, Mann+ 2016).
12. **Zenodo (`"K2-18"`):** `33` total hits (`"Know your star, know your planet: The K2-18 planetary system..."`).
13. **Crossref (`query.title=K2-25`):** matched `10.3847/1538-3881/ab655b` ("The Young Planetary System K2-25...").
14. **Zooniverse Exoplanet Explorers (`project-3757`, `K2-138` = `245950175`):** `5` hits (`"perfect #transit ... EPIC 245950175, it's the now famous 4-planet system EE-1."`).

### Logged Failures & Mirror Limitations
- `tapvizier.cds.unistra.fr`: HTTPS connect timeout (45 s) on initial probe -> all VizieR queries routed to `vizier.cfa.harvard.edu`.
- `vizier.cfa.harvard.edu/ftp/cats/J/.../ReadMe` & `nph-Cat/txt`: HTTP 404 for journal catalogs on CfA mirror -> resolved via zero-row `asu-tsv` schema inspection (`-out.max=0`).
- `IV/34/epic` and `II/349/ps1` on `vizier.cfa.harvard.edu/viz-bin/asu-tsv`: returned 0 rows even on positive controls (`K2-25` and 60" cone) -> resolved via `J/ApJS/224/2/table5`, `J/AJ/159/154/table1`, `J/ApJS/247/28/table1`, `V/154/sdss16`, and `II/328/allwise`.
- `simbad.cfa.harvard.edu` `ident LIKE '%...%'` queries timed out (45 s, unindexed wildcard scan); exact `ident IN (...)` lookups and 100" cone searches succeeded cleanly.
- Crossref and Zenodo APIs index bibliographic/deposit metadata rather than arbitrary rows inside supplementary tables, so a zero hit there complements (rather than replaces) the direct VizieR table queries.

---

## 8. Provenance, Files & Resource Compliance

- **Scripts:** `scripts/netutil.py`, `scripts/vizier_cfa.py`, `scripts/01_probe_endpoints.py`, `scripts/02_simbad_cfa.py`, `scripts/03a_check_schemas.py`, `scripts/03a_fetch_readmes.py`, `scripts/03_gaia_identity_neighborhood.py`, `scripts/03b_fix_gaia_100as_and_epic.py`, `scripts/04a_check_var_cluster_readmes.py`, `scripts/04a_inspect_all_schemas.py`, `scripts/04_var_rot_clusters_deep.py`, `scripts/05_k2_c5_c18_and_aliases.py`, `scripts/05b_petigura_c5_and_hu2020.py`, `scripts/06_zenodo_crossref_citsci.py`, `scripts/06b_zooniverse_verify_and_controls.py`, `scripts/06c_zink2020_c5.py`, `scripts/07_verify_and_manifest.py`.
- **Outputs & Logs:** `targets_static.json`, `tables/gaia_dr3_100as_A.csv`, `tables/gaia_dr3_100as_B.csv`, `raw/*.json`, `urls.jsonl`, `summary.json`, `SHA256SUMS.txt`.
- **Verified Budgets:** `312` HTTP requests; `2.298 MB` network (`< 300 MB`); `~0.6 MB` retained in `bibdeep2/` (`< 15 MB`); `~13 GiB` disk free (`> 12.0 GiB`); min per-host interval `1.150 s` (`<= 1 req/s`); `0` forbidden hosts contacted; `0` C16/TESS exposure/period/TCE queries.
