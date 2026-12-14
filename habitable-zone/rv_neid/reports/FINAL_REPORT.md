# `rv_neid` Independent Disjoint Public NEID Habitable-Zone RV Search — Final Report

## 1. Executive Verdict
- **Primary Result:** **Zero (0) genuinely new temperate Kopparapu Habitable Zone (HZ) planets ($\le 3\,M_\oplus$ preferred, $\le 10\,M_\oplus$ fallback) survived pre-registered blind discovery and holdout confirmation** across the entire eligible public NEID at IPAC L2 High-Resolution (`hr`, $R = 110{,}000$) archive (`23,750` science exposures, `2020-12-12` to `2026-12-12`).
- **End-to-End Pipeline Validation:** Our strictly chronological, SHA-256-sealed Epoch 1 $\to$ Epoch 2 pipeline recovered known planets across **14/14 positive controls with consistent positive blind-holdout sign** ($p = 2^{-14} = 6.1\times 10^{-5}$), including strong blind holdout recoveries of `rho CrB b` ($z_{\rm fix}=+147.20$), `HD 190360 c` ($+13.12$), `61 Vir c` ($+12.11$), `rho CrB c` ($+8.72$), `HD 86728 b` / `20 LMi` ($+6.22$), `HD 190360 d` ($+5.87$), and `61 Vir b` ($+3.87$), plus consistent sign on the known $3.9\,M_\oplus$ HZ super-Earth `GJ 251 c` ($z_{\rm fix}=+1.94$, $\Delta\ln L_{\rm prior}=+2.86$ on 16 holdout nights).
- **Critical Instrumental Discovery:** Stacking 17 quiet Epoch 1 NEID stars (`1,560` star-nights) uncovered an archive-wide **$>25\sigma$ instrumental zero-point drift and step of $1.5\text{–}2.5\,\text{m/s}$** across the June 2022 Kitt Peak Contreras Fire (`MJD ~59800`) and late-2023/mid-2024 DRP `v1.5.2`/`v1.5.3` epochs, plus star-specific annual BERV/micro-telluric systematics ($0.5\text{–}1.5\,\text{m/s}$ at $P\approx 300\text{–}470\,\text{d}$). Applying a strictly Leave-One-Star-Out (LOSO) common-mode zero-point correction (NZP) + pre/post-fire era offset reduced quiet-star nightly RMS down to **`0.71 m/s` (`HD 116442`)** and **`0.90 m/s` (`* tau Cet`)** while collapsing spurious ~450 d instrumental peaks across the archive.
- **Direct In-RAM NEID L2 FITS Activity Vetting:** Streaming 12 full NEID L2 FITS files (`~116 MB` each, `0` bytes saved to disk) for the two cleanest sub-threshold Epoch 1 HZ peaks directly diagnosed magnetic activity before Epoch 2 was opened: **`HD 193202`** (`90.22 d`: CCF FWHM $r=+0.886, p=0.019$; Ca II H&K $r=+0.714$) and **`G 175-34` / Stein 2051 A** (`36.84 d`: Na I D $r=-0.886, p=0.019$; Ca II H&K $r=-0.657$). Both failed blind Epoch 2 holdout (`z_fix = -0.35` and `+1.07`).
- **Quantified Archive Sensitivity & Gaps:** Across `4,944` total NEID HR star-nights (`45` locked stars), direct synthetic injection-recovery yields mean Kopparapu HZ completeness of **`86%` at $10\,M_\oplus$**, **`35%` at $5\,M_\oplus$**, **`8%` at $3\,M_\oplus$**, and **`1%` at $1\,M_\oplus$** across the top 15 most sensitive stars. Only **1/45 stars** reaches $\le 3\,M_\oplus$ at the inner HZ edge (`HD 116442`, $2.96\,M_\oplus$), and **0/45** reach $\le 3\,M_\oplus$ at the HZ midpoint. Public NEID at IPAC is therefore quantitatively insufficient today for a blind $\le 3\,M_\oplus$ HZ planet discovery, while ruling out previously unknown $\sim 10\,M_\oplus$ HZ companions across our top ~15 quiet G/K/M dwarfs.

---

## 2. Guard Compliance, Disjointness & Cryptographic Seals
- **Data Isolation:** Used strictly public IPAC NEID L2 (`neidl2` TAP + `get_file.php` L2 FITS in RAM) and static catalog metadata (Gaia DR3 static catalog, SIMBAD, NEA `pscomppars`, ExoFOP bulk TOI/CTOI & raw target JSON, Zenodo `24033274`, local Skydex/Exofinder trees, non-arXiv literature). Zero TESS, K2, Kepler, photometry/imaging, Gaia epoch, or non-NEID RV measurements were used. Zero writes outside `./rv_neid`.
- **$\ge 300''$ Unspent Reserved RV Guard:** Audited `rv_south/protocol`, `outer/kpf`, `outer/north`, `outer/quiet`, `outer/pfs`, `outer/cheops/rv`, `outer/teeg`, `rv_coord/prongE`, `active` guards (`GJ 4333`, `TOI-1450 A`), and `$PREV` (`HIP 8152` NEID probe, 0 rows). Five high-cadence NEID clusters were hard-blocked at $\le 300''$ before any measurements:
  - `Barnard's Star` (`193` HR nights; `rv_south_lock`, `rv_coord_prongE_unspent`, $78.4''$)
  - `HD 95735` / `GJ 411` (`161` HR nights; `outer_kpf_hosts`, $33.2''$)
  - `HD 166620` (`122` HR nights; `outer_kpf_hosts`, $4.2''$)
  - `HD 52711` (`108` HR nights; `outer_kpf_hosts`, $7.2''$)
  - `G 180-18` / `GJ 3929` (`23` HR nights; `outer_kpf_hosts`, $0.0''$)
- **Prior Non-NEID RV Overlap:** Recorded explicitly in `catalog/neid_enriched_pool_ge15n.csv` and `protocol/protocol_and_split_lock.json`; all analysis is 100% NEID exposure-based disjoint.
- **Cryptographic Registration Chain:**
  - **Seal 1 (Pre-Measurement Registration & Disjoint Split Lock):** `protocol/protocol_and_split_lock.json`
    - Frozen UTC: `2026-12-14T04:41:53.676919+00:00` (0 nighttime RV rows or FITS files retrieved)
    - SHA-256: `bf789d041a9427563d5a2d3acaec13092734a32b61fbde612b5c73b9be35d4b6`
    - Locked cohort: **45 stars** (`33` primary HZ discovery, `8` positive controls, `4` negative/RV-standard benchmarks also searched in HZ), `21` documented pre-RV metadata exclusions (`med_extsnr < 25`, short HZ baseline, young/active stars, tight binaries, HZ giant hosts).
    - Strict chronological disjoint split: **`7,134` Epoch 1 exposures (`3,524` star-nights)** vs **`3,144` strictly later Epoch 2 holdout exposures (`1,507` star-nights)**.
  - **Seal 2 (Frozen Epoch 1 Predictions Pre-Holdout):** `protocol/frozen_predictions_ep1.json`
    - Frozen UTC: `2026-12-14T04:53:16.615583+00:00` (0 Epoch 2 files opened)
    - SHA-256: `ad3db3e7fbab85e87b116145bb5fd8122069395feb2b975149a052e4ccd0a32d`
    - Primary HZ Promotions: **`0`** | Track A Positive Controls: **`14`** | Track B Exploratory Sub-Threshold HZ Checks: **`5`**.

---

## 3. Epoch 1 Systematics, Controls & Discovery Results

### 3.1 NEID Instrumental Zero-Point Drift & LOSO-NZP Mitigation
Stacking `1,560` Epoch 1 star-nights across 17 quiet non-planet NEID HR stars revealed a coherent archive-wide zero-point trajectory:
- `2021-Q1` to `2022-Q2` (pre-Contreras Fire, `v1.5.3`): monotonic drift from `0.0` to `+1.5 m/s`
- `2022-Q4` to `2023-Q2` (post-fire recovery, `v1.5.3`/`v1.5.2`): step drop to `-0.3` to `+0.3 m/s` (`-1.6 m/s` jump across the fire)
- `2023-Q3` to `2023-Q4` (`v1.5.2`): step drop to `-1.2` to `-1.4 m/s` (`N=509`, $\text{SE}=0.05\,\text{m/s}$)
- `2024-Q3` (`v1.5.2`): upward excursion to `+2.0 m/s`

Uncorrected, this high–low–high step injects spurious `~400–500 d` signals ($\Delta\ln L_{\rm white}=12\text{–}41$) into quiet standards (`* tau Cet`, `HD 127334`, `HD 9407`, `HD 126053`, `* w Her`, `HD 51419`). Subtracting our strictly Leave-One-Star-Out (LOSO) common-mode NZP (20-day Gaussian kernel weighted median, never crossing `MJD = 59800`) + pre/post-fire offset removed those artifacts, cut quiet-star RMS by up to `32%` (`* tau Cet`: `1.32 -> 0.90 m/s`, `HD 116442`: `0.81 -> 0.71 m/s`, `HD 4628`: `1.84 -> 1.51 m/s`), and **increased** detection significance on our positive controls (`HD 86728 b`: $\Delta\ln L_w = 61.4 \to 67.8$; `61 Vir c`: $34.6 \to 44.1$; `HD 168009 b`: $15.2 \to 17.8$).

### 3.2 Negative Controls & Null False-Positive Calibration
On the four pre-registered quiet RV standards (`HD 4628`, `* sig Dra`, `* tau Cet`, `HD 127334`), 50-trial permutation null suites across each star's Kopparapu HZ gave `null_sim_frac_ge8 = 0.000` (max permutation $\Delta\ln L_{\rm white} = 5.99\text{–}6.57 < 8.0$), validating our $\Delta\ln L_{\rm white} \ge 8.0$ threshold against white-noise false positives. Conversely, real pre-NZP and BERV-correlated systematics produced $\Delta\ln L_{\rm white} = 10\text{–}41$ on those same standards, proving why correlated-noise GP modeling, LOSO-NZP, BERV/chromatic vetting, and blind holdout are essential.

### 3.3 Why Zero Novel HZ Candidates Passed Seal 1 Promotion
After LOSO-NZP + fire-era correction, all remaining $\Delta\ln L_{\rm white} \ge 8.0$ & $\Delta\ln L_{\rm GP} \ge 5.0$ peaks fell into three disqualifying classes:
1. **Known outer giant or published activity cycle:** `HD 190360` (`993 d`, partial orbit of known `2915 d` giant `HD 190360 b`); `HD 38858` (`405.8 d`, known magnetic cycle, $p_{\rm diff}=4\times 10^{-5}$, $p_{\rm cor,BERV}<10^{-5}$).
2. **Annual / BERV / Chromatic `CCFRVMOD - CCFRVSUM` artifacts (`314–470 d`):** `* 37 Gem` ($p_{\rm diff}<10^{-5}$), `HD 179957` (`357.5 d` annual alias), `HD 4628` (`314.3 d`, $p_{\rm diff}<10^{-5}, W=0.55$), `HD 122064` (`395.7 d`, $p_{\rm cor,BERV}=2\times 10^{-5}$), `* sig Dra` (`332/470 d`, $p_{\rm cor,BERV}<10^{-5}, p_{\rm diff}=10^{-5}$), `HD 172051` (`354.9 d`, $W=0.85$), `HD 127334` (`365.4 d` annual alias), `* 10 CVn` ($p_{\rm cor,BERV}<10^{-5}$).
3. **Sub-threshold / activity-contaminated $\le 10\,M_\oplus$ HZ peaks (locked as Track B Exploratory Blind Checks):**
   - `HD 193202` (`90.22 d`, $7.06\,M_\oplus$): $\Delta\ln L_w=9.38$, $\Delta\ln L_{\rm GP}=4.36 < 5.0$, global peak at `41.4 d` ($P_{\rm rot}$), AND L2 FITS `FWHMMOD` correlates with RV ($r=+0.886, p=0.019$; `CaIIHK` $r=+0.714$).
   - `G 175-34` / Stein 2051 A (`36.84 d`, $7.61\,M_\oplus$): $\Delta\ln L_w=6.81 < 8.0$, $\Delta\ln L_{\rm GP}=6.59$, $W=0.463 > 0.35$, AND L2 FITS `NaI` correlates with RV ($r=-0.886, p=0.019$; `CaIIHK` $r=-0.657$).
   - `HD 156985` (`161.88 d`, $9.84\,M_\oplus$): $\Delta\ln L_w=6.57 < 8.0$, $\Delta\ln L_{\rm GP}=5.26$.
   - `HD 116442` (`311.83 d`, $4.68\,M_\oplus$): $\Delta\ln L_w=7.53 < 8.0$, $\Delta\ln L_{\rm GP}=6.13$, chromatic mismatch $K_{\rm sum}/K_{\rm mod}=1.523$, $p_{\rm sin,NZP}=0.00075$.
   - `HD 10436` (`91.07 d`, $9.10\,M_\oplus$): $\Delta\ln L_w=4.63 < 8.0$, $\Delta\ln L_{\rm GP}=5.01$, global peak at `21.8 d`.

---

## 4. Strictly Blind Epoch 2 Holdout Results (Post-Seal 2)

| Track | Target / Signal | $P_{\rm pred}$ (d) | $K_{\rm pred}$ (m/s) | $N_{\rm Ep2}$ | $z_{\rm fix,NZP}$ | $\hat{\alpha}_{\rm NZP}$ | $\Delta\ln L_{\rm prior}$ | $\Delta\ln L_{\rm GP,hold}$ | $z_{\rm quad90}$ | $\Delta\phi$ ($^\circ$) | Blind Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| PosCtrl | `rho CrB b` | 39.85 | 66.69 | 36 | **+147.20** | 1.003 | 116.36 | 11.05 | +0.40 | +0.9 | **CONFIRMED** |
| PosCtrl | `HD 190360 c` | 17.12 | 4.79 | 31 | **+13.12** | 1.027 | 28.06 | 3.79 | -1.04 | +1.7 | **CONFIRMED** |
| PosCtrl | `61 Vir c` | 38.02 | 3.15 | 34 | **+12.11** | 1.058 | 27.90 | 2.69 | +1.27 | -2.5 | Strong Recovery |
| PosCtrl | `rho CrB c` | 102.04 | 3.26 | 36 | **+8.72** | 1.143 | 20.08 | 1.71 | +2.05 | -5.9 | Strong Recovery |
| PosCtrl | `HD 86728 b` (`20 LMi`) | 31.15 | 1.99 | 52 | **+6.22** | 0.897 | 14.97 | 2.86 | +1.91 | -19.0 | Strong Recovery |
| PosCtrl | `HD 190360 d` | 88.69 | 2.17 | 31 | **+5.87** | 1.061 | 11.85 | 1.69 | -0.79 | +13.3 | Strong Recovery |
| PosCtrl | `61 Vir b` | 4.21 | 2.31 | 34 | **+3.87** | 0.746 | 26.49 | 5.05 | +8.57 | -63.2 | Recovered (phase drift) |
| PosCtrl | `61 Vir d` | 123.01 | 1.87 | 34 | **+2.87** | 0.724 | 3.77 | 0.82 | -2.33 | +26.1 | Marginal Recovery |
| PosCtrl | `HD 168009 b` | 15.15 | 2.40 | 31 | **+1.98** | 0.732 | 1.74 | 5.60 | -0.11 | -3.9 | GP-Recovered |
| PosCtrl | `GJ 251 c` (HZ!) | 53.65 | 1.00 | 16 | **+1.94** | 1.414 | 2.86 | 1.08 | -1.56 | +41.5 | Positive Sign (low $N$) |
| ExplHZ | `HD 193202` HZ | 90.22 | 1.27 | 17 | **-0.35** | -0.192 | 0.00 | 0.02 | +0.15 | -157.7 | **REJECTED (Activity)** |
| ExplHZ | `G 175-34` HZ | 36.84 | 3.67 | 11 | **+1.07** | 0.760 | 0.54 | 0.57 | +1.01 | -30.9 | **REJECTED (Null/Act)** |
| ExplHZ | `HD 156985` HZ | 161.88 | 1.40 | 13 | **-0.37** | -0.131 | 0.00 | 0.09 | +1.01 | -106.6 | **REJECTED (Null)** |
| ExplHZ | `HD 116442` HZ | 311.83 | 0.53 | 32 | **+3.25** | 1.797 | 5.61 | 1.32 | **+3.81** | -47.1 | **REJECTED (BERV/Drift)** |
| ExplHZ | `HD 10436` HZ | 91.07 | 1.76 | 19 | **-2.17** | -0.917 | 0.01 | 0.66 | -1.96 | +133.9 | **REJECTED (Opp. Sign)** |

*Forensic Note on `HD 116442`:* Although the exploratory 311.83 d template projected at $z_{\rm fix,NZP}=+3.25$ in Epoch 2, it **failed three independent pre-registered holdout safeguards**: (i) quadrature control $|z_{\rm quad90}|=+3.81 > z_{\rm fix}=+3.25$ ($\Delta\phi=-47.1^\circ$), (ii) GP holdout $\Delta\ln L_{\rm GP,hold}=1.32 < 3.0$, and (iii) Ep2 BERV correlation $r=+0.773$ ($p_{\rm BERV}<10^{-5}$) driven by a $+3.31\,\text{m/s/yr}$ drift over the 339-day Epoch 2 span.

---

## 5. Quantitative Gaps & Recommendations for Public NEID HZ Discovery
1. **Unblocked M-Dwarf Scarcity:** Only 3 unblocked public NEID M dwarfs (`GJ 251`, `TOI-1266`, `G 175-34`) have $\ge 35$ HR nights and $\text{SNR}\ge 25$, and all have photon errors `2.0–5.5 m/s` (insufficient for blind $\le 3\,M_\oplus$ discovery without 120–250 nights each).
2. **G/K-Dwarf Amplitude vs Noise Floor Gap:** Bright NETS G/K dwarfs achieve `0.71–1.25 m/s` post-NZP RMS across `100–292` nights, reaching **`86%` completeness at $10\,M_\oplus$** in the HZ—but a $3\,M_\oplus$ HZ planet has $K = 0.22\text{–}0.37\,\text{m/s}$, yielding only **`8%` mean completeness at $3\,M_\oplus$** (`0/45` stars reach $\le 3\,M_\oplus$ at HZ midpoint). Closing the gap requires either cutting effective scatter below `0.40 m/s` (line-by-line telluric-mitigated RVs + daily solar-feed calibration) or `260–900` nights per star.
3. **Archive Product / TAP Gap:** Public `neidl2` TAP lacks summary columns for `ACTIVITY` (`CaIIHK`, `Ha06`, `NaI`, `CaIRT`) and `CCFS` (`FWHMMOD`, `BISMOD`), while `get_file.php` lacks HTTP Range support (~116 MB full download per exposure). Exposing these 10 scalar columns in `neidl2` TAP would cut activity-vetting transfer overhead by $>10^4\times$.

---

## 6. Provenance, Reproducibility & Resource Compliance
- **Replay Command:** `bash rv_neid/scripts/replay` (verifies Seal 1 & Seal 2 SHA-256 chains, Ep1/Ep2 strict disjointness, zero personal paths, resource limits, and deterministic offline blind-holdout replay).
- **Resource Ledger (`audit/network_budget_ledger.json`):** `1.422 GB / 2.500 GB` total network transfer (`0` raw FITS saved to disk), `~15 MiB / 65 MiB` retained on disk, `>13.9 GiB` free disk (`>= 13.25 GiB`), single-threaded numerical execution, peak RSS `< 350 MiB` (`< 700 MiB`).
