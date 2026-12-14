# Gaia DR4 Epoch Astrometry Companion-Exclusion Analysis for EPIC 211904757

- **Target**: EPIC 211904757 / TIC 175264879 / **Gaia DR4 `660995883467817472`**
- **Coordinates (ICRS, J2017.5 TCB)**: $\alpha = 130.14671082^\circ$, $\delta = +18.79649230^\circ$, $\varpi = 12.59034 \pm 0.02036\,\mathrm{mas}$ ($d = 79.43 \pm 0.13\,\mathrm{pc}$), $\mu_{\alpha^*} = +48.2784 \pm 0.0113\,\mathrm{mas\,yr}^{-1}$, $\mu_\delta = -92.2322 \pm 0.0073\,\mathrm{mas\,yr}^{-1}$
- **Photometry (static Gaia DR4)**: $G = 14.6598$, $G_{\rm BP} = 15.9206$, $G_{\rm RP} = 13.5168$, $G_{\rm BP}-G_{\rm RP} = 2.4038$, $M_G = 10.160$ (consistent with a single mid-M dwarf, $M_1 \approx 0.323\,M_\odot$, bracketing $[0.29, 0.36]\,M_\odot$)
- **Frozen Forecast Reference**: `prediction.json` (remote commit `c07a55ff425eaf1d01502851706729853cefa5ad`, SHA-256 `977becef89f9703ebfcff5c2f59d55ea78b50cd23628b2cdbe04e5ceaff534a3`)
- **Pre-Data Protocol Lock**: [`PROTOCOL.md`](PROTOCOL.md) locked prior to target data access in [`protocol.lock.json`](protocol.lock.json) (SHA-256 `fd2ea00614a139b7dbb6cf20c63e2715b2fac3b416007d8543a7a095504e4311`)
- **Data Scope**: Strictly **Gaia DR4 `EPOCH_ASTROMETRY`** + static Gaia DR4 `GaiaSource` / `Non-single_stars` / `SpuriousSignal` metadata and Pecaut & Mamajek (2022) empirical M-dwarf $M_G$–mass relation. **RV-independent; zero images, spectra, RV time series, flux time series, or K2/TESS light curves accessed.**

---

## 1. Executive Summary

We retrieved public **Gaia DR4 `EPOCH_ASTROMETRY`** for EPIC 211904757 (`660995883467817472`) from the anonymous ESA Gaia DR4 CDN bulk VOParquet mirror (`EpochAstrometryGoldenSample`, $G < 16$ mag) via throttled HTTP Range queries (`duckdb httpfs`), together with 30 matched local M-dwarf controls and 3 positive Gaia DR4 `NssTwoBodyOrbit` binary controls in the exact same sky partition (`region=1021`).

1. **Null Detection of Astrometric Companions**:
   - EPIC 211904757 has **47 AGIS-used FoV transits** (`412` good AL CCD observations) spanning **5.033 yr** (`2014.898–2019.931` TCB), `ruwe = 0.9810`, `astrometric_excess_noise = 0.0`, `ipd_frac_multi_peak = 0`, `blended = 0`, **0/12 Non-Single Star table hits**, and null astrometric `SpuriousSignal` flags.
   - Using an empirical transit-level systematic noise floor calibrated strictly on **18 clean local single-star controls** ($\sigma_{\rm floor,cal} = 34.4\,\mu\mathrm{as}$ added in quadrature to formal transit errors, median effective error $72.0\,\mu\mathrm{as}$), EPIC 211904757 yields:
     - **6-parameter baseline fit**: $\chi^2 = 40.17$ for $\mathrm{dof}=41$ ($\chi^2_{\rm red} = 0.980$, $p = 0.507$, **50.0th percentile** of clean controls), residual RMS = $67.3\,\mu\mathrm{as}$, Gaussian residuals (Shapiro-Wilk $p = 0.484$, $\max|z| = 2.19$), zero systematic correlations (all Spearman $p \in [0.35, 0.99]$).
     - **7-parameter acceleration test**: $\Delta\chi^2 = 2.482$ ($p = 0.289$, $a_{\rm tot} = 0.0280 \pm 0.0181\,\mathrm{mas\,yr}^{-2}$, Mahalanobis $1.58\sigma$, 66.7th percentile of clean controls). **9-parameter jerk test**: $\Delta\chi^2 = 3.549$ ($p = 0.471$).
     - **Blind Keplerian periodogram ($P \in [1, 3000]\,\mathrm{d}$)**: $\max \Delta\chi^2 = 16.09$ at $P = 1.65\,\mathrm{d}$ (**55.6th percentile** of clean controls, whose median is `15.57` and 95th percentile is `26.17`).
     - **Targeted K2 transit period ($P_{\rm K2} = 26.671524\,\mathrm{d}$)**: $\Delta\chi^2 = 2.937$ ($p = 0.569$), placing a $95\%$ ($99.7\%$) upper limit on photocenter semimajor axis of $\alpha_{\rm phot} < 0.121\,\mathrm{mas}$ ($< 0.158\,\mathrm{mas}$).
2. **Quantitative Empirical Exclusion of Bound Luminous Companions ($M_2 \in [0.10, 0.323]\,M_\odot$, $a \in [0.015, 300]\,\mathrm{au}$)**:
   - Evaluated via exact 3D Keplerian along-scan projection at the real target cadence/scan angles with analytical profiling of the full 6-parameter baseline and empirical M-dwarf Gaia $G$-band photocenter blindness $f_{\rm phot} = |q/(1+q) - \ell_G/(1+\ell_G)|$:
     - **Sweet-spot regime ($a \in [0.15, 10]\,\mathrm{au}$)**: **93.68%** of all draws excluded at $3\sigma$ ($\Delta\chi^2 > 9$; **99.50%** for $q \le 0.85$; **92.92%** even under conservative 90th-percentile control jitter).
     - **Peak exclusion ($a \in [0.5, 5.0]\,\mathrm{au}$)**: **96.83%** at $0.5\text{--}2\,\mathrm{au}$ and **98.13%** at $2\text{--}5\,\mathrm{au}$ (**100.00%** for $q \le 0.85$; **78.3%–87.6%** even inside $q > 0.90$; mean Bayes Factor $\mathrm{BF} = 0.015\text{--}0.025$).
     - **Unequal companions ($M_2 = 0.10\text{--}0.16\,M_\odot$, $q = 0.31\text{--}0.50$)**: $\ge 90\%$ excluded across **$0.058\text{--}16.1\,\mathrm{au}$** ($\ge 50\%$ across **$0.024\text{--}25.2\,\mathrm{au}$**).
     - **Overall log-uniform box ($a \in [0.015, 300]\,\mathrm{au}$, $M_2 \in [0.10, 0.323]\,M_\odot$)**: **55.80%** excluded at $3\sigma$ (unresolved MLR), **56.79%** with Gaia AF-window transition, **57.01%** under Kipping $\mathrm{Beta}(0.867, 3.03)$ eccentricity prior.
3. **Explicit Physical Blind Spots (Where RV & Imaging Must Complement Astrometry)**:
   - **Photocenter-blindness ridge ($q \gtrsim 0.98\text{--}1.00$, $M_2 \gtrsim 0.317\text{--}0.323\,M_\odot$)**: exact centroid cancellation $f_{\rm phot} \to 0$ for unresolved equal-mass twins inside Gaia's AF window ($\rho \lesssim 0.25''\text{--}0.35''$, $a \lesssim 20\text{--}28\,\mathrm{au}$).
   - **Very tight orbits ($a \in [0.015, 0.05]\,\mathrm{au}$, $P \approx 0.9\text{--}6\,\mathrm{d}$)**: only **21.84%** excluded because $\alpha_{\rm phot} \lesssim 0.04\text{--}0.13\,\mathrm{mas}$ approaches the per-transit noise floor (high-SNR RV domain).
   - **Wide orbits ($a > 15\text{--}50\,\mathrm{au}$, $P \gg 5\,\mathrm{yr}$)**: exclusion drops to **26.6%–32.6%** at $15\text{--}50\,\mathrm{au}$ and **0.7%–2.1%** at $50\text{--}300\,\mathrm{au}$ as orbital curvature $\propto a^{-2}$ drops below acceleration precision (direct imaging / Gaia EPOCH_IMAGE / resolved-catalog domain; note static Gaia DR4 `GaiaSource` independently contains zero neighbors within $16.09'' \approx 1278\,\mathrm{au}$).

---

## 2. Data Provenance, Static Catalog & NSS Checks

All Gaia DR4 tables were accessed via HTTP Range requests from the official ESA anonymous CDN VOParquet mirror (`https://cdn.gea.esac.esa.int/Gaia/gdr4/`), with upstream file sizes, MD5 checksums, and local SHA-256 digests logged in [`provenance.json`](provenance.json).

- **Observation Equation Verification (Pre-Lock)**: Verified on unrelated region-000 single star `38655544960` prior to target access, reproducing `GaiaSource` parameters to $< 0.01\,\mu\mathrm{as}$ and `astrometric_chi2_al` to $0.01$ out of $779.69$.
- **Target `GaiaSource` Reproduction**: Our 6-parameter CCD-level WLS fit to the 412 `used_by_agis_al=True` CCD observations reproduces `astrometric_chi2_al = 410.40` (`410.34` computed, $\chi^2_{\rm red} = 1.0107$).
- **Non-Single Star Tables (0/12 hits)**: Absent from `NssTwoBodyOrbit`, `NssTwoBodyOrbitSupp`, `NssAccelerationAstro`, `NssAccelerationAstroSupp`, `NssEpochFlags`, `NssMultiplicity`, `NssMasses`, `NssMassesSupp`, `NssResolvedPair`, `NssResolvedPairSupp`, `OpticalPair`, and `NssVimFl`.
- **`SpuriousSignal`**: `astro_n_obs = 45`; all astrometric spurious scan-angle harmonic fields (`astro_circ_freq`, `astro_scanangle_ampl35`, etc.) are `null`.
- **Static `GaiaSource` Neighborhood Check**: Nearest Gaia DR4 catalog source is `660995879171405952` at $\rho = 16.09''$ ($G = 17.82$, $\varpi = 0.456\,\mathrm{mas}$, unrelated background star). Zero cataloged Gaia DR4 companions exist within $16.09''$ ($1278\,\mathrm{au}$).

---

## 3. Blinded Control Calibration, Systematics & AGIS-Flag Audit

Thirty local M-dwarf controls in `region=1021` ($< 5^\circ$ from target, $|G - G_{\rm tgt}| \le 0.5\,\mathrm{mag}$, $|\Delta(G_{\rm BP}-G_{\rm RP})| \le 0.4\,\mathrm{mag}$) were fetched deterministically (nearest 20 unfiltered field stars + 10 extra clean single stars, providing **18 clean single-star controls** with $0.85 \le \mathrm{RUWE} \le 1.15$, `astrometric_excess_noise == 0`, `ipd_frac_multi_peak == 0`, NSS-free). All 31 stars were processed identically under anonymized labels (`STAR_00`..`STAR_30`, [`results/blinded_diagnostics_raw.csv`](results/blinded_diagnostics_raw.csv)) before unblinding.

1. **Transit-Level Correlated Noise Calibration**:
   - Across the 18 clean single-star controls, formal CCD-averaged transit reduced chi-squared has **median = 1.2469** (IQR `[1.0084, 1.3874]`, p90 `1.4723`), while within-transit CCD variance is $\approx 0.98$ (ANOVA ratio $\approx 1.27$), reflecting shared FoV-transit attitude/calibration error.
   - Calibrating a quadrature transit-level floor strictly on the 18 clean controls gives **$\sigma_{\rm floor,cal} = 0.03442\,\mathrm{mas}$** (median clean $\chi^2_{\rm red,tr} = 1.000$) and 90th-percentile conservative floor **$\sigma_{\rm floor,p90} = 0.05186\,\mathrm{mas}$**.
   - Applied blind to EPIC 211904757, its transit reduced chi-squared moves from `1.2639` (raw) to **`0.9799`** (calibrated, $p = 0.507$, 50.0th percentile of clean controls).
2. **Audit of AGIS-Rejected Transits (`all_af` sensitivity variant)**:
   - Including all AF CCDs regardless of `used_by_agis_al` added 3 transits (`N_tr = 50`) and raised target $\chi^2_{\rm red}$ to `2.179` ($\Delta\chi^2_{\rm acc} = 10.66$).
   - Direct inspection revealed that all 3 extra transits occurred on **2014.7198–2014.7205** (September 20–21, 2014 — immediately prior to Gaia's global Decontamination #3 / refocus on 2014-09-23), and **18/18 clean local controls** exhibit the exact same AGIS-rejected 2014.70–2014.75 epoch (`all_af` median $\chi^2_{\rm red} = 1.822$, max `194.65`). This confirms the excess is a known global Gaia commissioning artifact properly flagged by `used_by_agis_al=False`, not an astrophysical signal.

| Diagnostic Variant (EPIC 211904757) | $N_{\rm tr}$ | $\chi^2_{\rm red}$ | $\Delta\chi^2_{\rm acc}$ | $\max_P \Delta\chi^2$ | $\Delta\chi^2(P_{\rm K2})$ |
|---|---:|---:|---:|---:|---:|
| **Primary (6p, AGIS, calibrated $\sigma_{\rm floor}=34.4\,\mu\mathrm{as}$)** | **47** | **0.980** | **2.48** | **16.09** | **2.94** |
| Raw formal errors ($\sigma_{\rm floor}=0$) | 47 | 1.264 | 3.29 | 20.62 | 3.83 |
| Conservative jitter ($\sigma_{\rm floor,p90}=51.9\,\mu\mathrm{as}$) | 47 | 0.763 | 1.89 | 12.59 | 2.27 |
| 5-parameter baseline (calibrated) | 47 | 1.049 | 2.03 | 16.58 | 2.54 |
| Excluding `multipeak`/`blended` (identical; 0 flagged) | 47 | 0.980 | 2.48 | 16.09 | 2.94 |
| All AF CCDs incl. Sep 2014 decontam (`!used_by_agis_al`) | 50 | 2.179 | 10.66 | 30.63 | 7.71 |

![Diagnostics and Controls](figures/fig1_diagnostics_and_controls.png)

---

## 4. Positive Control Validation (`NssTwoBodyOrbit` in `region=1021`)

To verify our Keplerian along-scan forward model, Campbell$\leftrightarrow$Thiele-Innes sign convention, and blind periodogram end-to-end, we tested 3 Gaia DR4 `NssTwoBodyOrbit` binaries from the exact same sky partition (`results/positive_controls_validation.json`):

| Positive Control `source_id` | $G$ | Published $P$ (d) | $e$ | $a_{\rm phot}$ (mas) | Blind Rec. $P$ (d) | Blind $\Delta\chi^2$ | $\chi^2_{\rm null} \to \chi^2_{\rm orb}$ (+sign / −sign) |
|---|---:|---:|---:|---:|---:|---:|---|
| `665829302223896320` | 14.46 | 149.74 | 0.204 | 0.305 | 150.75 (0.68%) | 328.9 | 384.8 $\to$ **38.3** ($\chi^2_{\rm red}=0.83$) / 1422.9 |
| `661169468865931904` | 13.61 | 469.78 | 0.165 | 0.948 | 468.75 (0.22%) | 3998.8 | 4082.1 $\to$ **50.0** ($\chi^2_{\rm red}=0.86$) / 16186.9 |
| `662757232376543872` | 14.09 | 1109.47 | 0.221 | 0.860 | 1071.43 (3.43%) | 3194.3 | 3317.2 $\to$ **74.4** ($\chi^2_{\rm red}=1.81$) / 12968.1 |

All three sub-milliarcsecond binaries are blindly recovered at the exact published periods, and subtracting our Campbell$\to$Thiele-Innes$\to$AL forward model collapses $\chi^2$ by $10\text{--}80\times$ with free Thiele-Innes fits matching published parameters to $2\text{--}20\,\mu\mathrm{as}$.

---

## 5. Physical Companion Exclusion Profile & Sensitivity

For each orbital draw $\theta = (a, M_2, e, \cos i, \omega, \Omega, M_0)$, we compute exact Keplerian along-scan photocenter displacements $m_k(\theta)$ at the 47 real target epochs/scan angles and analytically profile out the full 6-parameter baseline $\mathbf{X}$:
$$\mathbf{m}_\perp(\theta) = (\mathbf{I} - \mathbf{P}_{\mathbf{X}})\mathbf{m}(\theta), \qquad \Delta\chi^2(\theta) = \mathbf{m}_\perp^T \mathbf{W}\mathbf{m}_\perp - 2\,\mathbf{r}_0^T \mathbf{W}\mathbf{m}_\perp, \qquad \Delta\ln\mathcal{L}(\theta) = -\tfrac{1}{2}\Delta\chi^2(\theta).$$
This captures exact absorption of long-period orbits ($P \gtrsim 5\,\mathrm{yr}$) into position/proper motion, the exact 1-year parallax degeneracy ($a \approx 0.85\,\mathrm{au}$), and photocenter blindness via Pecaut & Mamajek (2022) M-dwarf $M_G(M)$.

### Exclusion by Semi-Major Axis Regime ($3\sigma$: $\Delta\chi^2 > 9.0$, $M_1 = 0.323\,M_\odot$, $M_2 \in [0.10, 0.323]\,M_\odot$)

| Semi-major axis bin | All $q$ (Unres, cal) | All $q$ (AF-win trans.) | All $q$ (p90 jitter) | $q \le 0.85$ ($M_2 \le 0.275$) | $q > 0.90$ (twin ridge) | Kipping $e$ prior | Mean BF |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Full `0.015–300 au`** | **55.80%** | 56.79% | 53.92% | 62.10% | 27.88% | 57.01% | 0.4363 |
| `0.015–0.05 au` | 21.84% | 21.84% | 16.79% | 27.89% | 0.00% | 25.17% | 0.7831 |
| `0.05–0.15 au` | 64.06% | 64.06% | 60.35% | 81.24% | 0.67% | 66.82% | 0.4104 |
| `0.15–0.5 au` | 88.03% | 88.03% | 86.54% | 99.15% | 30.66% | 89.43% | 0.1574 |
| `0.5–2.0 au` | **96.83%** | 96.83% | 96.49% | **100.00%** | 78.33% | 97.26% | 0.0246 |
| `2.0–5.0 au` | **98.13%** | 98.13% | 97.84% | **100.00%** | 87.57% | 98.47% | 0.0153 |
| `5.0–15 au` | 85.60% | 85.62% | 83.76% | 94.79% | 42.84% | 87.72% | 0.1085 |
| `15–50 au` | 26.61% | 32.61% | 23.62% | 32.80% | 1.67% | 28.27% | 0.6545 |
| `50–300 au` | 0.70% | 2.09% | 0.54% | 0.88% | 0.00% | 0.18% | 0.9864 |
| **Sweet-spot `0.15–10 au`** | **93.68%** | 93.68% | 92.92% | **99.50%** | 62.97% | 94.55% | 0.0671 |

### Mass-Dependent Exclusion Intervals ($e = 0.2$, Calibrated 6p Unresolved MLR)

| $M_2$ ($M_\odot$) | $q = M_2/M_1$ | $f_{\rm phot}$ | $\ge 90\%$ Excluded Range | $\ge 50\%$ Excluded Range |
|---:|---:|---:|---|---|
| 0.100 | 0.310 | 0.2080 | `0.058 – 16.08 au` | `0.024 – 25.23 au` |
| 0.160 | 0.495 | 0.1979 | `0.058 – 16.08 au` | `0.029 – 25.23 au` |
| 0.220 | 0.681 | 0.0992 | `0.091 – 12.84 au` | `0.058 – 20.14 au` |
| 0.280 | 0.867 | 0.0397 | `0.280 – 8.19 au` | `0.142 – 12.84 au` |
| 0.300 | 0.929 | 0.0218 | `0.439 – 6.54 au` | `0.223 – 10.25 au` |
| 0.315 | 0.975 | 0.0080 | `1.080 – 4.17 au` | `0.688 – 5.22 au` |
| 0.321 | 0.994 | 0.0020 | none (max 37.0%) | none |
| 0.323 | 1.000 | 0.0000 | none (0.0%, exact twin blindness) | none |

### Primary Mass & Blended-Photometry Sensitivity ($3\sigma$ unresolved, calibrated)

- $M_1 = 0.29\,M_\odot$ ($M_2 \in [0.10, 0.29]$): `55.74%` full (`90.65%` in `0.1–10 au`)
- $M_1 = 0.323\,M_\odot$ ($M_2 \in [0.10, 0.323]$): `56.96%` full (`92.52%` in `0.1–10 au`)
- $M_1 = 0.36\,M_\odot$ ($M_2 \in [0.10, 0.323]$, never hits $q=1$): `63.56%` full (`99.22%` in `0.1–10 au`)
- Photometry-conserving blended binary ($L_G(M_1')+L_G(q M_1') = L_{G,\rm obs}$): `55.82%` full (`90.76%` in `0.1–10 au`)

![Exclusion Heatmap](figures/fig2_exclusion_heatmap_aq.png)

![Sensitivity Curves](figures/fig3_sensitivity_curves.png)

---

## 6. Reproducible Deliverables for Joint Integration (`./astrom211`)

- **`results/per_draw_exclusion_100k.parquet`** (`11.82 MiB`, zstd-compressed): 100,000 deterministic seeded draws over $\log_{10} a \in [\log_{10}0.015, \log_{10}300]$, $M_2 \in [0.10, 0.323]\,M_\odot$, $e \in [0, 0.90]$, and isotropic $(\cos i, \omega, \Omega, M_0)$, containing exact per-draw `dchi2_cal_unres`, `dchi2_cal_psf`, `dchi2_cal_dark`, `dchi2_raw_unres`, `dchi2_p90_unres`, `dchi2_5p_unres`, and log-likelihood ratios `dlogL_cal_unres = -0.5 * dchi2_cal_unres` for direct multiplication with RV, imaging, and TRICERATOPS STP likelihoods.
- **`results/exclusion_grid_aqe.parquet`**: Structured $45 \times 18 \times 5$ $(a, M_2, e)$ grid (200 orientations/cell) with $2\sigma/3\sigma/4\sigma$ exclusion fractions, MLR $\pm 0.3$ mag sensitivity columns, and marginalized Bayes factors.
- **`results/exclusion_sensitivity.json`**, **`results/diagnostics_summary.json`**, **`results/positive_controls_validation.json`**, **`results/target_transits.csv`**, **`results/blinded_diagnostics_raw.csv`**, **`results/unblinded_calibrated_diagnostics.csv`**.
- **Scripts**: `fetch_data.py`, `run_diagnostics.py`, `validate_positive_controls.py`, `run_exclusion.py`, `make_figures.py`.
- **Governance**: `PROTOCOL.md`, `protocol.lock.json`, `provenance.json`.
