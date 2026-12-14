# Gaia DR4 RVS Epoch-Spectrum Access, Modeling, and SB2 Diagnostic Report: EPIC 211904757 (TIC 175264879 / Gaia DR4 660995883467817472)

**Date (UTC):** 2026-12-14  
**Scope:** Follow-up archival spectroscopic analysis strictly within `./rvs211/` for EPIC 211904757 / TIC 175264879 / Gaia DR4 `660995883467817472`. No TESS, K2 flux, ground photometry, or unrelated stars were accessed.  
**Frozen External Ephemeris Anchor:** `astra-exoplanets/habitable-zone/reports/epic211904757/external/prediction.json`, SHA-256 `977becef89f9703ebfcff5c2f59d55ea78b50cd23628b2cdbe04e5ceaff534a3` (verified via `src/epic211_archive.py:check()`). Median K2-only period $P = 26.671524\text{ d}$ ($2P = 53.343049\text{ d}$), $t_0 = 2457141.50458\text{ BJD}_{\rm TDB}$.

---

## Executive Summary

1. **Direct Access Solved (Zero Auth Bypass, Verifiable Partner Data Center Mirror):**  
   While the primary ESA DataLink endpoint (`gea.esac.esa.int/data-server/datalink/links`) dropped connections (`RemoteDisconnected`) and Gaia@AIP TAP (`gaia.aip.de/tap/sync`) returned a maintenance notice, all **24 actual Gaia DR4 `rvs_epoch_spectrum` transit spectra** (`has_epoch_rvs = 2`, barycentric vacuum 846.0–870.0 nm at 0.025 nm sampling) and the **Gaia DR4 `rvs_mean_spectrum`** (`has_rvs = 3`, rest-frame vacuum) were retrieved cleanly via HTTP 200 from the official **Flatiron Institute Partner Data Center Bhumi API** (`https://bhumi.flatironinstitute.org/dr4/api/...`). All 24 `transit_id`s match `external_pixels/211904757/extra/asassn/gaia.json` 1-to-1, with TCB−TDB clock drift (+18.46 s in 2014 to +21.01 s in 2019, and −4.8 s on 1-CCD epoch 14) and a weighted rest-frame stack correlating at Pearson $r = 0.9365$ with the official `rvs_mean_spectrum`.

2. **Root Cause of the Apparent $16 \pm 6\text{ km/s}$ Twin-Period Binary Signal in Gaia DR4:**  
   The Gaia DR4 CU6 pipeline (`all_source_rvs`) processed this $T_{\rm eff} \approx 3520\text{ K}$ M2V star (`ap_xp` GSP-Phot $3522\text{ K}, \log g = 4.88, \text{[Fe/H]} = -0.47$; `ap_rvs` GSP-Spec $3517\text{ K}$; LAMOST `dM2`) with its **default 5500 K G-dwarf template** (`rv_atm_param_origin = 0`, triggered because `external_apparent_grvs = 12.993 > 12`; Sartoretti et al. 2026, arXiv:2612.05093). Because UMAP `template_mismatch` flagging is only evaluated for $G_{\rm RVS}^{\rm ext} \le 12$, the mismatch went unflagged at source level, crushing the mean CCF peak (`rv_mean_ccf_max = 0.0708`) and invalidating 17 of 24 epochs (14 via `rv_invalid_reason = 512` = bit 9 outlier probability; 3 via `2048` = bit 11 CCF peak at RV grid edge; Blomme et al. 2026, arXiv:2612.04042). Our wide-grid PHOENIX 5500 K cross-correlation directly reproduces Gaia DR4's catastrophic outlier peaks (`-646.0` vs `-646.1`, `+410.0` vs `+410.6`, `-419.0` vs `-422.0`, `-196.0` vs `-190.5 km/s`). The apparent $K = +16.2 \pm 6.0\text{ km/s}$ ($z = 2.71$) signal in the 6 retained "clean" epochs was driven by **small-sample post-selection noise** (retaining noisy Epoch 11 at $-91.0\text{ km/s}$ while rejecting higher-S/N Epoch 10 taken **4.23 hours earlier** at $-59.6\text{ km/s}$ [3500 K: $-55.0\text{ km/s}$]) combined with **5500 K template mismatch** shifting low-S/N peaks by $5\text{–}15\text{ km/s}$.

3. **Cool Template (3500 K) Joint 2D Spectral Forward Modeling Across All 24 Epochs Refutes the $16\text{ km/s}$ SB1 Signal:**  
   Using PHOENIX-ACES $T_{\rm eff} = 3500\text{ K}, \log g = 5.0, \text{[Fe/H]} = -0.5$ convolved to Gaia RVS $R = 11{,}500$ (which beats the 5500 K default template on `rvs_mean_spectrum` by $\Delta\chi^2 = +27.4$ flattened / $+68.1$ unflattened, with $\chi^2_{\rm red} = 0.988$ across the Ca II triplet), and fitting all 24 epochs simultaneously in pixel space (avoiding noisy single-epoch argmins) with conservative lag-1 pixel-correlation calibration ($g_{\rm cal} = 1.455$, verified against 80 empirical circularly shifted correlated-residual null Monte Carlo controls giving $g_{\rm emp} = 1.133$):
   - **Single-star period $P = 26.67152\text{ d}$:** $K_{1P} = +3.00 \pm 2.75\text{ km/s}$ ($\gamma = -60.0\text{ km/s}$, LOO $[+2.0, +4.5]\text{ km/s}$, $\Delta\chi^2_{\rm cal}(K=0) = 1.04$, consistent with zero). $3\sigma$ SB1 upper limit: $K < 12.5\text{ km/s} \Rightarrow M_2 < 0.099\,M_\odot$ ($103\,M_{\rm Jup}$ for $M_1 = 0.323\,M_\odot$).
   - **Twin period $2P = 53.34305\text{ d}$ (both sine signs):** $K_{2P} = +1.50 \pm 2.75\text{ km/s}$ ($\gamma = -60.5\text{ km/s}$, LOO $[-0.5, +4.5]\text{ km/s}$, $\Delta\chi^2_{\rm cal}(K=0) = 0.27$).
     - **$K = +16\text{ km/s}$ is disfavored by $\Delta\chi^2_{\rm cal} = 17.81$ ($4.2\sigma$).**
     - **$K = -16\text{ km/s}$ is disfavored by $\Delta\chi^2_{\rm cal} = 32.36$ ($5.7\sigma$).**
     - $3\sigma$ SB1 upper limit: $|K| < 11.0\text{ km/s} \Rightarrow M_2 < 0.112\,M_\odot$ ($117\,M_{\rm Jup}$).
   - **Independent test on the 17 Gaia-invalidated epochs alone:** $K_{2P} = 0.0 \pm 3.75\text{ km/s}$ ($\gamma = -62.0\text{ km/s}$), independently disfavoring both $+16\text{ km/s}$ ($\Delta\chi^2_{\rm cal} = 13.57$) and $-16\text{ km/s}$ ($\Delta\chi^2_{\rm cal} = 13.73$).

4. **Quantitative SB2 Risk Assessment at $2P = 53.34305\text{ d}$:**  
   Because an equal-mass twin SB2 ($q_L = 1, K_1 = K_2$) leaves SB1 centroid fits blind (confirmed by our injected-SB2 control recovering $K_{\rm SB1} = +2.1 \pm 9.2\text{ km/s}$ for an injected $24.3\text{ km/s}$ twin), we directly evaluated both phase-binned quadrature vs. conjunction stacks and a 2D two-component spectral forward model:
   - **Phase-binned stacks:** The 16 near-quadrature epochs ($|x_{2P}| \ge 0.65$) show sharp, unsplit Ca II lines (mean core depth $0.573$; positive quadrature $0.731$, $v = -59.0\text{ km/s}$; negative quadrature $0.567$, $v = -61.5\text{ km/s}$), equally deep as the 7 near-conjunction epochs ($|x_{2P}| \le 0.40$, mean depth $0.551$, $v = -63.0\text{ km/s}$).
   - **2D spectral SB2 forward model:** An equal-mass circular twin eclipsing binary at $2P = 53.343\text{ d}$ is disfavored at:
     - **$0.323 + 0.323\,M_\odot$ ($K_1 = K_2 = 24.3\text{ km/s}, \Delta v_{\max} = 48.6\text{ km/s}$):** $\Delta\chi^2_{\rm raw} = +16.47$, $\Delta\chi^2_{\rm cal} = +11.32$ ($3.4\sigma$ at $R = 11{,}500$; $\Delta\chi^2_{\rm cal} = +10.12$ / $3.2\sigma$ when marginalizing over nuisance broadening $R_{\rm eff} \in [7000, 11500]$). In 40 correlated-noise twin-SB2 injections, synthetic twins gave $\Delta\chi^2_{\rm raw} = -28.9 \pm 13.5$ (max $-3.03$; $0/40$ reached the observed $+16.47$, $+3.37\sigma$ separation).
     - **$0.25 + 0.25\,M_\odot$ luminosity-split twin ($K_1 = K_2 = 22.3\text{ km/s}, \Delta v_{\max} = 44.6\text{ km/s}$):** $\Delta\chi^2_{\rm raw} = +13.20$, $\Delta\chi^2_{\rm cal} = +9.07$ ($3.0\sigma$ at $R=11{,}500$; $\Delta\chi^2_{\rm cal} = +8.17$ / $2.9\sigma$ with floating $R_{\rm eff}$). In 40 injections, synthetic twins gave $\Delta\chi^2_{\rm raw} = -23.6 \pm 10.7$ (max $-2.71$; $0/40$ reached $0$, $+3.43\sigma$ separation).
     - **Unequal-luminosity SB2 ($q_L \in [0.10, 0.75]$, $K_1 = \pm 22.3\text{ to }\pm 24.3\text{ km/s}$):** Disfavored by $\Delta\chi^2_{\rm cal} = 9.4\text{–}46.9$ ($3.1\sigma\text{–}6.8\sigma$).
   - **Honest residual SB2 caveat:** Lower-separation equal-mass SB2 configurations with $K_1 = K_2 \lesssim 18\text{ km/s}$ ($\Delta v_{\max} \lesssim 36\text{ km/s}$, e.g. highly eccentric twin near apastron at quadrature, or very low-mass pair $\lesssim 0.13 + 0.13\,M_\odot$) are only modestly disfavored ($\Delta\chi^2_{\rm cal} = 3.5$ at $16\text{ km/s}$, $5.0$ at $18\text{ km/s}$), and brown-dwarf / planetary companions ($M_2 \lesssim 0.08\text{–}0.10\,M_\odot$) are completely below Gaia RVS sensitivity.

---

## 1. Data Access, Verification, and Provenance Ledger

### 1.1 Endpoint Status and Alternate Route Resolution
1. **ESA Gaia DataLink (`https://gea.esac.esa.int/data-server/datalink/links?ID=Gaia+DR4+660995883467817472`):** Single polite probe returned `RemoteDisconnected('Remote end closed connection without response')` after 11 s (consistent with the transient 500 / disconnect failures logged in `external_pixels/211904757/extra/esa/*.failed`). No further ESA requests were sent.
2. **Gaia@AIP TAP (`https://gaia.aip.de/tap/sync`):** `/tap/availability` and `/tap/tables` responded HTTP 200, confirming Gaia DR4 tables (`gaiadr4.rvs_epoch_parameters_single`, etc.), but `/tap/sync` returned a 651-byte maintenance HTML page (`"The page is currently down for maintenance"`).
3. **Flatiron Institute Bhumi Gaia DR4 Partner Data Center (`https://bhumi.flatironinstitute.org`):** Public OpenAPI schema (`/openapi.json`) exposes `/dr4/api/rvs/{source_id}`, `/dr4/api/epoch_spectra/rvs/{source_id}`, `/dr4/api/timeseries/epoch_rv/{source_id}`, and `/dr4/api/source/{source_id}`. All returned HTTP 200 cleanly on the first attempt without login or auth bypass.
4. **PHOENIX-ACES Synthetic Templates (Husser et al. 2013, Göttingen / GWDG mirror):** Downloaded 3 high-resolution ($R = 500{,}000$, vacuum wavelength) synthetic models (`T3500_m00`, `T3500_m05`, `T5500_m00`) plus the wavelength grid, hashed on receipt, cropped to 835–880 nm and convolved to Gaia RVS $R = 11{,}500$ into a compact 1.9 MB `.npz` archive (raw full-wavelength FITS unlinked after hashing to keep total `./rvs211/` storage at **3.3 MB** $\ll 150\text{ MB}$).

### 1.2 Verified SHA-256 Receipts

| Artifact | Source URL | Bytes | Raw SHA-256 | UTC End |
|---|---|---:|---|---|
| [bhumi_dr4_rvs_mean.json](raw/bhumi_dr4_rvs_mean.json) | `https://bhumi.flatironinstitute.org/dr4/api/rvs/660995883467817472` | 22,148 | `bd8fbf0b9548c0096ee369ac458f82fe108686300a9be05fbf90f4b58bd629b3` | 2026-12-14T00:30:38Z |
| [bhumi_dr4_rvs_epoch_spectra.json](raw/bhumi_dr4_rvs_epoch_spectra.json) | `https://bhumi.flatironinstitute.org/dr4/api/epoch_spectra/rvs/660995883467817472` | 176,843 | `672d46a323e3d0fdb011226f8f046046231db7b8fb0d1aa34a734a41921363d3` | 2026-12-14T00:30:44Z |
| [bhumi_dr4_source.json](raw/bhumi_dr4_source.json) | `https://bhumi.flatironinstitute.org/dr4/api/source/660995883467817472` | 1,561 | `68589d19c48f1b2749debc5be5a12c3aeacaa54b4c82856ccca881e58a5baf65` | 2026-12-14T00:30:47Z |
| [bhumi_dr4_timeseries_epoch_rv.json](raw/bhumi_dr4_timeseries_epoch_rv.json) | `https://bhumi.flatironinstitute.org/dr4/api/timeseries/epoch_rv/660995883467817472` | 1,053 | `308b11276575a46a9e4807950a135d6f660b3bbe86b4521c5a5e49a765eb3fb7` | 2026-12-14T00:32:10Z |
| `WAVE_PHOENIX-ACES-AGSS-COND-2011.fits` (hashed pre-crop) | `https://ftp.gwdg.de/pub/misc/phoenix/v2.0/HiResFITS/WAVE_PHOENIX-ACES-AGSS-COND-2011.fits` | 12,556,800 | `9befb317a6d37bf8cf031e9ef1ba8a942f2f13786c953348f437aaffadf60f73` | 2026-12-14T00:34:13Z |
| `lte03500-5.00-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits` | `.../Z-0.0/lte03500-5.00-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits` | 6,287,040 | `7439f29021f137067161cf9c1f00b14245c6e9b6ecbfc486dbe4d771f4111106` | 2026-12-14T00:34:23Z |
| `lte03500-5.00-0.5.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits` | `.../Z-0.5/lte03500-5.00-0.5.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits` | 6,287,040 | `cc0cb31c3ef8b128bd03019046a544e955ff879b731ee25178b7a088553fe459` | 2026-12-14T00:34:33Z |
| `lte05500-4.50-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits` | `.../Z-0.0/lte05500-4.50-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits` | 6,287,040 | `8c1200f528e56bce516026f1f6f404299033ddfa5acd6bcfd4a1ca33cf8cb2a5` | 2026-12-14T00:34:46Z |
| [phoenix_rvs_templates.npz](templates/phoenix_rvs_templates.npz) | Derived (835–880 nm vacuum window + $R=11{,}500$ grids) | 1,926,693 | `42b629b4b55e015e27de84befabdf533c8e6f87afde0c805dcdf0f93a25b3b26` | 2026-12-14T00:34:46Z |

Full machine-readable receipts are stored in [raw/receipts.json](raw/receipts.json), per-file `raw/*.meta.json`, and [templates/template_receipts.json](templates/template_receipts.json).

### 1.3 Physical Verification of Wavelength Frame, Timestamps, and Noise
- **Wavelength frame:** The three Ca II IR triplet absorption cores in `bhumi_dr4_rvs_mean.json` fall at `850.050, 854.450, 866.450 nm` (within $\le 0.014\text{ nm}$ = 0.56 px of their **vacuum rest wavelengths** `850.036, 854.444, 866.452 nm`), confirming rest-frame vacuum wavelengths. In the unshifted stack of the 24 `bhumi_dr4_rvs_epoch_spectra.json` spectra, the same lines fall at `849.875, 854.275, 866.250 nm` ($\approx -62\text{ km/s}$), confirming barycentric vacuum wavelengths (`frame = "barycentric"`).
- **Cross-mirror consistency:** All 24 `transit_id`s and all 21 non-null epoch RVs match `asassn/gaia.json` to $0.001\text{ km/s}$. The timestamp difference $(\text{time}_{\rm TCB} + 2455197.5) - \text{BJD}_{\rm TDB}$ grows smoothly from $+18.46\text{ s}$ (2014) to $+21.01\text{ s}$ (2019), matching relativistic TCB−TDB drift, except 1-CCD epoch 14 (`combined_ccds = 1`, $+14.83\text{ s}$, $-4.8\text{ s}$ single-CCD centroid offset).
- **Per-epoch noise and pixel correlation:** Across `847.2–868.8 nm` (with $4.5\sigma$ cosmic-ray/outlier pixel clipping removing 0–2 pixels per transit; all 24 transits have `contaminated = False`), empirical per-epoch pixel standard deviation is $\sigma_i \in [0.348, 0.835]$ (median $0.513$; per-pixel S/N $\approx 1.2\text{–}2.9$ per transit). Stacking all 24 epochs at $v = -61.61\text{ km/s}$ reproduces `rvs_mean_spectrum` with Pearson $r = 0.9365$ and median combined pixel error $0.0995$ (matching `rvs_mean_spectrum` median `flux_error = 0.1040` and `rvs_spec_sig_to_noise = 9.564`).
- **Lag-1 pixel autocorrelation:** Resampling CCD spectra onto the 0.025 nm grid introduces positive lag-1 residual correlation across the 24 epochs: median $\rho_1 = +0.2276$ ($\rho_2 = +0.0183, \rho_3 = +0.0546$). The analytic lag-1 variance inflation factor is $g_{\rm lag1} = 1 + 2\rho_1 = 1.455$; our 80 empirical circularly shifted correlated-residual Monte Carlo null controls measure $g_{\rm emp} = 1.133$ (`1P`: $1.082$, `2P`: $1.185$). We **conservatively adopt $g_{\rm cal} = \max(g_{\rm lag1}, g_{\rm emp}) = 1.455$** for all reported $\Delta\chi^2_{\rm cal} = \Delta\chi^2_{\rm raw} / g_{\rm cal}$ and uncertainties.

---

## 2. Gaia DR4 CU6 Pipeline Flag Audit & Template Comparison

### 2.1 Why Gaia DR4 CU6 Failed on 17/24 Epochs
From `external_pixels/211904757/extra/esa/{all_source_rvs,all_source_flags,ap_rvs,ap_xp}.csv` and the official Gaia DR4 CU6 papers (Sartoretti et al. 2026, arXiv:2612.05093; Blomme et al. 2026, arXiv:2612.04042):
- **Default 5500 K fallback (`rv_atm_param_origin = 0`):** Because `external_apparent_grvs = 12.993 > 12`, CU6 assigned the default solar-type template ($T_{\rm eff} = 5500\text{ K}, \log g = 4.5, \text{[Fe/H]} = 0.0$) used for 14.5% of faint stars — a **2000 K mismatch** relative to GSP-Phot ($3522\text{ K}, \log g = 4.88, \text{[Fe/H]} = -0.47$), GSP-Spec ($3517\text{ K}, \log g = 5.23, \text{[M/H]} = -0.89$), and LAMOST (`dM2`, $\approx 3500\text{ K}$).
- **Unflagged mismatch in the faint run:** Sartoretti et al. (2026) note that default-template stars produce the largest volume of outliers (requiring strict UMAP cuts), **and** that UMAP `template_mismatch` flagging is evaluated **only in the BRIGHT sample ($G_{\rm RVS}^{\rm ext} \le 12$)**. Thus `radial_velocity_single_is_valid = true` despite `rv_mean_ccf_max = 0.0708`, `rv_uwe = 14.93` (`rv_uwe_robust = 5.07`), and `rv_chisq_pvalue = 0.0`.
- **Combined multi-transit RV succeeded (`rv_single_method_used = 2`):** Because method 2 sums all 21 transit CCFs before locating the peak, the combined RV (`-61.61 ± 2.92 km/s`) recovered the star's true systemic velocity (matching LAMOST `-62.5 to -69.7 km/s`), even while individual transit CCFs broke down.
- **Per-epoch invalidation bits:**
  - **14/24 epochs (`rv_invalid_reason = 512`, bit 9):** *"Too high probability of being an outlier"* — Blomme et al. (2026, Sect. 5) show that faint $G_{\rm RVS} \approx 13$ epoch RVs develop nearly-uniform random noise wings across the RV search window (here `-646.1, -422.0, -190.5, +148.2, +410.6 km/s`).
  - **3/24 epochs (`rv_invalid_reason = 2048`, bit 11):** *"No radial velocity from pipeline"* — for $G_{\rm RVS} < 14$, triggered primarily when the CCF peak hits the edge of the explored RV grid.
  - **7/24 valid epochs (`rv_invalid_reason = 0`), 6 clean (`outlier_status in {0, -1}`):** Retaining only these 6 epochs created severe post-selection bias.
- **Same-day transit pairs expose the noise floor directly:** Five transit pairs were observed within $1.78\text{–}4.23\text{ hours}$ ($\Delta\phi < 0.004$):

| Pair (idx) | $\Delta t$ (hr) | $x_{2P}$ | Gaia DR4 5500 K RV (km/s) | Gaia `valid` / `inv` | PHOENIX 3500 K RV (km/s) | Pixel $\sigma_i$ |
|---|---:|---:|---|---|---|---|
| 0–1 | 1.78 | $+0.698$ | $-646.05$ / $-422.02$ | F/F (`512/512`) | $-20.0$ / $-57.5$ | 0.628 / 0.835 |
| 4–5 | 1.78 | $+0.747$ | $-190.52$ / $-103.84$ | F/F (`512/512`) | $-77.0$ / $-102.0$ | 0.535 / 0.560 |
| 6–7 | 1.78 | $+0.945$ | $-42.28$ / $-51.28$ | T/T (`0/0`) | $-59.0$ / $-48.5$ | 0.471 / 0.628 |
| **10–11** | **4.23** | **$-0.905$** | **$-59.63$ / $-91.01$** | **F/T (`512/0`)** | **$-55.0$ / $-93.5$** | **0.348 / 0.519** |
| 14–15 | 1.78 | $-0.312$ | `NaN` / $-70.15$ | F/F (`2048/512`) | $-55.5$ / $-70.0$ | 0.754 / 0.377 |

Pair **10–11** is decisive: Epoch 10 has the **lowest noise of all 24 transits** ($\sigma = 0.348$, $\Delta\chi^2 = 47.6$ detection) and sits right at systemic velocity ($-59.6\text{ km/s}$ in Gaia, $-55.0\text{ km/s}$ with 3500 K), yet was rejected by bit 9 (`512`), whereas noisier Epoch 11 ($\sigma = 0.519$) just **4.23 hours later** at $-91.0\text{ km/s}$ was retained as "clean" and anchored the negative-quadrature end of the apparent $+16\text{ km/s}$ slope.

### 2.2 Cool 3500 K vs. 5500 K Template Match on `rvs_mean_spectrum`

| Spectral Window ($N_{\rm pix}$) | Template ($R = 11{,}500$) | $\chi^2$ | $\chi^2_{\rm red}$ | $\Delta\chi^2$ vs. flat | Pearson $r$ | $\Delta v$ (km/s) |
|---|---|---:|---:|---:|---:|---:|
| Full `846.8–869.2 nm` (897) | **PHOENIX 3500 K, $\log g=5.0, \text{[Fe/H]}=-0.5$ (flat)** | **1038.7** | **1.158** | **+314.4** | 0.498 | $-1.0$ |
| Full `846.8–869.2 nm` (897) | PHOENIX 3500 K, $\log g=5.0, \text{[Fe/H]}=0.0$ (flat) | 1049.0 | 1.169 | +304.1 | 0.490 | $-1.5$ |
| Full `846.8–869.2 nm` (897) | PHOENIX 5500 K, $\log g=4.5, \text{[Fe/H]}=0.0$ (flat) | 1066.1 | 1.189 | +287.0 | 0.511 | $-0.5$ |
| Full `846.8–869.2 nm` (897) | PHOENIX 3500 K, $\text{[Fe/H]}=-0.5$ (unflattened) | **1037.7** | **1.157** | **+315.4** | 0.499 | $-1.0$ |
| Full `846.8–869.2 nm` (897) | PHOENIX 5500 K, $\text{[Fe/H]}=0.0$ (unflattened) | 1105.8 | 1.233 | +247.4 | 0.494 | $-0.5$ |
| Ca II triplet $\pm 0.6\text{ nm}$ (144) | **PHOENIX 3500 K, $\text{[Fe/H]}=-0.5$ (unflattened)** | **141.3** | **0.981** | **+186.6** | **0.769** | $+3.0$ |
| Ca II triplet $\pm 0.6\text{ nm}$ (144) | PHOENIX 5500 K, $\text{[Fe/H]}=0.0$ (unflattened) | 189.6 | 1.317 | +138.3 | 0.717 | $+3.0$ |
| Non-Ca II cool lines (753) | **PHOENIX 3500 K, $\text{[Fe/H]}=0.0$ (flat)** | **864.1** | **1.147** | **+12.1** | **0.213** | $-6.5$ |
| Non-Ca II cool lines (753) | PHOENIX 3500 K, $\text{[Fe/H]}=-0.5$ (flat) | 869.1 | 1.154 | +7.0 | 0.207 | $-6.0$ |
| Non-Ca II cool lines (753) | PHOENIX 5500 K, $\text{[Fe/H]}=0.0$ (flat / unflat) | 879.7 / 906.8 | 1.168 / 1.204 | **$-3.6$ / $-30.7$** | 0.168 / 0.144 | $-6.5$ |

Outside the Ca II triplet, the 5500 K template is **actively worse than a flat continuum** ($\Delta\chi^2 = -3.6$ flattened, $-30.7$ unflattened), whereas the 3500 K templates match both the Ca II wing profiles ($\chi^2_{\rm red} = 0.981$) and the cool neutral/TiO features ($\Delta\chi^2 = +7.0$ to $+12.1$). See [fig1_mean_rvs_templates.png](figures/fig1_mean_rvs_templates.png).

---

## 3. Re-Measured Epoch RVs and Joint 2D Spectral Orbital Tests

### 3.1 Per-Epoch Linear Fits (Locked `src/epic211_rv.py:solve` Formalism)
Using per-epoch velocity extraction on the exact same subsets as `src/epic211_rv.py` (`results/per_epoch_linear_fits.csv`):

| Dataset / Template | Period | $N$ | $K$ (km/s) | Inflated SE | $z$ | $p_{\rm GOF}$ | LOO Range (km/s) |
|---|---|---:|---:|---:|---:|---:|---|
| Gaia DR4 5500 K (clean 6) | $1P$ | 6 | $-13.74$ | 7.46 | $-1.84$ | 0.154 | $[-18.16, +2.52]$ |
| **Gaia DR4 5500 K (clean 6)** | **$2P$** | **6** | **$+16.23$** | **5.98** | **$+2.71$** | **0.362** | **$[+8.70, +19.98]$** |
| Gaia DR4 5500 K (valid 7) | $2P$ | 7 | $+19.77$ | 4.53 | $+4.36$ | 0.383 | $[+13.14, +23.31]$ |
| PHOENIX 3500 K (same clean 6) | $2P$ | 6 | $+13.03$ | 7.86 | $+1.66$ | 0.041 | $[+3.42, +18.42]$ |
| PHOENIX 3500 K (same valid 7) | $2P$ | 7 | $+11.13$ | 5.82 | $+1.91$ | 0.065 | $[+1.95, +15.95]$ |
| **PHOENIX 3500 K (all 24, local)** | **$1P$** | **24** | **$+9.75$** | **8.70** | **$+1.12$** | **0.000** | **$[+3.35, +14.51]$** |
| **PHOENIX 3500 K (all 24, local)** | **$2P$** | **24** | **$+4.57$** | **9.20** | **$+0.50$** | **0.000** | **$[+1.11, +9.14]$** |

Simply swapping to the 3500 K template on the same 6/7 epochs already drops significance below $2\sigma$ (LOO down to $+1.95\text{ km/s}$), and including all 24 epochs drops the $2P$ slope to $z = 0.50$. However, per-epoch argmins at S/N $\approx 1.2\text{–}2.9$ still suffer from nonlinear peak-picking noise ($p_{\rm GOF} \approx 0$).

### 3.2 Primary Result: Joint 2D Pixel-Level Spectral Likelihood (All 24 Epochs)
To eliminate single-epoch argmin bias entirely, we evaluate the exact joint pixel-level $\chi^2(\gamma, K)$ across all 24 epochs simultaneously (`~20,700` pixels), calibrated by $g_{\rm cal} = 1.455$ (`results/rvs_analysis_summary.json` and `results/joint_2d_sensitivity.csv`):

| Template / Variant | Period | $N_{\rm ep}$ | $\gamma$ (km/s) | $K_{\rm best} \pm \sigma_{\rm cal}$ (km/s) | LOO $K$ (km/s) | $\Delta\chi^2_{\rm cal}(0)$ | $\Delta\chi^2_{\rm cal}(+16)$ | $\Delta\chi^2_{\rm cal}(-16)$ | $3\sigma$ $K_{\max}$ (km/s) | $3\sigma$ $M_{2,\max}$ ($M_\odot$) |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| **T3500 [Fe/H]=−0.5 (Primary)** | **$1P$ (26.67 d)** | **24** | **$-60.0$** | **$+3.00 \pm 2.75$** | $[+2.0, +4.5]$ | **1.04** | **16.06** | **32.76** | **12.5** | **0.099** |
| **T3500 [Fe/H]=−0.5 (Primary)** | **$2P$ (53.34 d)** | **24** | **$-60.5$** | **$+1.50 \pm 2.75$** | $[-0.5, +4.5]$ | **0.27** | **17.81** | **32.36** | **11.0** | **0.112** |
| T3500 [Fe/H]=0.0 | $1P$ | 24 | $-61.0$ | $+3.50 \pm 2.75$ | $[+2.5, +5.0]$ | 1.18 | 14.68 | 29.06 | 13.0 | 0.103 |
| T3500 [Fe/H]=0.0 | $2P$ | 24 | $-61.0$ | $+1.00 \pm 2.75$ | $[-1.5, +4.5]$ | 0.11 | 16.46 | 28.70 | 11.0 | 0.112 |
| T5500 [Fe/H]=0.0 (CU6 default) | $1P$ | 24 | $-59.5$ | $+1.00 \pm 3.00$ | $[-1.0, +2.5]$ | 0.06 | 18.54 | 29.55 | 11.0 | 0.085 |
| T5500 [Fe/H]=0.0 (CU6 default) | $2P$ | 24 | $-58.0$ | $+5.00 \pm 2.75$ | $[+3.0, +8.5]$ | 2.32 | 11.22 | 35.79 | 14.5 | 0.157 |
| T3500 unflattened ($R=11{,}500$) | $2P$ | 24 | $-60.5$ | $+1.50 \pm 2.75$ | — | 0.28 | 17.75 | 32.45 | 11.0 | 0.112 |
| T3500 $R = 8{,}000$ | $2P$ | 24 | $-61.5$ | $+3.50 \pm 3.50$ | — | 0.88 | 9.79 | 25.82 | 15.0 | 0.164 |
| T3500 $R = 9{,}500$ | $2P$ | 24 | $-61.0$ | $+2.50 \pm 3.00$ | — | 0.55 | 13.11 | 28.59 | 13.0 | 0.137 |
| T3500 $R = 13{,}000$ | $2P$ | 24 | $-60.5$ | $+1.00 \pm 2.50$ | — | 0.16 | 21.20 | 35.08 | 9.5 | 0.094 |
| T3500 Ca II windows only | $2P$ | 24 | $-59.5$ | $+1.00 \pm 3.25$ | — | 0.08 | 13.91 | 20.75 | 12.5 | 0.130 |
| T3500 non-Ca II lines only | $2P$ | 24 | $-64.0$ | $-0.50 \pm 5.50$ | — | 0.01 | 2.86 | 7.78 | 34.0 | 0.548 |
| T3500 `ccds >= 2` | $2P$ | 23 | $-61.0$ | $+1.50 \pm 2.75$ | — | 0.33 | 16.21 | 32.67 | 11.5 | 0.118 |
| T3500 high-S/N ($\sigma < 0.55$) | $2P$ | 15 | $-63.0$ | $+0.50 \pm 3.25$ | — | 0.03 | 12.11 | 22.78 | 13.0 | 0.137 |
| T3500 Gaia `clean` epochs only | $2P$ | 6 | $-57.5$ | $+3.00 \pm 5.25$ | — | 0.30 | 2.72 | 12.49 | 40.5 | 0.751 |
| **T3500 Gaia `invalid` epochs only** | **$2P$** | **17** | **$-62.0$** | **$0.00 \pm 3.75$** | — | **0.00** | **13.57** | **13.73** | **12.5** | **0.130** |

- **Ephemeris timing propagation:** Across 64 evenly spaced posterior `(t0, P)` draws from `epic211_archive.draws('posterior')`, the dispersion in best-fit $K_{1P}$ and $K_{2P}$ is $0.00\text{ km/s}$ on our $0.5\text{ km/s}$ grid (timing uncertainty is completely negligible compared to the $2.75\text{ km/s}$ spectral uncertainty).
- See [fig2_epoch_rvs_and_profiles.png](figures/fig2_epoch_rvs_and_profiles.png).

---

## 4. Quantitative SB2 Risk Analysis ($2P = 53.34305\text{ d}$)

A circular equal-mass twin eclipsing binary at $2P = 53.34305\text{ d}$ with $M_1 = M_2 = 0.323\,M_\odot$ has $K_1 = K_2 = 24.30\text{ km/s}$ ($\Delta v_{\max} = 48.6\text{ km/s} \approx 1.86\times\text{FWHM}_{\rm RVS}$). If the observed luminosity is split equally between two identical M-dwarfs ($L \propto M^{2.5} \Rightarrow M_1 = M_2 \approx 0.25\,M_\odot$), then $K_1 = K_2 = 22.31\text{ km/s}$ ($\Delta v_{\max} = 44.6\text{ km/s}$). Because an equal-luminosity twin SB2 leaves SB1 centroid fits near zero, we test SB2 directly in two independent ways:

### 4.1 Model-Independent Quadrature vs. Conjunction Phase Stacks
- **Quadrature (`|x_2P| >= 0.65`, 16 epochs, median pixel err 0.127):** Best-fit $v = -60.0\text{ km/s}$, Ca II core depths `(0.563, 0.608, 0.548)`, mean **0.573**. Splitting by sign gives `QUAD +` (10 epochs, $v = -59.0\text{ km/s}$, mean Ca II depth **0.731**) and `QUAD −` (6 epochs, $v = -61.5\text{ km/s}$, mean Ca II depth **0.567**).
- **Conjunction (`|x_2P| <= 0.40`, 7 epochs, median pixel err 0.166):** Best-fit $v = -63.0\text{ km/s}$, Ca II core depths `(0.463, 0.488, 0.701)`, mean **0.551**.
- There is **no line splitting and no quadrature line shallowing/broadening** relative to conjunction (see [fig3_sb2_risk_and_controls.png](figures/fig3_sb2_risk_and_controls.png), left panel).

### 4.2 Joint 2D Spectral SB2 Forward Model (`results/sb2_twin_profile.csv`, `results/sb2_2d_grid_2P.csv`)
Modeling $M_i(\lambda) = (1 + q_L)^{-1} T(\gamma + K_1 x_{2P,i}) + q_L(1 + q_L)^{-1} T(\gamma - K_2 x_{2P,i})$ with PHOENIX 3500 K (`[Fe/H]=-0.5`):

| Twin SB2 Model ($q_L = 1, K_1 = K_2 = K$) | $\Delta v_{\max}$ (km/s) | $\Delta\chi^2_{\rm raw}$ ($R=11{,}500$) | $\Delta\chi^2_{\rm cal}$ ($R=11{,}500$) | $\Delta\chi^2_{\rm cal}$ ($R_{\rm eff}$ floated $\le 11{,}500$) | Empirical MC Twin Separation |
|---|---:|---:|---:|---:|---|
| $K = 10.0\text{ km/s}$ | 20.0 | $+1.06$ | $+0.73$ | $+0.95$ | Not excluded |
| $K = 16.0\text{ km/s}$ | 32.0 | $+5.14$ | $+3.53$ | $+3.29$ | $+2.1\sigma$ vs. injected twin (1/40) |
| $K = 20.0\text{ km/s}$ | 40.0 | $+9.85$ | $+6.77$ | $+6.07$ | $\approx 2.6\sigma$ disfavored |
| **$K = 22.3\text{ km/s}$ ($0.25+0.25\,M_\odot$)** | **44.6** | **$+13.20$** | **$+9.07$** | **$+8.17$** | **$+3.43\sigma$ vs. injected twin (0/40)** |
| **$K = 24.3\text{ km/s}$ ($0.323+0.323\,M_\odot$)** | **48.6** | **$+16.47$** | **$+11.32$** | **$+10.12$** | **$+3.37\sigma$ vs. injected twin (0/40)** |
| $K = 30.0\text{ km/s}$ | 60.0 | $+27.65$ | $+19.00$ | $+17.08$ | $+5.42\sigma$ vs. injected twin (0/40) |

Across unequal-luminosity SB2 models assuming an M-dwarf mass-luminosity scaling $q_m = q_L^{0.4}$ ($K_2 = K_1 / q_m$) at $2P = 53.343\text{ d}$ (optimizing $\gamma$ at every grid point):
- **$q_L = 0.75$ ($q_m = 0.89$):** $K_1 = \pm 22.3\text{ km/s}$ disfavored by $\Delta\chi^2_{\rm cal} = +9.39$ ($+K$) / $+11.40$ ($-K$); $K_1 = \pm 24.3\text{ km/s}$ by $+11.87$ / $+14.18$.
- **$q_L = 0.50$ ($q_m = 0.76$):** $K_1 = \pm 22.3\text{ km/s}$ disfavored by $+11.28$ / $+16.53$; $K_1 = \pm 24.3\text{ km/s}$ by $+14.13$ / $+20.10$.
- **$q_L = 0.25$ ($q_m = 0.57$):** $K_1 = \pm 22.3\text{ km/s}$ disfavored by $+16.53$ / $+27.44$; $K_1 = \pm 24.3\text{ km/s}$ by $+20.35$ / $+32.45$.
- **$q_L = 0.10$ ($q_m = 0.40$):** $K_1 = \pm 22.3\text{ km/s}$ disfavored by $+24.51$ / $+40.68$; $K_1 = \pm 24.3\text{ km/s}$ by $+29.16$ / $+46.91$.
- Note also Gaia DR4's own CU6 flags: `rv_assumed_sb2 = false`, `fraction_double_lined = 0.0`.

---

## 5. Correlated-Residual Injected-Shift Controls

To verify zero algorithmic bias and calibrate uncertainties against the true non-Gaussian, lag-1 correlated epoch noise, we circularly shifted (and randomly flipped) the **actual 24 epoch residual arrays** $R_i(\lambda)$ and injected known noiseless PHOENIX 3500 K SB1 and SB2 signals:

| Control Case | Trials | Injected Truth | Recovered Metric (Mean $\pm$ SD) | Empirical Detection / Separation |
|---|---:|---|---|---|
| Null $1P$ | 80 | $K = 0$ | $K_{\rm rec} = +0.31 \pm 2.34\text{ km/s}$ | $g_{\rm emp} = 1.082$, 95% $\Delta\chi^2_{\rm raw} = 3.60$ |
| Null $2P$ | 80 | $K = 0$ | $K_{\rm rec} = -0.46 \pm 2.70\text{ km/s}$ | $g_{\rm emp} = 1.185$, 95% $\Delta\chi^2_{\rm raw} = 3.91$ |
| SB1 $1P, K=+16$ | 40 | $+16.0\text{ km/s}$ | $K_{\rm rec} = +16.21 \pm 2.75\text{ km/s}$ (bias $+0.21$) | **100%** detected ($\Delta\chi^2_{\rm raw} > 9 g_{\rm emp}$; med $43.5$) |
| SB1 $2P, K=+16$ | 40 | $+16.0\text{ km/s}$ | $K_{\rm rec} = +16.39 \pm 3.32\text{ km/s}$ (bias $+0.39$) | **100%** detected (med $\Delta\chi^2_{\rm raw} = 39.0$) |
| SB1 $2P, K=-16$ | 40 | $-16.0\text{ km/s}$ | $K_{\rm rec} = -16.21 \pm 2.44\text{ km/s}$ (bias $-0.21$) | **100%** detected (med $\Delta\chi^2_{\rm raw} = 40.2$) |
| SB1 $2P, K=+24.3$ | 40 | $+24.3\text{ km/s}$ | $K_{\rm rec} = +23.82 \pm 2.46\text{ km/s}$ (bias $-0.48$) | **100%** detected (med $\Delta\chi^2_{\rm raw} = 76.2$) |
| SB2 twin $K=16$ | 40 | $K_1=K_2=16, q_L=1$ | $\Delta\chi^2_{\rm raw}(\text{SB2}-\text{null}) = -9.31 \pm 6.97$ (max $+6.30$) | SB1 blind ($+1.5 \pm 6.2$); obs $+5.14$ is $+2.07\sigma$ above twin |
| SB2 twin $K=22.3$ | 40 | $0.25+0.25\,M_\odot, q_L=1$ | $\Delta\chi^2_{\rm raw}(\text{SB2}-\text{null}) = -23.57 \pm 10.71$ (max $-2.71$) | SB1 blind ($-0.1 \pm 8.6$); obs $+13.20$ is **$+3.43\sigma$** above twin (0/40) |
| SB2 twin $K=24.3$ | 40 | $0.323+0.323\,M_\odot, q_L=1$ | $\Delta\chi^2_{\rm raw}(\text{SB2}-\text{null}) = -28.91 \pm 13.48$ (max $-3.03$) | SB1 blind ($+2.1 \pm 9.2$); obs $+16.47$ is **$+3.37\sigma$** above twin (0/40) |
| SB2 twin $K=30.0$ | 40 | $K_1=K_2=30, q_L=1$ | $\Delta\chi^2_{\rm raw}(\text{SB2}-\text{null}) = -51.16 \pm 14.55$ (max $-12.63$) | SB1 blind ($-1.3 \pm 17.1$); obs $+27.65$ is **$+5.42\sigma$** above twin (0/40) |
| SB2 $q_L=0.5$ | 40 | $K_1=20, K_2=26.3$ | $\Delta\chi^2_{\rm raw}(\text{SB2}-\text{null}) = -27.36 \pm 12.12$ (max $-3.45$) | SB1 recovers $+11.3 \pm 4.9$; obs $+12.27$ is **$+3.27\sigma$** above SB2 (0/40) |

---

## 6. Empirical Caveats & Boundaries of Inference

1. **No Planetary Mass Sensitivity:** With $\sigma_{\rm cal}(K) = 2.75\text{ km/s}$, Gaia DR4 RVS is strictly a km/s diagnostic against stellar companions ($M_2 \gtrsim 0.10\,M_\odot$ for SB1, $\gtrsim 0.20\text{–}0.25\,M_\odot$ for equal-mass twin SB2). Sub-stellar companions (brown dwarfs $\lesssim 0.08\,M_\odot$ and planets, where $K \sim 0.5\text{–}150\text{ m/s}$) are completely undetectable here.
2. **Circular-Orbit & Phase-Locked Assumption:** Both $1P$ and $2P$ models assume circular orbits locked to the frozen K2 transit ephemeris. A strongly eccentric binary ($e \gtrsim 0.4$) with periastron/apastron oriented to compress velocity excursions during the 16 sampled quadrature epochs could weaken the SB2 exclusion; however, equal-depth alternating eclipses at $P$ require $e \cos\omega \approx 0$.
3. **Residual Low-Amplitude SB2 Space:** Equal-luminosity SB2 models with $K_1 = K_2 \lesssim 18\text{ km/s}$ ($\Delta v_{\max} \lesssim 36\text{ km/s}$) are not excluded at $3\sigma$ ($\Delta\chi^2_{\rm cal} = 3.5\text{–}5.0$) due to the finite Gaia RVS resolution ($\text{FWHM} = 26.1\text{ km/s}$) and per-epoch S/N $\approx 1.2\text{–}2.9$.
4. **Slight Preference for $R_{\rm eff} \approx 8{,}500$ vs. $11{,}500$:** On the 24-epoch stack, $R_{\rm eff} = 8{,}500$ improves $\chi^2_{\rm raw}$ by $3.47$ ($\Delta\chi^2_{\rm cal} = 2.38$, $1.5\sigma$, statistically insignificant) over $R = 11{,}500$, consistent with resampling/instrumental LSF smoothing, mild rotational broadening, or pressure-broadening mismatch in PHOENIX Ca II wings. Marginalizing over $R_{\rm eff} \in [7000, 11500]$ shifts the $0.323+0.323\,M_\odot$ twin disfavoring only slightly from $\Delta\chi^2_{\rm cal} = 11.32$ to $10.12$ ($3.2\sigma$).
5. **No Per-Epoch `flux_error` in Bhumi JSON:** Bhumi's `/dr4/api/epoch_spectra/rvs/` payload provides per-epoch `flux` (and `rvs_mean_spectrum` provides `flux_error`) without per-epoch `flux_error` arrays. We therefore derived per-epoch noise $\sigma_i$ empirically from each epoch's own MAD-clipped residuals and verified that the combined inverse-variance noise ($0.0995$) matches the official `rvs_mean_spectrum` `flux_error` ($0.1040$) and that empirical correlated-residual MC controls reproduce our profile-likelihood uncertainties to 2%.
6. **Blended Background / Hierarchical Companion Caveat:** A faint background or wide-orbit third star contributing $\lesssim 10\%$ of the 855 nm flux would not be excluded by RVS spectroscopy alone.

---

## 7. Independent Reproduction Commands

All scripts run single-threaded with `PYTHONDONTWRITEBYTECODE=1` from the workspace root:

```bash
source env.sh
python3 rvs211/fetch_rvs.py          # Re-fetch Gaia DR4 RVS mean & 24 epoch spectra + receipts
python3 rvs211/fetch_templates.py    # Re-fetch PHOENIX-ACES HiRes templates + build 1.9 MB NPZ
python3 rvs211/analyze_rvs.py        # Deterministic (seed=211904757) full analysis, MC controls & figures (~17 s)
```

### Produced Artifacts (`./rvs211/`, total size 3.3 MB)
- Scripts: [fetch_rvs.py](fetch_rvs.py), [fetch_templates.py](fetch_templates.py), [analyze_rvs.py](analyze_rvs.py)
- Raw data & receipts: [raw/bhumi_dr4_rvs_mean.json](raw/bhumi_dr4_rvs_mean.json), [raw/bhumi_dr4_rvs_epoch_spectra.json](raw/bhumi_dr4_rvs_epoch_spectra.json), [raw/bhumi_dr4_source.json](raw/bhumi_dr4_source.json), [raw/bhumi_dr4_timeseries_epoch_rv.json](raw/bhumi_dr4_timeseries_epoch_rv.json), [raw/receipts.json](raw/receipts.json), [templates/phoenix_rvs_templates.npz](templates/phoenix_rvs_templates.npz), [templates/template_receipts.json](templates/template_receipts.json)
- Quantitative outputs: [results/rvs_analysis_summary.json](results/rvs_analysis_summary.json), [results/epoch_rvs_comparison.csv](results/epoch_rvs_comparison.csv), [results/per_epoch_linear_fits.csv](results/per_epoch_linear_fits.csv), [results/joint_2d_sensitivity.csv](results/joint_2d_sensitivity.csv), [results/sb2_twin_profile.csv](results/sb2_twin_profile.csv), [results/sb2_2d_grid_2P.csv](results/sb2_2d_grid_2P.csv), [results/analyze_rvs.log](results/analyze_rvs.log)
- Figures: [figures/fig1_mean_rvs_templates.png](figures/fig1_mean_rvs_templates.png), [figures/fig2_epoch_rvs_and_profiles.png](figures/fig2_epoch_rvs_and_profiles.png), [figures/fig3_sb2_risk_and_controls.png](figures/fig3_sb2_risk_and_controls.png)
