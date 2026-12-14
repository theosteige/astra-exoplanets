# Archival Static Direct-Imaging & Companion-Constraint Analysis: EPIC 211904757 / TIC 175264879

**Target:** EPIC 211904757 = TIC 175264879 = Gaia DR2/DR3/DR4 `660995883467817472` = 2MASS `J08403514+1847490`  
**Coordinates (Gaia DR4, epoch 2017.5):** $\alpha = 130.14671082^\circ$, $\delta = +18.79649230^\circ$  
**Astrometry (Gaia DR4):** $\varpi = 12.59034 \pm 0.02036\,\mathrm{mas}$ ($d = 79.43 \pm 0.13\,\mathrm{pc}$; $1'' \equiv 79.43\,\mathrm{AU}$), $\mu_{\alpha*} = +48.278 \pm 0.011\,\mathrm{mas\,yr^{-1}}$, $\mu_\delta = -92.232 \pm 0.007\,\mathrm{mas\,yr^{-1}}$ ($\mu_{\rm tot} = 104.10\,\mathrm{mas\,yr^{-1}}$, $\mathrm{PA} = 152.37^\circ$)  
**Host Photometry (TIC v8.2 / 2MASS / Gaia DR4):** $G = 14.660$, $G_{\rm BP} = 15.921$, $G_{\rm RP} = 13.517$, $g = 16.549$, $r = 15.053$, $i = 14.494$, $z = 13.376$, $J = 12.038$, $H = 11.450$, $K_s = 11.249$ ($T_{\rm eff} \approx 3500\,\mathrm{K}$ M3V dwarf)  
**Scope:** Strictly static archival direct imaging and Gaia catalog metadata only (no light curves, K2/TESS images or pixel series, epoch astrometry/photometry, RVs, or spectra). No planet validation or discovery claim is made here.

---

## Executive Summary

1. **No High-Resolution AO, Speckle, or Space Direct Imaging Exists:** Independent archival searches across ExoFOP, MAST (HST/JWST), Keck Observatory Archive (KOA: NIRC2, OSIRIS, NIRC, LRIS, MOSFIRE, DEIMOS, HIRES, KCWI, guider), ESO ObsCore (VLT/SPHERE/NaCo/HAWK-I), CADC (HST/JWST/CFHT/Subaru/Gemini), WDS, and published Kepler/K2/TESS speckle/AO VizieR catalogs confirm **zero public AO, speckle, HST, or JWST direct-imaging observations** of EPIC 211904757. *(Direct Gemini GOA API queries returned HTTP 403 behind an anti-bot login wall; the CADC Gemini mirror shows zero on-target Gemini imaging.)*
2. **Priority ExoFOP UKIRT WFCAM K-band (`211904757I-kc20160122.fits`, 2016-01-22):**
   - **Critical Forensic Geometry Finding:** The ExoFOP cutout FITS header (`CTYPE1='RA---ZPN'`, `PV2_3=-60`) carries a **corrupted `CRPIX` WCS shifted by $296.1''$ ($4.93'$)**—which also corrupted the blue coordinate labels on the ExoFOP PNG (`211904757I-kc20160122.png`, printed as $08^{\rm h}40^{\rm m}14.5^{\rm s}, +18^\circ48'20''$ instead of $08^{\rm h}40^{\rm m}35.2^{\rm s}, +18^\circ47'47''$). Asterism matching of the 3 brightest sources in the frame against Gaia DR4 (propagated to epoch 2016.059) **unambiguously confirms the pixels show EPIC 211904757** and yields an exact local Gaia-anchored pixel scale of **$0.20168''\,\mathrm{pix}^{-1}$** ($2\times2$ microstepped from native $0.40''$ WFCAM pixels; $+0.56\%$ above the linear CD matrix due to ZPN distortion; cutout FOV $= 90.8'' \times 90.8''$, North $= -X$, East $= +Y$).
   - **Linearity & PSF:** Completely unsaturated (peak $24{,}691\,\mathrm{ADU}$, empirical ZP $= 23.954$ vs header `MAGZPT=23.952`, $\Delta K$ to the $52.4''$ NE reference star agrees with 2MASS within $0.06\,\mathrm{mag}$). Measured target PSF FWHM is **$0.857''$ (Moffat, $\beta=4.66$, $e=0.078$) / $0.915''$ (Gaussian)**—slightly broader than the chip-wide header `SEEING=0.800''`, and matching the unsaturated NE ($0.849''$) and SE ($0.880''$) field stars identically. An apparent NNW flare in circular azimuthal-median residuals at $1.0''$–$2.0''$ is proven to be **intrinsic WFCAM Camera 3 coma** (`Z8=+1450` in header), shared identically by the NE reference star ($0.75\%$ vs $0.73\%$ of peak at PA $\approx 334^\circ$–$356^\circ$).
   - **Conservative UKIRT K-band Contrast Limits (Mawet et al. 2014 small-sample $5\sigma$-eq., $\mathrm{FPF}=2.87\times10^{-7}$, 90% end-to-end injection-recovery):** **Untested inside $r < 1.00''$ ($< 79.4\,\mathrm{AU}$)**; $\Delta K = 1.82\,\mathrm{mag}$ at $1.20''$, $3.22\,\mathrm{mag}$ at $1.50''$, $4.32\,\mathrm{mag}$ at $2.00''$, $6.06\,\mathrm{mag}$ at $3.00''$, $6.60\,\mathrm{mag}$ at $5.00''$, and a sky-limited plateau of $\Delta K = 6.70\text{--}6.75\,\mathrm{mag}$ ($K \approx 18.0$) from $6.0''$ to $15.0''$. A validated TRICERATOPS-format CSV is provided in [`outputs/EPIC211904757_UKIRT_K_triceratops_conservative.csv`](outputs/EPIC211904757_UKIRT_K_triceratops_conservative.csv).
3. **Independent Archival High-Resolution Static Optical Imaging (CFHT MegaPrime $2\times5.1\,\mathrm{s}$ $i$-band, 2007-11-10):**
   - Two consecutive unsaturated $5.1\,\mathrm{s}$ CFHT MegaPrime $i.\mathrm{MP9702}$ exposures (`955441p`, `955442p`; $0.1862''\,\mathrm{pix}^{-1}$) achieve **$0.455''$–$0.511''$ Moffat FWHM** ($0.52''$ adopted conservatively). An unclipped bright unsaturated reference star ($52.9''$ away on the same CCD) matches the target PSF to $0.001''$ ($0.455''$ vs $0.456''$, $e=0.316$ vs $0.319$, $\theta=9.2^\circ$ vs $9.3^\circ$), enabling empirical PSF subtraction to **$0.62\%$–$1.07\%$ core RMS**.
   - **Zero companions detected in $0.60''$–$15.0''$** (max ring $\mathrm{SNR} = 1.43\text{--}4.34$, all below Mawet $5\sigma$-eq.). End-to-end 90% injection-recovery reaches $\Delta i = 3.53\,\mathrm{mag}$ at $0.60''$ ($48\,\mathrm{AU}$, empirical $5\sigma$), $\Delta i = 6.15\,\mathrm{mag}$ at $1.20''$ ($95\,\mathrm{AU}$, strict Mawet $5\sigma$-eq.), $\Delta i = 7.70\,\mathrm{mag}$ at $2.00''$ ($159\,\mathrm{AU}$, deeper than the $\Delta K_p = 7.50\,\mathrm{mag}$ 100%-eclipse limit for a 1000 ppm BEB), and $\Delta i = 8.20\text{--}8.53\,\mathrm{mag}$ ($i \approx 22.7\text{--}23.0$) at $5''$–$15''$.
4. **High-Proper-Motion Background-Star Clearance at the Exact 2015–2018 Sky Position:**
   - **1954.97 POSS-I Red & Blue plates:** Target moved **$6.36''$** SE since 1954-12-21, leaving the 2016.06 sky coordinate in blank sky ($\mathrm{SNR} = -0.74$ Red, $+0.72$ Blue vs opposite-PA wing reference; ruling out stationary background stars brighter than $R \approx 19.0\text{--}19.5$, $B \approx 20.5\text{--}21.0$ directly behind the star).
   - **2007.86 CFHT MegaPrime $i$-band:** Target moved **$0.79''$–$1.08''$** SE between 2007.86 and K2 C5–C18 (2015.4–2018.2). Empirical PSF subtraction reveals blank sky directly at the future K2/UKIRT/Gaia sky coordinates ($\mathrm{SNR} = +0.73$ to $+2.01$), ruling out stationary background stars directly behind the target down to $\Delta i \approx 5.3\text{--}6.6\,\mathrm{mag}$ ($i \approx 19.8\text{--}21.1$, Mawet $5\sigma$-eq.) and $\Delta i \approx 6.7\text{--}7.6\,\mathrm{mag}$ ($i \approx 21.2\text{--}22.1$, Mawet $3\sigma$-eq.).
5. **Gaia DR2/DR3/DR4 Catalog Metadata:** Clean single-star 5-parameter solution in DR3 ($\mathrm{RUWE}=1.034$, $\mathrm{AEN}=0.0$, $\mathrm{IPD\_fmp}=0$, $\mathrm{IPD\_harm}=0.0084$, $C^*=-0.016$, $\mathrm{NSS}=0$) and DR4 ($\mathrm{RUWE}=0.981$, $\mathrm{AEN}=0.0$, $\mathrm{GOF}=-0.52$, $\mathrm{IPD\_fmp}=0$, `blended=0`, zero rows in DR4 NSS and `gaia_source_environment`). DR4's `ipd_gof_harmonic_amplitude = 0.1201` sits at the **44.4th percentile** of local field stars within $100''$ (median $0.1295$, reflecting ecliptic scan-angle distribution at $\beta = +0.45^\circ$). DR3-to-DR4 proper motion agrees within $0.39\sigma$ ($\mu_{\alpha*}$) and $0.72\sigma$ ($\mu_\delta$). Nearest Gaia neighbor is an unrelated background star at **$16.09''$ SE** ($G = 17.82$, $\varpi = 0.46\,\mathrm{mas}$); zero comoving companions exist within $100''$ ($7940\,\mathrm{AU}$).
6. **Untested Inner Regime (Explicitly Unextrapolated):**
   - **Inside $r < 1.00''$ ($< 79.4\,\mathrm{AU}$)** in UKIRT K-band and **inside $r < 0.60''$ ($< 47.7\,\mathrm{AU}$)** in all archival direct imaging, **bound (comoving) companions remain untested by direct imaging**. While Gaia DR3/DR4 RUWE/IPD disfavors bright resolved pairs beyond $\sim 0.4''$–$0.7''$ and strong astrometric binaries on $\sim 0.5$–$10\,\mathrm{yr}$ orbits, faint bound M-dwarf/brown-dwarf companions or long-period ($P \sim 20\text{--}500\,\mathrm{yr}$, $5\text{--}48\,\mathrm{AU}$) / tight ($< 0.1\,\mathrm{AU}$) bound companions inside $0.60''$ are **not ruled out** and require future speckle/AO follow-up.

---

## 1. Archival Static Imaging Inventory

All archival queries targeted `(130.146463, +18.796941)` (J2000) / `(130.146711, +18.796492)` (2017.5) and excluded K2, Kepler, TESS, light curves, pixel series, spectra, and RVs (reproducible scripts: [`scripts/query_archives.py`](scripts/query_archives.py), [`scripts/query_archives_part2.py`](scripts/query_archives_part2.py), [`scripts/query_archives_part3.py`](scripts/query_archives_part3.py); outputs in [`outputs/archive_search.json`](outputs/archive_search.json), [`outputs/archive_search_part2.json`](outputs/archive_search_part2.json), [`outputs/archive_search_part3.json`](outputs/archive_search_part3.json)).

| Archive / Survey | Facility / Instrument | Status / Result | Static Direct Imaging Utility |
| :--- | :--- | :--- | :--- |
| **ExoFOP** (`files.csv`) | **UKIRT / WFCAM** ($K$-band) | **1 cutout** (`211904757I-kc20160122.fits` + `.png`, 2016-01-22) | **Priority NIR dataset** ($0.2017''/\mathrm{pix}$, $\mathrm{FWHM}=0.86''\text{--}0.92''$, unsaturated) |
| **MAST CAOM** | HST, JWST | **0 static images** (only SDSS, PS1, GALEX static images; K2/TESS/HLSP excluded) | Confirms no HST/JWST direct imaging |
| **Keck KOA** (TAP) | NIRC2, NIRC, OSIRIS, LRIS, MOSFIRE, DEIMOS, HIRES, KCWI, guider | **0 rows** across all 9 instrument tables (HTTP 200) | Confirms no Keck AO/imaging |
| **ESO ObsCore** (TAP) | VLT (SPHERE, NaCo, HAWK-I, etc.) | **0 image rows** | Confirms no ESO imaging |
| **Gemini GOA / CADC** | NIRI, GSAOI, 'Alopeke, DSSI, GMOS | Direct GOA API: HTTP 403 (anti-bot login wall); CADC Gemini mirror: **0 on-target images** *(only unrelated `GJ316.1` IGRINS-2 23.6' S)* | No public Gemini AO/speckle identified via CADC mirror |
| **CADC (CFHT)** | **CFHT / MegaPrime** ($u,g,r,i,\mathrm{CaHK}$) & CFH12K | **Calibrated `cal2` & MegaPipe `cal3` images**, incl. $2\times5.1\,\mathrm{s}$ $i.\mathrm{MP9702}$ (`955441p`, `955442p`, 2007-11-10) | **Best archival optical resolution** ($0.1862''/\mathrm{pix}$, $\mathrm{FWHM}=0.46''\text{--}0.51''$, unsaturated) |
| **CADC (Subaru)** | Subaru / Suprime-Cam ($W\text{-}J\text{-}VR$) & HSC ($g,r$) | `SUPA0052855p` ($10\,\mathrm{s}$, 2007-03-23) unsaturated; deeper $45\text{--}300\,\mathrm{s}$ frames & HSC `cal1` raw | `SUPA0052855p` has $\mathrm{FWHM}=1.21''\text{--}1.28''$ (worse seeing than UKIRT/CFHT; confirms no companions) |
| **Pan-STARRS1** | PS1 / GPC1 ($g,r,i,z,y$) | 5 stack bands + PS1 DR2 catalog (`~2011–2013`) | $0.25''/\mathrm{pix}$, $\mathrm{FWHM}=0.87''\text{--}1.29''$; confirms empty field inside $16''$ |
| **DESI Legacy DR10** | DECam / BASS / MzLS ($g,r,i,z$) | 4 stack bands (`~2014–2021`) | Deep outer check ($r,i\sim23\text{--}25$); catalogs 4 ultra-faint galaxies at $10''$–$16''$ ($\Delta r > 8.1\,\mathrm{mag}$) |
| **SDSS** | SDSS 2.5m ($u,g,r,i,z$) | Epoch 2004.95 | $0.396''/\mathrm{pix}$, $\mathrm{FWHM}=0.94''\text{--}1.05''$; intermediate PM epoch ($1.16''$ shift) |
| **2MASS** | 2MASS ($J,H,K_s$) | Epoch ~1998.8 | $1.0''/\mathrm{pix}$ (target near strip edge in K cutout); photometric reference |
| **DSS1 / DSS2** | **POSS-I (1954.97)** & **POSS-II (1990.0 / 1996.8)** | Red/Blue/IR plates | **Critical high-PM background check** ($6.36''$ PM shift from 1954.97 to 2016.06) |
| **VizieR (CfA)** | WDS, UKIDSS LAS9, El-Badry+2021, Ziegler+2020/21, Howell+2021, Furlan+2017, Dressing+2019, Matson+2018, Kraus+2016, Gaia DR3 NSS | **0 rows** in WDS, UKIDSS LAS9, El-Badry+2021, and all queried AO/speckle/NSS catalogs; 3 USNO-B1 rows | Confirms no prior published AO/speckle/WDS companion or wide-binary entry |

---

## 2. Priority Dataset: ExoFOP UKIRT WFCAM K-Band (`211904757I-kc20160122.fits`)

### 2.1 Observation Metadata & Forensic Geometry Audit

From the FITS headers (`HDU 0` and `HDU 1`, downloaded via ExoFOP `fid=695699` and `fid=696797`, SHA-256 recorded in [`data/exofop_ukirt/download_meta.json`](data/exofop_ukirt/download_meta.json)):
- **Telescope / Instrument / Project:** UKIRT 3.8m / WFCAM Camera 3 (`RSC Hawaii 2`), Project `U/15B/NA04` (K2 Campaign 5 UKIRT follow-up survey, uploader `colon`), Filter `K`.
- **Observation Time:** `DATE-OBS = 2016-01-22T10:52:54.7 UT` (`MJD = 57409.4534`, epoch `2016.0587`), airmass `1.000`, `EXP_TIME = 5.0 s`, `NJITTER = 2`, `NUSTEP = 4` ($2\times2$ microstepping interleaved by CASU `cir_imcombine` from `w20160122_02084_sf.fit[3]` and `w20160122_02088_sf.fit[3]`).
- **WCS & PNG Bug Discovery:** Evaluating the FITS header WCS (`CTYPE='RA---ZPN'`, `CRVAL=(129.93279, 18.48330)`, `CRPIX=(6013.067, -1923.061)`, `PV2_3=-60`) places the brightest star `(x=231.43, y=228.79)` at `(130.06038, +18.80579)`—**$296.05''$ ($4.93'$) away from EPIC 211904757**—and the ExoFOP PNG overlay (`211904757I-kc20160122.png`, $450\times450$ RGB, no embedded PNG text chunks) displays these same erroneous grid labels (`8h40m14.5s, +18d48m20s`).
- **Target Identity & Local Plate Solution:** Matching the three bright sources in the $450\times450$ cutout against Gaia DR4 propagated to epoch 2016.059 unambiguously proves the pixels show EPIC 211904757 (whereas the WCS-indicated position `(130.0604, +18.8058)` has no matching asterism in Gaia):
  - **Target:** `(x=231.43, y=228.79)` $\leftrightarrow$ EPIC 211904757 (`660995883467817472`, $K_s = 11.249$).
  - **NE Reference Star:** `(x=85.51, y=443.16)` $\leftrightarrow$ Gaia `660995917827555584` ($52.40''$, $\mathrm{PA}=55.8^\circ$, $K_s = 13.063$, $\Delta K_{\rm 2MASS} = +1.814 \pm 0.035$). Note: sits $6.8\,\mathrm{pix}$ ($1.37''$) from the `y=449` cutout edge.
  - **SE Field Star:** `(x=305.41, y=260.72)` $\leftrightarrow$ Gaia `660995879171405952` ($16.23''$, $\mathrm{PA}=156.9^\circ$, $K_s = 15.902 \pm 0.310$, $\Delta K_{\rm UKIRT} = +4.32$).
  - Solving the exact affine Jacobian from these 3 Gaia DR4 stars gives local pixel scales $s_x = 0.20184''\,\mathrm{pix}^{-1}$, $s_y = 0.20152''\,\mathrm{pix}^{-1}$ (geometric mean **$0.20168''\,\mathrm{pix}^{-1}$**, $+0.56\%$ larger than the header's linear CD scale $0.20055''\,\mathrm{pix}^{-1}$ due to ZPN `PV2_3=-60` radial distortion at $0.37^\circ$ off-axis; note `PIXLSIZE=0.4000` in the header refers to the *un-microstepped* detector pixel, not the interleaved cutout!). The cutout spans **$90.76'' \times 90.76''$** (not the generic $2'\times2'$ ExoFOP description), oriented with **North along $-X$** and **East along $+Y$**.

### 2.2 Linearity, Photometric Calibration, and PSF Characterization

Detailed measurements from [`scripts/analyze_psf_and_geometry.py`](scripts/analyze_psf_and_geometry.py) ([`outputs/psf_and_geometry.json`](outputs/psf_and_geometry.json)):

| Source | Peak (raw / sky-sub ADU) | Gauss FWHM | Moffat FWHM ($\beta$) | Ellipticity ($e$, $\theta_{\rm img}$) | $r_3/r_8$ Conc. | Measured $\Delta K$ vs 2MASS |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **EPIC 211904757 (Target)** | $24{,}691.5$ / $21{,}371.6$ | $0.915''$ | $0.857''$ ($4.66$) | $0.078$ ($65.2^\circ$) | $0.6344$ | ZP $=23.954$ vs hdr `23.952` |
| **NE Star (`660995917827555584`)** | $7{,}301.6$ / $3{,}859.4$ | $0.878''$ | $0.849''$ ($5.59$) | $0.070$ ($64.4^\circ$) | — *(edge)* | $+1.876$ vs $+1.814 \pm 0.035$ |
| **SE Star (`660995879171405952`)** | $3{,}686.1$ / $396.7$ | $0.934''$ | $0.880''$ ($4.89$) | $0.108$ | $0.6215$ | $+4.329$ vs $+4.653 \pm 0.310$ |

- **No Saturation or Non-Linearity:** The target's peak ($24.7\,\mathrm{kADU}$) is well below WFCAM Hawaii-2 saturation ($\gtrsim 40\text{--}65\,\mathrm{kADU}$), its zero point matches the CASU header `MAGZPT` to **$0.002\,\mathrm{mag}$**, its flux ratio to the NE star agrees with 2MASS within the expected MKO $K$–2MASS $K_s$ color term ($\sim 0.04\text{--}0.06\,\mathrm{mag}$ for an M3V vs G0V star), and its PSF FWHM, ellipticity, PA, and concentration index match the fainter unsaturated field stars identically.
- **Adopted Resolution Element:** We adopt a conservative $\mathrm{FWHM} = 0.880''$ ($4.36\,\mathrm{pix}$, intermediate between Moffat $0.857''$ and Gaussian $0.915''$, and $10\%$ wider than the chip-wide header `SEEING = 0.800''`).
- **Residual Inspection & WFCAM Coma Verification:**
  - Full-frame $5\sigma$ source detection finds **zero sources closer than the $16.23''$ SE field star** (fainter field sources at $36.8''$–$46.1''$ are detected down to $K \approx 18.1\text{--}18.5$, $\Delta K \approx 6.8\text{--}7.25$).
  - Empirical NE-star PSF core subtraction ($r \le 1.0''$, where NE star is unclipped) leaves a fractional RMS of **$2.10\%$** (max pixel residual $6.23\%$ of peak).
  - Circular azimuthal-median subtraction produces a $6.1\text{--}6.4\sigma$ NNW excess at $1.2''\text{--}2.0''$. Harmonic analysis ($m=1$ dipole at $r=0.6''\text{--}1.2''$) proves this is **intrinsic WFCAM Camera 3 coma** (`Z8 = +1450` in primary header): Target and NE reference star exhibit the *identical* fractional dipole amplitude (**$0.75\%$ vs $0.73\%$ of peak**) at the *same* NNW sky PA ($355.7^\circ$ vs $334.3^\circ$). Fitting a 2D elliptical Moffat reduces the ring max SNR at $1.0''\text{--}2.5''$ to **$1.38\text{--}2.49$**.

![UKIRT WFCAM K-band PSF and Residual Diagnostics](figures/ukirt_psf_and_residuals.png)

### 2.3 UKIRT Artificial Companion Injection/Recovery & Small-Sample Contrast Limits

Following Mawet et al. (2014, ApJ, 792, 97), we measure photometry in **$N_{\rm res}(r) = \lfloor 2\pi r / \mathrm{FWHM} \rfloor$ non-overlapping FWHM-diameter apertures** (averaged over 4 azimuthal ring phases to stabilize small-$N$ variance, masking the $16.2''$ SE star) to account for both correlated pixels and the Student-$t$ small-sample penalty:
$$\tau(N_{\rm res}, \mathrm{FPF}) = t_{1-\mathrm{FPF},\, \nu = N_{\rm res}-2}\sqrt{1 + \frac{1}{N_{\rm res}-1}}.$$
We then perform **end-to-end artificial companion injection and recovery** across 16 position angles per separation using a flux-normalized empirical target PSF stamp, re-running azimuthal-median subtraction on every injected image to faithfully capture self-subtraction throughput $T(r)$ ([`scripts/contrast_and_injection_recovery.py`](scripts/contrast_and_injection_recovery.py), [`scripts/build_outputs_and_figures.py`](scripts/build_outputs_and_figures.py)).

| Sep ($''$) | Sep (AU) | $N_{\rm res}$ | $\tau_{\rm M3\sigma}$ | $\tau_{\rm M5\sigma}$ | Throughput $T(r)$ | Naive Gauss $5\sigma$ | 90% Inj/Rec Emp. $5\sigma$ | 90% Inj/Rec Mawet $3\sigma$-eq | 90% Inj/Rec Mawet $5\sigma$-eq | **Conservative TRICERATOPS $\Delta K$** |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.60''$ | $47.7$ | $4$ | $22.18$ | $1525$ | $0.30$ | $2.72$ | *untested* | *untested* | *untested* | *untested* |
| $0.80''$ | $63.5$ | $5$ | $10.31$ | $175.2$ | $0.58$ | $2.77$ | *untested* | *untested* | *untested* | *untested* |
| $1.00''$ | $79.4$ | $7$ | $5.95$ | $34.40$ | $0.82$ | $3.22$ | $2.53$ | *<90%* | $1.02^*$ | **$0.00$** *(inner anchor)* |
| $1.20''$ | $95.3$ | $8$ | $5.24$ | $23.54$ | $0.92$ | $3.71$ | $3.05$ | $2.95$ | $1.83^*$ | **$1.82$** |
| $1.50''$ | $119.1$ | $10$ | $4.51$ | $15.02$ | $0.95$ | $4.59$ | $4.08$ | $4.20$ | $3.23^*$ | **$3.22$** |
| $2.00''$ | $158.9$ | $14$ | $3.91$ | $9.93$ | $0.96$ | $5.63$ | $5.28$ | $5.52$ | $4.33$ | **$4.32$** |
| $2.50''$ | $198.6$ | $17$ | $3.70$ | $8.52$ | $0.99$ | $6.17$ | $5.78$ | $6.05$ | $4.95$ | **$4.95$** |
| $3.00''$ | $238.3$ | $21$ | $3.53$ | $7.53$ | $1.00$ | $6.80$ | $6.45$ | $6.88$ | $6.07$ | **$6.06$** |
| $4.00''$ | $317.7$ | $28$ | $3.38$ | $6.69$ | $0.98$ | $7.07$ | $6.78$ | $7.04$ | $6.38$ | **$6.38$** |
| $5.00''$ | $397.1$ | $35$ | $3.29$ | $6.27$ | $1.02$ | $7.21$ | $6.85$ | $7.13$ | $6.60$ | **$6.60$** |
| $6.00''$ | $476.6$ | $42$ | $3.24$ | $6.01$ | $0.99$ | $7.10$ | $6.81$ | $7.27$ | $6.70$ | **$6.70$** |
| $8.00''$ | $635.4$ | $57$ | $3.17$ | $5.71$ | $0.95$ | $7.14$ | $6.81$ | $7.20$ | $6.70$ | *(plateau)* |
| $10.00''$ | $794.3$ | $71$ | $3.13$ | $5.55$ | $1.01$ | $7.21$ | $6.85$ | $7.33$ | $6.83$ | *(plateau)* |
| $15.00''$ | $1191.4$ | $104$ | $3.09$ | $5.36$ | $0.96$ | $7.14$ | $6.69$ | $7.19$ | $6.69$ | **$6.75$** *(outer ceiling)* |

*\*At $1.0''$–$1.5''$, unmasked self-referenced leave-one-out rings suffer PSF-wing spillover from bright injected companions into the immediately adjacent apertures; values marked `*` use the uninjected-ring Mawet noise baseline with full azimuthal-median self-subtraction, matching analytical throughput-corrected Mawet $5\sigma$ ($0.91$, $1.93$, $3.34\,\mathrm{mag}$) to $\le 0.11\,\mathrm{mag}$.*

**TRICERATOPS Format Export & Verification:** The conservative K-band contrast curve is saved to [`outputs/EPIC211904757_UKIRT_K_triceratops_conservative.csv`](outputs/EPIC211904757_UKIRT_K_triceratops_conservative.csv) (`sep_arcsec,delta_K`, verified directly against TRICERATOPS's `np.loadtxt(..., delimiter=',')` and `np.interp(delta_mags, contrasts, separations)` interpolation). Anchoring `(1.00, 0.00)` guarantees TRICERATOPS **never extrapolates inside $1.00''$** ($79.4\,\mathrm{AU}$), and capping `(15.00, 6.75)` guarantees companions fainter than $\Delta K = 6.75$ ($K > 18.0$) clamp conservatively to $15.0''$ rather than being falsely excluded at smaller radii.

---

## 3. Independent High-Resolution Static Optical Imaging: CFHT MegaPrime $2\times5.1\,\mathrm{s}$ $i$-Band (2007.86)

CADC archival queries identified two consecutive unsaturated $5.1\,\mathrm{s}$ CFHT 3.6m MegaPrime $i.\mathrm{MP9702}$ exposures (`955441p`, `955442p`, MJD `54414.55` = `2007.86`, $0.1862''\,\mathrm{pix}^{-1}$, CCD03, `SATURATE=66467 ADU`). Target peaks are $35{,}452$ and $26{,}608\,\mathrm{ADU}$ (unsaturated), and the bright NE field star (`660995917827555584`, $52.9''$ away, $26{,}217$ / $17{,}984\,\mathrm{ADU}$) lies $35\,\mathrm{pix}$ ($6.5''$) inside the cutout edge and reproduces the target's optical/guiding PSF to **$0.001''$** (`955441`: target Moffat $0.455''$, $e=0.316$, $\theta=9.2^\circ$ vs NE star $0.456''$, $e=0.319$, $\theta=9.3^\circ$).

Subtracting the sub-pixel-shifted, scaled empirical NE star from each exposure and cosmic-ray-clipping the pair yields **$0.62\%$** (`955441`) and **$1.07\%$** (`955442`) core RMS residuals and **zero companion detections from $0.60''$ to $15.0''$** (max ring SNR $= 1.43\text{--}4.34$). Adopting a conservative $\mathrm{FWHM} = 0.52''$:
- **Untested inner region:** **$r < 0.60''$ ($< 47.7\,\mathrm{AU}$)** fails 90% injection-recovery even at $\Delta i = 0$.
- **90% end-to-end injection-recovery contrast ($\Delta i$):**
  - $0.60''$ ($48\,\mathrm{AU}$, $N_{\rm res}=7$): $3.53\,\mathrm{mag}$ (emp. $5\sigma$), $3.33\,\mathrm{mag}$ (Mawet $3\sigma$-eq.)
  - $0.80''$ ($64\,\mathrm{AU}$, $N_{\rm res}=9$): $4.35\,\mathrm{mag}$ (emp. $5\sigma$), $4.38\,\mathrm{mag}$ (Mawet $3\sigma$-eq.)
  - $1.00''$ ($79\,\mathrm{AU}$, $N_{\rm res}=12$): $6.15\,\mathrm{mag}$ (emp. $5\sigma$), $6.38\,\mathrm{mag}$ (Mawet $3\sigma$-eq.)
  - $1.20''$ ($95\,\mathrm{AU}$, $N_{\rm res}=14$): **$6.15\,\mathrm{mag}$ (strict Mawet $5\sigma$-eq.)**, $7.13\,\mathrm{mag}$ (emp. $5\sigma$)
  - $1.50''$ ($119\,\mathrm{AU}$, $N_{\rm res}=18$): **$6.65\,\mathrm{mag}$ (Mawet $5\sigma$-eq.)**
  - $2.00''$ ($159\,\mathrm{AU}$, $N_{\rm res}=24$): **$7.70\,\mathrm{mag}$ (Mawet $5\sigma$-eq.)** *(already deeper than the $\Delta K_p = 7.50\,\mathrm{mag}$ 100%-eclipse 1000 ppm BEB threshold!)*
  - $5.0''\text{--}15.0''$ ($397\text{--}1191\,\mathrm{AU}$): **$8.20\text{--}8.53\,\mathrm{mag}$ (Mawet $5\sigma$-eq.)**, i.e., $i \approx 22.7\text{--}23.0$.

![CFHT MegaPrime Empirical PSF Subtraction](figures/cfht_psf_and_residuals.png)

![Master Archival Static Direct-Imaging Contrast Curves](figures/contrast_curves_comparison.png)

---

## 4. High-Proper-Motion Historical Plates & Deep Optical Survey Checks

Because EPIC 211904757 moves at $104.10\,\mathrm{mas\,yr^{-1}}$ ($\mathrm{PA} = 152.37^\circ$), archival epochs directly expose the exact 2015–2018 sky coordinates behind the star ([`scripts/analyze_gaia_and_pm_plates.py`](scripts/analyze_gaia_and_pm_plates.py), [`outputs/historical_plates_check.json`](outputs/historical_plates_check.json), [`outputs/residual_diagnostics.json`](outputs/residual_diagnostics.json)):

| Epoch & Dataset | PM Shift to 2016.06 | Signal at Exact 2016/2018 Sky Position | Stationary Background Star Constraint Directly Behind Target |
| :--- | :---: | :--- | :--- |
| **1954.97 POSS-I Red** (`085J`) | **$6.36''$** | $\mathrm{SNR} = -0.74$ vs opposite-PA wing *(16.2" star $R_1=17.28$ at $52\sigma$)* | Rules out stationary background stars brighter than $R \approx 19.0\text{--}19.5$ |
| **1954.97 POSS-I Blue** (`A34M`) | **$6.37''$** | $\mathrm{SNR} = +0.72$ vs opposite-PA wing *(16.2" star $B_1=18.92$ at $105\sigma$)* | Rules out stationary background stars brighter than $B \approx 20.5\text{--}21.0$ |
| **1990.0 / 1996.8 POSS-II Red/IR** | $2.71''$ / $2.00''$ | Inside saturated $\sim 5''$ plate PSF core | Visually consistent with single moving star (not deep at $<3''$) |
| **2007.86 CFHT MegaPrime $i$** | **$0.79''\text{--}1.08''$** *(to 2015.4–2018.2)* | $\mathrm{SNR} = +0.73$ to $+2.01$ in empirical PSF-sub residual | Rules out stationary background stars directly at 2015.4–2018.2 K2 sky positions down to **$\Delta i = 5.3\text{--}6.6\,\mathrm{mag}$ ($i \approx 19.8\text{--}21.1$, Mawet $5\sigma$-eq.)** and **$\Delta i = 6.7\text{--}7.6\,\mathrm{mag}$ ($i \approx 21.2\text{--}22.1$, Mawet $3\sigma$-eq.)** |

![Multi-Epoch High-Proper-Motion Static Imaging 1955–2017](figures/multi_epoch_pm_plates.png)

**Deep DESI Legacy DR10 & PS1 Outer-Field Audit ($2''$–$17''$):** No stellar source exists within $16.0''$ in PS1 DR2, Legacy DR10, or CFHT MegaPipe. Legacy DR10 aperture photometry confirms only four ultra-faint extended/background sources between $10''$ and $16''$ (`10.15'' SE`: $r=25.16$, $\Delta r=10.11$; `11.82'' NNW`: $r=23.52$, $\Delta r=8.46$, `REX`; `11.99'' NNW`: $r=23.23$, $\Delta r=8.18$, `EXP`; `15.96'' NNE`: $r=23.57$, $\Delta r=8.51$)—all $> 8.1\,\mathrm{mag}$ fainter than EPIC 211904757 and therefore physically incapable of producing a $1000\,\mathrm{ppm}$ transit even at $100\%$ eclipse depth ($\Delta m_{\max} = 7.50\,\mathrm{mag}$). The nearest star is Gaia `660995879171405952` at $16.09''$ (2017.5) / $16.23''$ (2016.06), $G=17.82$, $r=17.78$ ($\Delta r = 2.73$), $i=17.53$ ($\Delta i = 3.04$), $K_{\rm UKIRT} \approx 15.57$ ($\Delta K = 4.32$).

---

## 5. Gaia DR2 / DR3 / DR4 Catalog Metadata Assessment

Strictly using published catalog summary columns (no epoch astrometry/photometry; [`outputs/gaia_metadata_analysis.json`](outputs/gaia_metadata_analysis.json)):

| Metric | Gaia DR2 (2015.5) | Gaia DR3 (2016.0) | Gaia DR4 (2017.5) | Interpretation |
| :--- | :---: | :---: | :---: | :--- |
| `ruwe` | — | `1.0338` | `0.9810` | Clean single-star PSF/astrometric fit ($< 1.4$ threshold) |
| `astrometric_gof_al` / `chi2_al` (`N_good`) | $+5.42$ / $376.1$ ($243$) | $+0.815$ / $286.2$ ($279$) | $-0.520$ / $410.4$ ($412$) | Reduced $\chi^2 \approx 1.00$ across 412 DR4 AL observations |
| `astrometric_excess_noise` (mas) | $0.176$ ($\mathrm{sig}=5.0$) | `0.0` ($\mathrm{sig}=0.0$) | `0.0` | Zero astrometric excess noise in DR3 & DR4 |
| `ipd_frac_multi_peak` / `ipd_frac_odd_win` | — | `0` / `0` | `0` / `0` | Zero resolved double-peaked transits |
| `ipd_gof_harmonic_amplitude` | — | `0.0084` | `0.1201` *(44.4th pct of field)* | Normal for local ecliptic field (18 neighbors within $100''$: median `0.1295`, IQR `0.077–0.211`) |
| `duplicated_source` / `blended` | `true` *(DR2 split)* | `false` | `blended = 0` | Cleanly resolved single source in DR3 & DR4 |
| `non_single_star` / NSS & Env. tables | — | `0` (`0` NSS rows) | `0` NSS rows; `0` `gaia_source_environment` rows | No Gaia NSS orbital/acceleration/eclipsing flag |
| `phot_bp_rp_excess_factor` ($C^*$) | $1.424$ | $1.403$ ($C^* = -0.016$) | — | Consistent with unblended $G_{\rm BP}-G_{\rm RP}=2.39$ M3V star (Riello et al. 2021) |
| Proper Motion ($\mu_{\alpha*}, \mu_\delta$) | $+48.07, -92.22$ | $+48.267, -92.249$ | $+48.278, -92.232$ | DR3–DR4 agreement: $+0.39\sigma$ in $\mu_{\alpha*}$, $+0.72\sigma$ in $\mu_\delta$ (no PM anomaly) |

*(Note: DR2's `duplicated_source=true` and small excess noise disappeared completely in DR3 and DR4 once Gaia's high-PM cross-match and calibration improved.)*

---

## 6. Statistical Caveats, Bandpass Effects, and Untested Parameter Space

1. **Small-Sample Penalty & Correlated Noise:** At $r = 1.0''\text{--}1.5''$ in UKIRT ($N_{\rm res}=7\text{--}10$), naive Gaussian $5\sigma$ limits overestimate sensitivity by **$1.3\text{--}2.2\,\mathrm{mag}$** compared to Mawet et al. (2014) small-sample Student-$t$ limits plus azimuthal-median self-subtraction. Using non-overlapping FWHM apertures and end-to-end injection/recovery prevents this optimistic bias.
2. **K-band vs. K2 Optical Bandpass Color Term:** EPIC 211904757 is a red M3V dwarf ($K_p - K_s \approx 2.81\,\mathrm{mag}$, $r - K_s = 3.80\,\mathrm{mag}$).
   - A **bluer background eclipsing binary** (e.g., G/K star with $K_p - K \approx 1.3\text{--}1.8$) is **$1.0\text{--}1.5\,\mathrm{mag}$ fainter in $K$ than in $K_p$** relative to EPIC 211904757: thus a UKIRT $\Delta K = 6.7\,\mathrm{mag}$ limit only corresponds to $\Delta K_p \approx 5.2\text{--}5.7\,\mathrm{mag}$ for solar-type background stars! This is why the archival **CFHT MegaPrime $i$-band** ($\Delta i = 7.7\text{--}8.5\,\mathrm{mag}$ at $2''\text{--}15''$, and $\Delta i = 5.3\text{--}7.6\,\mathrm{mag}$ directly at the future K2 sky position) and **1954.97 POSS-I** optical constraints are essential complements to UKIRT $K$-band.
   - Conversely, for **bound cooler M-dwarf / substellar companions**, $K$-band has smaller contrast than optical $i/K_p$, making UKIRT $K$-band relatively more sensitive to low-mass bound companions at $r \ge 1.2''$.
3. **Single-Epoch / Seeing-Limited Limitations:** Both UKIRT (1 night, 2 jitter positions) and CFHT (2 consecutive $5.1\,\mathrm{s}$ exposures) are single-epoch seeing-limited datasets; PSF wings and optical aberrations (WFCAM coma, MegaPrime edge ellipticity) limit close-in sensitivity.
4. **Explicitly Untested Inner Angles (No Extrapolation):**
   - **UKIRT WFCAM $K$-band:** **$r < 1.00''$ ($< 79.4\,\mathrm{AU}$)** is **untested**.
   - **All archival static direct imaging combined (including CFHT MegaPrime $0.52''$ $i$-band):** **$r < 0.60''$ ($< 47.7\,\mathrm{AU}$)** is **untested**.
   - **Gaia DR3/DR4** leaves faint bound companions ($\Delta G \gtrsim 3\text{--}5\,\mathrm{mag}$), intermediate-separation bound companions ($r \sim 0.06''\text{--}0.60''$, $\sim 5\text{--}48\,\mathrm{AU}$, where orbital periods $20\text{--}500\,\mathrm{yr}$ produce small curvature over Gaia's baseline), and very tight ($< 0.1\,\mathrm{AU}$) companions unconstrained. Closing the $0.03''\text{--}0.60''$ ($2\text{--}48\,\mathrm{AU}$) bound-companion space requires dedicated speckle (e.g., Gemini/'Alopeke, WIYN/NESSI, SOAR) or AO (e.g., Keck/NIRC2, Palomar/PHARO) direct imaging.

---

## 7. Reproducible Scripts & Evidence Package

All files reside solely within `./image211` (total disk footprint $\approx 13\,\mathrm{MB}$):
- **Scripts:**
  - `scripts/fetch_exofop_ukirt.py` — downloads ExoFOP UKIRT FITS (`fid=695699`) & PNG (`fid=696797`) with SHA-256 verification.
  - `scripts/query_archives.py`, `scripts/query_archives_part2.py`, `scripts/query_archives_part3.py` — archival queries across MAST, CADC, KOA, ESO, Gemini, VizieR, Gaia DR2/DR3/DR4 TAP, PS1, Legacy DR10, 2MASS, DSS.
  - `scripts/fetch_static_cutouts.py`, `scripts/fetch_cadc_cutouts.py` — fetches lightweight multi-epoch static FITS cutouts (DSS1/DSS2, PS1, Legacy DR10, SDSS, 2MASS, CFHT MegaPrime/CFH12K, Subaru Suprime-Cam).
  - `scripts/inspect_all_imaging.py`, `scripts/analyze_gaia_and_pm_plates.py`, `scripts/analyze_psf_and_geometry.py` — geometry, WCS forensic audit, linearity, PSF fitting, Gaia field comparison, historical PM plate check.
  - `scripts/contrast_and_injection_recovery.py`, `scripts/verify_residuals_and_plots.py`, `scripts/build_outputs_and_figures.py` — PSF subtraction, coma check, Mawet+2014 contrast curves, 16-PA artificial companion injection/recovery, TRICERATOPS CSV export, and figure generation.
- **Key Outputs:**
  - `outputs/EPIC211904757_UKIRT_K_triceratops_conservative.csv` — verified TRICERATOPS-format conservative K-band contrast curve.
  - `outputs/contrast_curves_full_table.csv` — full UKIRT $K$ and CFHT $i$ multi-method contrast table.
  - `outputs/archive_search*.json`, `outputs/gaia_metadata_analysis.json`, `outputs/psf_and_geometry.json`, `outputs/contrast_analysis.json`, `outputs/residual_diagnostics.json`, `outputs/historical_plates_check.json`.
- **Diagnostic Figures:**
  - `figures/ukirt_psf_and_residuals.png`
  - `figures/cfht_psf_and_residuals.png`
  - `figures/contrast_curves_comparison.png`
  - `figures/multi_epoch_pm_plates.png`

---

## 8. Sources & Citations

- **ExoFOP-TESS / ExoFOP-K2** (NASA Exoplanet Science Institute): EPIC 211904757 / TIC 175264879 UKIRT WFCAM K-band cutout (`211904757I-kc20160122.fits`, `fid=695699`, Project `U/15B/NA04`, CASU CIRDR v1.202).
- **Gaia Collaboration** (2018, 2023, 2026): Gaia DR2, DR3, and DR4 catalogs via ESA Gaia TAP (`gaiadr2.gaia_source`, `gaiadr3.gaia_source`, `gaiadr4.gaia_source`, `gaiadr4.gaia_source_environment`, NSS tables); Riello et al. (2021, A&A, 649, A3) for $C^*$; Brandeker & Cataldi (2019, A&A, 621, A86) & Ziegler et al. (2018, AJ, 156, 259) for Gaia companion sensitivity.
- **Canadian Astronomy Data Centre (CADC):** CFHT MegaPrime (`955441p`, `955442p`, `955444p`, MegaPipe `246.218`) and Subaru Suprime-Cam (`SUPA0052855p`) via CAOM-2 TAP and SODA cutout services.
- **MAST / STScI:** CAOM cone search, Pan-STARRS1 (Chambers et al. 2016) DR2 catalog & cutouts, Digitized Sky Survey (DSS1 POSS-I `085J`/`A34M`, DSS2 POSS-II `A0KA`/`A4EG`).
- **DESI Legacy Imaging Surveys DR10** (Dey et al. 2019), **SDSS DR16**, **2MASS** (Skrutskie et al. 2006) via IRSA SIA, **Keck Observatory Archive (KOA)** TAP, **ESO Archive** ObsCore TAP, **VizieR** (CDS/CfA).
- **Mawet et al. (2014, ApJ, 792, 97):** Small-sample statistics ($t$-distribution penalty) for high-contrast direct imaging.
- **Giacalone et al. (2021, AJ, 161, 24):** TRICERATOPS contrast-curve format and interpolation convention.
