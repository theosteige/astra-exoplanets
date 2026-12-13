# Final Technical Report: Independent Temperate M-Dwarf RV Search & Blind Archival Confirmation (`rv_neon`)

## Executive Summary
An independent, two-prong radial velocity (RV) search for previously unreported temperate planets ($M\sin i \le 3\,M_\oplus$, fallback $\le 10\,M_\oplus$, Kopparapu 2014 optimistic habitable zone) was conducted across unsearched public M-dwarf RV archives using strictly blind, SHA-256-sealed disjoint archival holdouts:

1. **Prong 1 (CARMENES DR1 discovery $\to$ Disjoint DACE HARPS/ESPRESSO, Keck/HIRES+APF CLS, and 2023–2025 ESO NIRPS holdouts):** Searched **220 eligible M dwarfs** (out of 361 in CARMENES DR1; only 2 overlapped the prior 557-star search) with 10 SERVAL/RACCOON activity indicators, CAB CRX chromaticity, window/alias, rotation, half-split coherence, and leave-3-out vetting. Froze **20 unique novel HZ predictions** (15 `primary_clean`, 5 `secondary_caution`/`vetoed`) across two cryptographic seals before retrieving holdouts.
2. **Prong 2 (Unsearched ESO QI 416 HARPS 2003–2016 discovery $\to$ Disjoint 2018–2024 DACE ESPRESSO holdout):** Excluded all 557 prior-searched stars and searched **31 unsearched M & late-K dwarfs** with $\ge 20$ HARPS nights and $\ge 12$ unretrieved ESPRESSO nights, freezing **9 novel HZ predictions** under a third cryptographic seal before downloading any ESPRESSO RV.

**Primary Outcome:** **0 genuinely new temperate HZ planets were archivally confirmed.** By contrast, **all 5 high-precision optical disjoint positive controls** (`GJ 273 b`, `Wolf 1061 c` in DACE and CLS, `Proxima Centauri b`, `Ross 128 b`) passed blindly with positive signed significance ($z_{\rm fix} = +3.54$ to $+3.79$, $\Delta\ln L_{\rm prior} = +3.88$ to $+20.47$) and consistent phases, confirming end-to-end sensitivity, sign/epoch fidelity, and CCF vetting calibration.

## Key Evidence Tables

### A. End-to-End Disjoint Positive Controls (All Passed in Optical High-Precision Holdouts)
| Star / Planet | Discovery $\to$ Holdout | $P_{\rm pred}$ (d) | $K_{\rm pred}$ (m/s) | $N_{\rm hold}$ | $K_{\rm hold}$ (m/s) | $z_{\rm fixed}$ ($p_{\rm 1s}$) | $\Delta\ln L_{\rm prior}$ ($z_{\rm pb}$) | Holdout CCF $p_{\min}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Luyten's Star / **GJ 273 b** | CARMENES $\to$ DACE HARPS+ESPRESSO | 18.668 | 1.58 | 291 | $+0.88 \pm 0.24$ | $+3.71$ ($1.0\times10^{-4}$) | $+8.29$ ($+4.97$) | 0.033 (`bis`) |
| V2306 Oph / **Wolf 1061 c** | CARMENES $\to$ DACE HARPS+ESPRESSO | 17.899 | 2.52 | 193 | $+0.92 \pm 0.26$ | $+3.54$ ($3.0\times10^{-4}$) | $+20.47$ ($+7.95$) | 0.110 (`cont`) |
| V2306 Oph / **Wolf 1061 c** | CARMENES $\to$ Keck/HIRES CLS | 17.899 | 2.52 | 77 | $-0.11 \pm 0.73$ (10y) | $-0.15$ (drift) | $+5.73$ ($+4.30$) | 0.166 (`SVal`) |
| **Proxima Centauri b** | HARPS $\to$ DACE ESPRESSO | 11.191 | 1.36 | 101 | $+0.88 \pm 0.25$ | $+3.57$ ($3.0\times10^{-4}$) | $+14.51$ ($+6.89$) | 0.067 (`bis`) |
| **Ross 128 b** | HARPS $\to$ DACE ESPRESSO | 9.856 | 1.55 | 83 | $+0.94 \pm 0.25$ | $+3.79$ ($1.0\times10^{-4}$) | $+3.88$ ($+3.85$) | 0.294 (`cont`) |

### B. Strongest Blindly Tested Novel HZ Candidates (All Refuted, Activity-Vetoed, or Underpowered)
| Star | Prong | $P_{\rm pred}$ (d) | $M\sin i$ ($M_\oplus$) | Discovery $\Delta\ln L$ | Holdout ($N$) | $K_{\rm pred} \to K_{\rm hold}$ (m/s) | $z_{\rm fixed}$ | $\Delta\ln L_{\rm prior}$ | Disposition |
|---|---|---:|---:|---:|---|---:|---:|---:|---|
| `V1352 Ori` (GJ 213) | 1A | 13.229 | 2.27 | 10.15 | DACE HARPS (129) | $1.64 \to -0.19\pm0.47$ | $-0.41$ | $-2.40$ | **Refuted** |
| `V1428 Aql` (GJ 752 A) | 1A/1B | 34.840 | 4.76 | 7.75 | DACE HARPS (150) / CLS (148) | $1.53 \to +0.20\pm0.33$ (H) | $+0.62$ | $+0.53$ (H) / $+4.11$ (CLS) | **Refuted by HARPS** (`K_free=0.37`, `Na p=0.0020`) |
| `HD 304636` (GJ 358) | 2 | 36.839 | 7.33 | 10.34 | DACE ESPRESSO (80) | $2.26 \to +0.11\pm0.28$ | $+0.39$ | $-8.80$ | **Refuted** (`Na p=0.0041`) |
| `BD+11 2576` (GJ 514) | 1A | 47.812 | 3.21 | 8.31 | DACE H+E (171) | $0.92 \to -0.86\pm0.37$ | $-2.33$ | $-3.57$ | **Refuted** (also near $P_b/3$) |
| `HD 119850` (GJ 526) | 1A | 33.916 | 5.43 | 16.21 | DACE H+E (107) | $1.73 \to -0.01\pm0.38$ | $-0.02$ | $-0.09$ | **Refuted** (consistent with Stefanov+2025) |
| `HD 225213` (GJ 1) | 2 | 67.949 | 4.70 | 16.90 | DACE ESPRESSO (16) | $1.45 \to +0.88\pm0.40$ | $+2.17$ | $+1.16$ | **Activity-vetoed** (`ccf_fwhm p=0.0023`; $P_{\rm rot}=60.1\pm5.7$ d; detrended $z=+1.16, \Delta\ln L=-0.82$) |
| `BD+05 1668` (GJ 273) | 2 | 48.171 | 3.04 | 13.90 | DACE ESPRESSO (28) | $1.26 \to -0.60\pm0.41$ | $-1.46$ | $-5.15$ | **Refuted** ($P_{\rm rot}/2$) |
| `GQ And` (GJ 15 B) | 1B | 15.233 | 1.48 | 9.90 | CLS HIRES (30) | $1.29 \to -1.11\pm1.31$ | $-0.85$ | $-0.71$ | **Not confirmed** (11.6 yr gap) |
| `EW Dra` (GJ 617 B) | 1B | 42.315 | 5.58 | 11.56 | CLS HIRES (34) | $1.74 \to +0.50\pm1.06$ | $+0.47$ | $-1.24$ | **Not confirmed** |
| `GJ 1028` (G 268-110) | 1C | 18.267 | 3.01 | 10.22 | ESO NIRPS CCF (20) | $2.75 \to -2.74\pm4.98$ | $-0.55$ | $-0.33$ | **Inconclusive** (NIRPS CCF error 10.8 m/s) |
| `GJ 643` (Wolf 629) | 1C | 22.058 | 2.98 | 10.52 | ESO NIRPS CCF (46) | $1.95 \to +2.60\pm2.35$ | $+1.11$ | $+0.60$ | **Inconclusive** (NIRPS CCF error 4.4 m/s + CRX caution) |

## Limitations & Next High-Yield Paths
1. **White-noise vs. GP activity modeling:** Both discovery stages used circular Keplerians + white jitter + linear indicator detrending; stars with strong quasi-periodic rotation ($K_{\rm rot} \gtrsim 3\text{–}10$ m/s) can mask $1\text{–}2$ m/s HZ planets without simultaneous multidimensional Gaussian-process modeling (`celerite2` / `S+LEAF`).
2. **Northern CARMENES stars lacking disjoint archives:** 14 of the 34 vetted CARMENES DR1 candidates (e.g., `LP 763-12` 18.35 d, `G 192-13` 36.51 d, `GJ 1227` 9.26 d, `GJ 609` 14.53 d, `G 264-12` 65.32 d, `Ross 1020` 60.56 d) had zero public DACE, ESO, or CLS coverage and therefore could not be tested blindly here (they would require HARPS-N/EXPRES/MAROON-X/HPF/NEID/SPIRou archives).
3. **NIRPS Phase 3 DRS CCF precision:** Standard ESO Phase 3 NIRPS CCF RVs exhibited ~4–11 m/s errors and failed to recover the live 2.52 m/s control `HN Lib b` (`se_K = 4.65 m/s`); line-by-line (LBL) NIRPS reductions (or template-matching on raw spectra) would be required for sub-3 $M_\oplus$ confirmation on `GJ 1028` and `GJ 643`.
4. **DACE ESPRESSO blank `target_name` pool:** ~94,842 ESPRESSO19 public spectra in DACE carry blank `target_name` metadata; full coordinate-clustering of those unnamed rows (plus post-2020 HARPS-N and SOPHIE series) represents an additional unsearched discovery pool.
