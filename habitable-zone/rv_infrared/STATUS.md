# `rv_infrared` Campaign Status — Independent Near-IR & Northern Archival RV Follow-Up

- **Status:** **COMPLETE** (Rigorous 3-Prong Cryptographically Sealed Near-IR Archival RV Investigation; **0 confirmed previously unreported HZ planets**; **`LP 462-27` / `GJ 4333` (`23.47 d`) unconfirmed & strongly disfavored** across 181 blind CFHT/SPIRou nights [772 APERO `0.7.295` exposures + 10,116-line streaming `t.fits` LBL]; **2 high-value near-IR false-positive refutations** [`Gl 15 B` `24.49 d` via binary-companion `Gl 15 A` differential control; `PM J21463+3813` `17.38 d` via full 1,083-exposure coaddition & CARMENES anti-phase veto]; **9/11 positive controls blindly confirmed**, including Earth-mass HZ planets `GJ 1002 b` [$1.08\,M_\oplus$] and `GJ 1002 c` [$1.36\,M_\oplus$]).
- **Date (UTC):** 2026-12-14
- **Workspace Boundary:** Strictly self-contained under `./rv_infrared/` (zero git operations, zero writes outside `./rv_infrared/`, zero external messages, zero subagents, zero TESS/K2/Kepler/ground photometry, zero unopened ESO or Gaia measurements).
- **Disk Footprint:** **`5.2 MB` total** (`3.6 MB` raw header/LBL caches in `data/` excluded via `.gitignore`; `1.6 MB` portable scripts, locks, seals, logs, and reports; zero FITS files saved to disk).

---

## 1. Public IR & Northern Archive Audit (Metadata-Only Probe, All Failures Logged)
| Archive | Endpoint / Protocol | Public Access Status | Holdings / Role |
|---|---|---|---|
| **CADC CFHT/SPIRou** | `ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync` + `raven/files/` HTTP Range (`0-172799` bytes) | **Accessible (HTTP 200/206, anonymous)** | **1,104 public targets** (`157` with $\ge 100$ `v.fits` obs through Aug 2025, reprocessed with **APERO `0.7.295` in Feb 2026**). `GJ 4333` (`LP 462-27`) has **783 public exposures / 191 nights**. Full `t.fits` (telluric-corrected e2ds) also anonymously streamable for in-memory LBL. |
| **NExScI NEID TAP** | `neid.ipac.caltech.edu/TAP/sync` (`neidl2`) | **Accessible (HTTP 200)** | `23,766` rows (`23,750` `Sci`), overwhelmingly solar/unlabeled; only 6 named stellar targets with $n \le 13$ public spectra; **0 rows on `LP 462-27`**. |
| **Gemini Archive (MAROON-X)** | `archive.gemini.edu/jsonsummary/MAROON-X/...` | **Blocked (HTTP 403 Login Required)** | Logged in `logs/archive_probe_log.json`; not bypassed. |
| **OHP SOPHIE Archive** | `atlas.obs-hp.fr/sophie/` | **Blocked (HTTP 403 Forbidden)** | Logged in `logs/archive_probe_log.json`; not bypassed. |
| **IA2 TNG HARPS-N** | `archives.ia2.inaf.it/vo/tap/projects/sync` | **Unreachable (ConnectTimeout)** | Logged; public HARPS-N HADES (`J/A+A/664/A65`) and DACE HARPN already searched in `rv_coord`. |
| **VizieR CfA / Zenodo / ExoFOP / NEA** | TAP / API / JSON | **Accessible** | Target resolution (`TIC 435198528`), ExoFOP raw JSON/files/tags (no flux), Zenodo `24033274` scope audit (TOI-2215/2289/6871 only), literature & novelty vetoes. |

---

## 2. Cryptographic Blind-Holdout Seals (`reports/seal_manifest.csv`)
All three prediction batches were frozen and SHA-256 hashed **prior** to opening any new holdout velocities (all post-seal UTC timestamps verified strictly later than `frozen_utc` by `scripts/verify_all_seals.py`):

| Prong | Frozen Predictions File | SHA-256 Digest | Frozen UTC | First Post-Seal Retrieval UTC | Predictions |
|---|---|---|---|---|---:|
| **Prong 1** (`LP 462-27` + CARMENES $\to$ SPIRou) | `predictions/frozen_predictions_prong1_lp462_spirou.json` | `6d829da61794e3dfbd97e15e5c07cbf4db82419f37a5c8fd1e55083a92fd8f59` | `2026-12-14T00:15:18Z` | `2026-12-14T00:23:12Z` | 13 |
| **Prong 2A** (Novel CARMENES GP $\to$ Unopened SPIRou) | `predictions/frozen_predictions_prong2a_spirou.json` | `8dbc37878345a14b8c39e24918abb6df29ed6949185b041bba11fad8c87e35b8` | `2026-12-14T00:37:44Z` | `2026-12-14T01:21:42Z` | 8 |
| **Prong 2B** (SPIRou Ep 1 $\to$ Unretrieved Gapped Ep 2) | `predictions/frozen_predictions_prong2b_spirou.json` | `fc19d890cf084a9ec1e806f7a7ce97494ab09d55e303a822cc041b2bc8cc98eb` | `2026-12-14T01:36:25Z` | `2026-12-14T01:36:52Z` | 8 |

---

## 3. Executive Results Summary
1. **Primary Mission Target — `LP 462-27` (`GJ 4333` / `J23216+172` / `HIP 115332` / `TIC 435198528`, `23.4705 +/- 0.0406 d`, `K = 1.53 m/s`, `3.55 M_earth`, Opt HZ):**
   - **Prior-work & overlap audit:** 100% of Tal-Or+2019 HIRES exposures (`17/17`) overlap pre-2014 CLS HIRES within 0.5 d (`15/17` within 1 min; CLS adds 7 unique post-2014 nights — never double-counted). Zero prior planet reports across NEA, ExoFOP (only 2 Robo-AO imaging files, zero TOIs/CTOIs/tags), Zenodo `24033274`, arXiv, Skydex, Exofinder. CAB CARMENES VIS is achromatic at `23.47 d` (`BLUE_MINUS_RED p = 0.934`, `CRX p = 0.255`), while `23.4705 d` and `25.1624 d` are exact 1-year aliases (`beat = 349 d`, `WF(1 yr) = 0.711`) adjacent to $P_{\rm rot}/3 = 74.7/3 = 24.90\text{ d}$.
   - **Blind CADC SPIRou APERO `0.7.295` holdout (`n = 181` nights / `772` unique exposures, MJD 58744–59608):**
     - Sealed primary `MKT_ARV + RV_DRIFT`: White $K = +0.295 \pm 0.641\text{ m/s}$ ($z = +0.46$, $p = 0.323$, $\Delta\ln L_{\rm pr} = -1.48$, 95% UL $< 1.35\text{ m/s}$); GP $K = +0.086 \pm 0.908\text{ m/s}$ ($z = +0.10$, $\Delta\ln L_{\rm GP} = +0.005$).
     - Pre-sealed secondary trigger (`se_K > 0.55 m/s`) $\to$ **independent 10,116-line streaming `t.fits` LBL** (181 nights, 0 FITS stored): White $K = +0.41 \pm 1.06\text{ m/s}$ ($z = +0.39$), GP $K = +0.12 \pm 1.53\text{ m/s}$ ($z = +0.08$); YJ, H, and K bands all consistent with zero.
     - Post-hoc 8-star Leave-One-Star-Out NZP diagnostic (removing a real $p = 3.6\times 10^{-8}$ common-mode APERO zero-point drift): White $K = +1.40 \pm 0.60\text{ m/s}$ ($z = +2.33$, matching negative control `Gl 514` at $z = +2.46$), collapsing under `celerite2` GP to $K = +1.03 \pm 0.88\text{ m/s}$ ($z = +1.17$, $\Delta\ln L_{\rm GP} = +0.70$).
     - **Physical diagnosis:** SPIRou reveals a clear **stellar-rotation harmonic ladder** on `GJ 4333` (`65.9 d`, `34.8/31.7 d`, `21.6–25.1 d`, `15.9 d`, $K \approx 2.3\text{–}3.1\text{ m/s}$) plus strong CCF shape variability at `25–26 d` (`ccf_cont p = 8.7e-7` at `26.0 d`, `ccf_bis p = 2.6e-5` at `21.5 d`). Post-hoc joint CARMENES+SPIRou GP (`246` nights) collapses $\Delta\ln L_{\rm GP}$ from `10.80` to **`0.86`**. **Verdict:** **Unconfirmed and strongly disfavored as a planet** (likely $P_{\rm rot}/3$ / 1-yr alias activity), with calibrated caveat that GP uncertainty (`0.88–0.91 m/s`) over the star's `~35 d` near-IR activity mode does not yield a $>3\sigma$ GP exclusion of a $1.5\text{ m/s}$ signal.
2. **Broader Disjoint IR/Northern Blind Campaign (Prongs 1, 2A, 2B — 31 sealed blind tests across 21 stars):**
   - **Positive Controls (`9/11` confirmed):** `Lalande 21185 b` (`z_GP = +5.44`), `Gl 725 A b` (`z_GP = +4.09`), `Gl 480 b` (`z_GP = +4.08` across 229 d gap), `Gl 687 b` (`z_w = +4.75, dlnL_pr = +68.15`), `GJ 1002 b` ($1.08\,M_\oplus$ HZ: `z_GP = +3.49`), `GJ 1002 c` ($1.36\,M_\oplus$ HZ: `z_w = +3.64, dlnL_pr = +11.06`), `GJ 15 A b` (`z_GP = +3.42`), `GJ 251 b` (`z_GP = +3.00`), `Gl 725 B c` (`dlnL_pr = +6.19`).
   - **Negative Controls (`0/3` passed):** `Gl 514` (`z_GP = +0.49`), `Gl 412 A` (`z_GP = -0.32`), `PM J08402+3127` (`z_GP = -0.80`).
   - **Other Novel Leads Tested (`0/9` confirmed):** Decisive multi-$\sigma$ refutations of `GJ 1286` (`7.48 d`, 4.0$\sigma$), `G 192-13` (`36.51 d`, opposite sign), `GJ 1093` (`13.92 d`, 5.8$\sigma$), `PM J22114+4059` (`10.78 d`, 6.9$\sigma$), `Gl 408` (`50.22 d`, `ccf_bis p = 0.0067`), `Gl 905` (`13.92 d`, null in both Ep 2 & CARMENES), plus two instructive false-positive refutations (**`Gl 15 B`** `24.49 d` killed by simultaneous binary companion `Gl 15 A` differential control; **`PM J21463+3813`** `17.38 d` killed by full 1,083-exposure coaddition & CARMENES anti-phase veto).

## 4. Reproducibility & Verification
- Verify all 3 SHA-256 seals, post-seal timestamps, zero exposure duplicates (`10,318` unique rows), and path portability: `source env.sh && python3 rv_infrared/scripts/verify_all_seals.py`
- Full technical report: `reports/final_report.md`
- Master summary tables: `reports/master_blind_summary.csv`, `reports/seal_manifest.csv`, `reports/prong1_lp462_spirou_blind_results.csv`, `reports/prong2a_spirou_blind_results.csv`, `reports/prong2b_spirou_ep2_blind_results.csv`.
