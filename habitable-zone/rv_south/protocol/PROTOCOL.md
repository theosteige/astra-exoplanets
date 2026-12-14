# `rv_south` Pre-Registered Blind Protocol & Chronological Split Lock

- **Frozen UTC:** `2026-12-14T02:51:28.059565+00:00`
- **Lockfile:** `protocol/protocol_and_split_lock.json`
- **SHA-256 Digest:** `8a455c4aebe1c4f1b7857b3e692237ceae45ea394cb6db4f06243788d87b830e`
- **Data State at Freeze:** Zero science target RVs, CCFs, or spectral fluxes retrieved or inspected.

## Sample Summary
- **Total locked M dwarfs:** `34` (`22` primary discovery, `10` positive known-planet controls, `2` negative/activity controls; `15` fresh stars excluded from HARPS 2003–2016 and CARMENES DR1).
- **Pre-RV metadata exclusions:** `13` (5 ultra-active flare stars, 4 high-RUWE astrometric binaries, 4 low-SNR targets).
- **Epoch 1 (Discovery) exposure budget:** `1250` HARPS + `1448` NIRPS nightly exposures (~`610.5` MB via HTTP Range).
- **Epoch 2 (Strictly Held-Out Blind) exposure reserve:** `338` HARPS + `970` NIRPS strictly later disjoint-night exposures (0 bytes retrieved until after Seal 1).

## Sign Convention & Statistical Criteria
- Model: $v_{\rm pred}(t) = a_{\cos}\cos(2\pi(t - 2460000.0)/P) + b_{\sin}\sin(2\pi(t - 2460000.0)/P)$ in m/s.
- Correlated noise: `celerite2` SHO/RotationTerm GP + per-instrument offset & white jitter (white jitter alone is insufficient).
- Epoch 1 promotion requires $\Delta\ln L_{\rm white} \ge 8.0$, $\Delta\ln L_{\rm GP} \ge 5.0$, clean CCF activity & BERV ($p \ge 0.005$), alias/window-function vetting, and optical-vs-NIR chromaticity consistency.
- Epoch 2 blind confirmation requires strictly disjoint later nights with $z_{\rm fix} \ge +3.0$, $\Delta\ln L_{\rm prior} \ge 3.0$, $\Delta\ln L_{\rm GP,hold} \ge 3.0$, opposite-sign template rejection ($z_{\rm inv} \le -3.0$), clean Ep 2 activity ($p \ge 0.005$), and full prior-art novelty across NEA, ExoFOP, Zenodo `24033274`, Skydex, Exofinder, and ADS/SciX/arXiv.
