# `rv_neid` Pre-Registered Blind Protocol & Chronological Split Lock (Seal 1)

- **Frozen UTC:** `2026-12-14T04:41:53.676919+00:00`
- **Lockfile:** `protocol/protocol_and_split_lock.json`
- **SHA-256 Digest:** `bf789d041a9427563d5a2d3acaec13092734a32b61fbde612b5c73b9be35d4b6`
- **Data State at Freeze:** Zero nighttime NEID RV measurements, CCF values, or L2 FITS headers/files retrieved or inspected.

## Guard & Disjointness Verification
- **Unspent Reserved RV Clearance:** Strict $\ge 300''$ sky & identifier exclusion across `rv_south/protocol`, `outer/kpf`, `outer/north`, `outer/quiet`, `outer/pfs`, `outer/cheops/rv`, `outer/teeg`, `rv_coord/prongE`, and active guards (`GJ 4333`, `TOI-1450 A`).
- **Prior Exact NEID Science Sources:** Excluded (`$PREV` HIP 8152 NEID probe had 0 rows; verified zero other NEID science files exist in workspace/`$PREV`).
- **Prior Non-NEID RV Overlap:** Recorded per star; all analysis is 100% NEID exposure-based disjoint (zero TESS, K2, Kepler, photometry/imaging, Gaia epoch, or non-NEID RVs).

## Locked Sample Summary
- **Total locked stars:** `45` (`{'PRIMARY_HZ_DISCOVERY': 33, 'POSITIVE_CONTROL': 8, 'NEGATIVE_BENCHMARK_AND_HZ': 4}`)
- **Pre-RV metadata exclusions:** `21` (low SNR `< 25`, short HZ baseline, young/active stars, tight binaries, or HZ giant-planet hosts)
- **Epoch 1 (Discovery):** `7134` clean NEID HR exposures across `3524` star-nights
- **Epoch 2 (Strictly Held-Out Blind):** `3144` strictly later disjoint-night NEID HR exposures across `1507` star-nights (sealed until after Seal 2)

## Pre-Registered Model, Sign Convention & Thresholds
- **Model:** $v_{\rm pred}(t) = a_{\cos}\cos(2\pi(t - 2460000.0)/P) + b_{\sin}\sin(2\pi(t - 2460000.0)/P)$ in m/s (`CCFRVMOD * 1000`, time `CCFJDSUM`).
- **Correlated Noise:** `celerite2` SHO/RotationTerm GP + per-regime offset & white jitter.
- **Epoch 1 Promotion:** Kopparapu Optimistic HZ, $m\sin i \le 10\,M_\oplus$ ($\le 3\,M_\oplus$ preferred), $\Delta\ln L_{\rm white} \ge 8.0$, $\Delta\ln L_{\rm GP} \ge 5.0$, bootstrap FAP $< 10^{-3}$, window/alias & leave-one-season-out clean, `CCFRVMOD` vs `CCFRVSUM` & BERV/drift/airmass/seeing clean ($p \ge 0.005$), AND full NEID L2 FITS `ACTIVITY`/`CCFS` (Ca II H&K, H$\alpha$, Na I D, FWHM, BIS, chromatic blue-vs-red) vetting ($p \ge 0.005$).
- **Epoch 2 Blind Confirmation:** Strictly later disjoint nights, $z_{\rm fix} \ge +3.0$, $\hat{\alpha} \in [0.4, 2.0]$, $\Delta\ln L_{\rm prior} \ge 3.0$, $\Delta\ln L_{\rm GP,hold} \ge 3.0$, $z_{\rm inv} \le -3.0$, $|z_{\rm quad}| < z_{\rm fix}$, clean Ep 2 activity ($p \ge 0.005$), and full prior-art novelty.
