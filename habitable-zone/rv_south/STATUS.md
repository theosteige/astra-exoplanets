# `rv_south` Campaign Status

- **Outcome:** **0 confirmed previously unreported Habitable-Zone planets** across 34 cryptographically locked quiet post-2022 ESO Phase 3 HARPS+NIRPS M dwarfs (18 strictly post-seal blind tests across chronological Ep 2 HARPS/NIRPS, 2025 NIRPS streaming LBL, and unopened disjoint VLT/ESPRESSO). No validation or mission completion claimed.
- **Seals Verified (`source env.sh && python3 rv_south/scripts/14_verify_all_seals.py`):**
  - **Seal 0** (`protocol/protocol_and_split_lock.json`): `8a455c4aebe1c4f1b7857b3e692237ceae45ea394cb6db4f06243788d87b830e` (`2026-12-14T02:51:28Z`)
  - **Seal 1** (`protocol/frozen_predictions_ep1.json`): `00db3746c6ee1de8fe7e90e8ee8bd36a48032e02ec9d8e3ac014ce31d696a57a` (`2026-12-14T04:03:11Z`)
- **Resource Audit:** `7.66 MiB` total under `./rv_south/` (`0` FITS saved), `2.427 GiB` cumulative network (`4,854` rate-limited requests), `13.65 GiB` free disk.
- **Key Reports & Portable Tables:**
  - Full report: `rv_south/REPORT.md`
  - Pre-registered protocol: `rv_south/protocol/PROTOCOL.md`
  - Prior-exposure audit: `rv_south/audit/prior_opened_exposures.csv`, `rv_south/audit/prior_opened_summary.json`
  - Master blind results & seals: `rv_south/results/master_blind_summary.csv`, `rv_south/results/seal_manifest.csv`, `rv_south/results/independent_data_counts.json`
  - Ep 1 summaries: `rv_south/results/ep1_star_summary.csv`, `rv_south/results/ep1_positive_controls.csv`, `rv_south/results/ep1_hz_candidates_all.csv`, `rv_south/results/ep1_gp_whitened_hz_hits.csv`
  - Prior art: `rv_south/prior_art/prior_art_summary.csv`, `rv_south/prior_art/prior_art_audit.json`, `rv_south/prior_art/zenodo_24033274.json`
