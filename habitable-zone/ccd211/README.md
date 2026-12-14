# Gaia DR4 `EPOCH_IMAGE` Independent Archival Retrieval (`./ccd211`)

- **Target:** EPIC 211904757 / `Gaia DR4 660995883467817472` (`ra0 = 130.14671082072243°`, `dec0 = +18.796492301973693°`, ICRS J2017.5, `G = 14.660`, `BP-RP = 2.404`, `RUWE = 0.981`, `has_epoch_image = true`, `has_residual_image = false`, `sea_env_flag = 0`).
- **Locked Protocol Reference (read-only verified):** `astra-exoplanets/habitable-zone/reports/epic211904757/gaia_images/registration.md` (`SHA-256: 71173c0dc75eda030941d77c12027e6baf58c8107da3e749235d780bb1463586`).
- **Retrieval UTC:** `2026-12-14T01:03Z` (reproduced twice with bit-for-bit identical output SHA-256 digests).
- **Scope:** Independent anonymous archival access, parsing, flag decoding, and data-quality validation of real Gaia DR4 `EPOCH_IMAGE` 1D CCD windows for the target and 2 colour/magnitude-matched clean single comparison sources. No image modeling, no new light curves/RVs/spectra, no ESA DataLink hammering, and no strong scientific claims.

---

## 1. Archival Access Reasoning & Survey of Public Anonymous Routes

### Why prior ESA DataLink calls in `src/epic211_al.py` failed (without hammering ESA)
Inspection of the prior failed receipts (`external_pixels/211904757/optical/esa/target_EPOCH_IMAGE_fits_{get,post}.zip.meta.*.failed`) alongside the official ESA Gaia DR4 tutorial notebook (`esa/gaia-jupyter-notebooks/data-release-4-tutorials/Gaia-DR4_Epoch_Image.ipynb`) and the ESA DataLink help page (`https://www.cosmos.esa.int/web/gaia-users/archive/datalink-products`) shows a parameter mismatch:
- `src/epic211_al.py` requested `RETRIEVAL_TYPE=EPOCH_IMAGE` with `DATA_STRUCTURE=DATAMODEL_STANDARD` and `FORMAT=fits`.
- Official ESA documentation specifies that `DATA_STRUCTURE=DATAMODEL_STANDARD` + `FORMAT=fits` is required for 2D reconstructed/cutout image products (`CROWDED_FIELD_IMAGE`, `RESIDUAL_IMAGE`), whereas `Gaia-DR4_Epoch_Image.ipynb` retrieves `EPOCH_IMAGE` with **`DATA_STRUCTURE='DATAMODEL_GAIA'`** (and default `FORMAT='votable'`).
- Rather than retrying or loading ESA's dynamic DataLink Java server, we located a strictly static, anonymous bulk repository on the official ESA Gaia DR4 CDN that serves the complete `epoch_image` table directly for bright/intermediate stars (`G < 16` mag).

### Public Anonymous Route Used: ESA Gaia DR4 CDN `Golden_sample/EpochImageGoldenSample`
- **Root URL:** `https://cdn.gea.esac.esa.int/Gaia/gdr4/Golden_sample/EpochImageGoldenSample/`
- **S3-compatible public listing endpoint:** `https://gaia-dr4.eu-1.cdn77-storage.com/?prefix=Gaia/gdr4/Golden_sample/EpochImageGoldenSample/`
- **Coverage & format:** Per `https://cdn.gea.esac.esa.int/Gaia/gdr4/_readme.txt` and `_catalogue_sizes.txt`, ESA hosts public VOParquet v1.0 (`IVOA.VOTable-Parquet.version = 1.0`) subsets for the 6 massive epoch products, including **`epoch_image_golden_sample` (`G < 16` mag, 13 TB total)**, partitioned by base-4 HEALPix `region=...` and strictly sorted by `source_id` across files and row groups.
- **Why this works for EPIC 211904757:** EPIC 211904757 (`G = 14.660`) and both matched clean comparison stars (`G = 14.985`, `G = 14.981`) are well brighter than `G = 16` mag and live inside `region=1021` (15 Parquet files). Static HTTP `206 Partial Content` byte-range reads inspect only the 64 KiB Parquet footers via binary search, locate the exact row group, and stream columns in 2,048-row batches (`use_threads=False`) to extract only the target rows with zero authentication and zero load on ESA DataLink.

### Independent Survey of Other Public / Partner Endpoints (checked 2026-12-14 UTC)
| Archive / Service | Status for Anonymous `gaiadr4.epoch_image` | Verified Observation / Receipt |
|---|---|---|
| **ESA CDN `EpochImageGoldenSample`** | **Available & Verified (`G < 16`)** | Static VOParquet v1.0, HTTP 206 byte-range reads, official `_MD5SUM.txt` + `ETag` receipts logged in `provenance.json`. |
| **ESA Bulk Full `epoch_image` (113–136 TB)** | Not anonymous HTTP | Per `_readme.txt`, full depth (`G >= 16`) bulk Parquet download requires justified SFTP request via Gaia Helpdesk. |
| **ESA DataLink (`gea.esac.esa.int/data-server/data`)** | Not queried here (avoid hammering) | Official `Gaia-DR4_Epoch_Image.ipynb` uses `DATA_STRUCTURE='DATAMODEL_GAIA'` (default `votable`), not `DATAMODEL_STANDARD` + `fits`. |
| **Gaia@AIP (`gaia.aip.de`)** | Requires account/token | `epoch_image` is served via Gaia@AIP Data Delivery (authenticated) rather than direct anonymous TAP (`https://gaia.aip.de/tap/sync` returned HTML landing page). |
| **ARI Heidelberg (`gaia.ari.uni-heidelberg.de`)** | Unavailable for `epoch_image` | Anonymous `TAP_SCHEMA.tables` query for `gaiadr4` returned HTTP 500; `epoch_image` is not exposed as a direct TAP table. |
| **CDS / VizieR (`tapvizier.cds.unistra.fr`)** | Unavailable / timed out | 15 s connect timeout on TAP probe; 113 TB `epoch_image` is not served as a standard VizieR TAP table. |
| **ASI SSDC (`gaiaportal.ssdc.asi.it`)** | Web SPA only | `/tap/tables` returned HTML Angular shell (`GaiaPortal DR4`); no anonymous bulk/TAP `epoch_image` endpoint found. |
| **Flatiron / Bhumi** | No `EPOCH_IMAGE` bulk access | Useful for `epoch_astrometry`; `gaia.flatironinstitute.org` did not resolve in DNS and Bhumi does not serve `epoch_image`. |

---

## 2. Reproducible Query & Retrieved Sources

All retrieval and validation commands run single-threaded under `source env.sh` from the workspace root and write exclusively inside `./ccd211`:

```bash
source env.sh
python3 ./ccd211/fetch_epoch_image.py
python3 ./ccd211/parse_validate_epoch_image.py
```

Custom `source_id` lists (`G < 16`) can be retrieved with `python3 ./ccd211/fetch_epoch_image.py --source-id <id1> <id2>`.

### Resource Audit (measured during clean reproduction run)
- **Retrieval (`fetch_epoch_image.py`):** Peak RSS **`518.84 MB`** (`< 0.7 GB` limit; single-source peak `358.1 MB`), single-threaded (`use_threads=False`, `pa.set_cpu_count(1)`, `pa.set_io_thread_count(1)`).
- **Validation (`parse_validate_epoch_image.py`):** Peak RSS **`106.77 MB`**.
- **Disk footprint inside `./ccd211`:** **`~0.50 MiB`** total (`< 100 MiB` limit).
- **Free disk space:** **`14.13 GiB`** (`> 13.5 GiB` limit).

### Retrieved Dataset Summary (Target + 2 Matched Clean Single Comparisons)

Comparison sources were selected from the local field clean-single catalog (`astrom211/data/control_catalog.json`, `is_clean_single = true`, `in_nss = false`, `RUWE < 0.96`) for sky proximity (`comp1`, 8.5 arcmin away) and colour/magnitude match (`comp2`, `Δ(BP-RP) = -0.046 mag`), spanning two distinct CDN Parquet files (`_006.parquet` and `_004.parquet`) and two distinct row groups in `_006.parquet`.

| Role | `source_id` | `G` (mag) | `BP-RP` | `RUWE` | Sep (deg) | CDN File & Row Group | Transits (Unique) | Clean 1D AF Windows (Transits) | `NaN`-LPC Transits | Max PA Gap (mod 180°) | Output Parquet Size |
|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| **Target (EPIC 211904757)** | `660995883467817472` | 14.660 | 2.404 | 0.981 | 0.000 | `..._1021_001_006.parquet` RG 0 | **58** (58) | **429 / 514** (50) | 8 (69 AF) | 90.24° | 134,827 B |
| **Comp 1 (sky-adjacent)** | `661185755383916160` | 14.985 | 2.133 | 0.953 | 0.142 | `..._1021_001_006.parquet` RG 1 | **56** (56) | **406 / 500** (47) | 9 (81 AF) | 91.68° | 131,284 B |
| **Comp 2 (colour-matched)** | `659777074828577024` | 14.981 | 2.358 | 0.957 | 0.976 | `..._1021_001_004.parquet` RG 0 | **62** (62) | **448 / 544** (52) | 7 (59 AF) | 90.18° | 140,605 B |

---

## 3. Parsing, Official Flag Validation & Geometry Findings

All three Parquet files preserve the 35-column Gaia DR4 `epoch_image` schema and embedded `IVOA.VOTable-Parquet` v1.0 XML metadata (extracted to `data/epoch_image_voparquet_schema.xml`).

1. **Exact `transit_id` cross-check (`epoch_image` vs `epoch_astrometry`):**
   - For `660995883467817472`, `epoch_image` contains **58 unique `transit_id`s**, matching `astrom211/data/target_epoch_astrometry.parquet` **58 / 58** with 0 orphan transits and 0 duplicate (multi-peak) `transit_id`s.
2. **Window class & sample structure:**
   - All 58/56/62 transits have `g_class = 2` (1D AF windows: `12` AL samples in AF1, `18` AL samples in AF2–AF9, `n_samp_ac = 1`; `60` samples = 20×3 in SM; Row-4 transits lack AF9 as expected, accounting for the 8 missing AF9 slots in the target).
   - Every transit across all 3 stars has `shape_af = [11]*18` (official GDR4 encoding: `AC offset = 0`, `AC height = 11 + 1 = 12` pixels), confirming **zero on-board window truncation and zero AC trimming**.
   - Median AL pixel scale on clean windows is `58.9335 mas/sample` (`sample_size_ac = 0.0` for 1D binned windows).
3. **Quality flags & flux consistency:**
   - Screening against `ccd_acq_flags` (`0x80|0x20|0x10|0x08|0x04|0x02|0x01`), `ccd_proc_flags` (requiring IPD result `0` and excluding cosmetic/cosmic/saturation/part-discarded/odd-background/non-target bits `0x0020|0x0040|0x0080|0x0100|0x0200|0x0400|0x1000|0x4000`, while retaining `0x2000` normal AF1 bias-mitigation fallback), and `gates == 0` yields **429 clean 1D AF windows** (50 transits) for the target (`non_target_source_removed = 0`, `cosmic_removed = 0`, `saturation_removed = 0`).
   - Median clean AF integrated window charge is `115,959.5 e-` (peak `44,552.3 e-`) for `660995883467817472` vs `86,255.1 e-` (`comp1`) and `86,421.2 e-` (`comp2`). The flux ratio `115,960 / 86,421 = 1.3418` corresponds to `ΔG = -0.319 mag`, matching the catalog `G_target - G_comp2 = -0.321 mag`.
   - Concrete parsed 1D AF2 profiles (AL coordinates `w_i = sample_pos_al + i * sample_size_al` in mas and de-biased electron counts) are exported in `sample_af_windows_preview.csv`.
4. **GDR4 Known Issues & `NaN` Local Plane Coordinates:**
   - **Attitude-gap / `NaN` LPC transits:** 8 of 58 target transits (69 AF windows) have `NaN` in `sample_pos_al`, `sample_pos_ac`, `sample_size_al`, `sample_size_ac`, and `scan_pos_angle` (similarly 9/56 for `comp1`, 7/62 for `comp2`). In every source these correspond 1-to-1 with `transit_proc_flags & 0xF == 0` (whereas all 50 projected target transits have `transit_proc_flags & 0xF == 4`, DIPD).
   - **Grossly deviating finite `sample_pos_al` known issue (`ssec_dm_epoch_image.html`):** Screened explicitly; **0 finite LPC outliers** (`|w0| >= 10"` or abnormal `sample_size_al`) occur in any of the three stars.
5. **Near-ecliptic scan-angle geometry (`ecl_lat = +0.446°`):**
   - For the 50 projected target transits, `scan_pos_angle mod 180°` falls exclusively in `[0°, 72°)` (29 transits) and `[144°, 180°)` (21 transits), with **0 transits in `[72°, 144°)`** (`max_azimuthal_gap_mod180 = 90.24°`). Both nearby comparisons share the same bimodal near-ecliptic scan distribution (`max_gap = 91.68°` and `90.18°`). Any future companion-injection completeness calculation must account for this ~90° position-angle gap.

---

## 4. Official Documentation Caveats & Limitations
- **Purely geometric LPCs (`ssec_cu3ast_epoch_image.html`):** Unlike `epoch_astrometry` centroids, `epoch_image` sample coordinates omit magnitude- and colour-dependent calibration terms, and DR4 mixes centroid and window-centre effective times; small discrepancies (`<= 3.8e-4 deg` in `scan_pos_angle`) vs `epoch_astrometry` are expected by design.
- **LSF/PSF calibration:** Gaia 1D LSF profiles vary with time, CCD, row, and colour; quantitative companion constraints require empirical PSF/LSF modeling and injection-recovery per `registration.md` (not performed here).
- **Golden Sample magnitude limit:** The anonymous CDN `EpochImageGoldenSample` covers `G < 16` mag only; fainter comparison sources (`G >= 16`) would require ESA DataLink (`DATA_STRUCTURE=DATAMODEL_GAIA`) or an SFTP bulk request.

---

## 5. File Inventory & Verification (`./ccd211`)
- `fetch_epoch_image.py` — Reproducible single-threaded anonymous CDN VOParquet HTTP Range retriever.
- `parse_validate_epoch_image.py` — Parser, official bitmask decoder, LPC known-issue screener, and scan-geometry auditor.
- `data/target_epic211904757_660995883467817472_epoch_image.parquet` — Target `EPOCH_IMAGE` VOParquet (58 transits).
- `data/comp1_sky_adjacent_661185755383916160_epoch_image.parquet` — Comparison 1 `EPOCH_IMAGE` VOParquet (56 transits).
- `data/comp2_colour_matched_659777074828577024_epoch_image.parquet` — Comparison 2 `EPOCH_IMAGE` VOParquet (62 transits).
- `data/epoch_image_voparquet_schema.xml` — Embedded official IVOA VOTable-Parquet v1.0 schema metadata.
- `provenance.json` — Complete cryptographic receipt log (every CDN URL, `ETag`, `Last-Modified`, official ESA `_MD5SUM.txt` entry, every HTTP `Range` chunk SHA-256, output SHA-256, and resource audit).
- `parsed_summary.json` — Full machine-readable validation metrics for all 3 sources.
- `sample_af_windows_preview.csv` — Concrete parsed 1D AF2 windows (`w_al_mas`, `flux_electrons`) for all 3 sources.
- `SHA256SUMS.txt` — Master SHA-256 checksum manifest verifiable via `(cd ccd211 && shasum -a 256 -c SHA256SUMS.txt)`.
