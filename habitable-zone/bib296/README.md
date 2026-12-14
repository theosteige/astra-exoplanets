# `bib296` — Portable Metadata-Only Prior-Art Audit Bundle (Kepler-296 / KOI-1422 / KIC 11497958)

## Contents
- `AUDIT_REPORT.md` — Full adversarial prior-art, stellar/host, TTV-confounder, alias, and limitation report (no discovery claim).
- `CHECKSUMS.sha256` — SHA-256 checksums for all scripts, raw JSON outputs, and markdown docs in `./bib296/`.
- `scripts/` — Reproducible, stdlib-only Python 3 scripts (run single-threaded with `PYTHONDONTWRITEBYTECODE=1`):
  - `audit_nea_exofop.py` — NEA TAP (`ps`, `keplernames`, 7 KOI tables, 4 TCE tables, `keplerstellar`, `toi`, aliases, nearby KOIs/planets).
  - `audit_exofop_simbad_vizier.py` — ExoFOP-TESS bulk TOI/CTOI CSVs + target JSON metadata.
  - `audit_literature_and_platforms.py` — arXiv API, OpenAlex API, and initial Skydex/Exofinder metadata scan.
  - `audit_platforms_and_catalogs.py` — Skydex (`sitemap.xml`, `macrogrants/skydex`), Exofinder (`colindm/exofinder`), Open Exoplanet Catalogue, Crossref.
  - `audit_simbad_exofop_details.py` — SIMBAD nearby 120" cone, ExoFOP nearby targets/filelist/changelog, VizieR CfA stellar/multiplicity queries.
  - `audit_simbad_bib_and_prior_art.py` — SIMBAD aliases/sixth-planet check, targeted VizieR prior-art & pre-Q13 TTV tables, Exoplanet.eu, H Company blog metadata.
  - `audit_key_papers_metadata.py` — SIMBAD abstracts for 41 key bibcodes + targeted VizieR stellar/binary/pre-Q13 TTV/Titius–Bode tables.
  - `audit_rotation_and_preq13.py` — Stellar rotation/spot-activity catalogs (`McQuillan 2013`, `Reinhold 2013`, `Walkowicz 2013`, `Mazeh 2015`, `Holczer 2015` rotation metadata), `Bovaird 2015`, `Coughlin 2014`, and additional arXiv abstracts.
  - `finalize_audit_bundle.py` — Sanitizes raw artifacts (removes bulk dumps & ensures strict Q13–Q17 blinding hygiene) and regenerates `CHECKSUMS.sha256`.
- `raw/` — Compact, sanitized JSON snapshots of metadata-only query outputs (zero light curves, images, spectra, RVs, individual transit times, or Q13–Q17 numerical transit/TTV measurements).

## Verification
```sh
cd ./bib296 && shasum -a 256 -c CHECKSUMS.sha256
```

## Runtime & Blinding Policy
- Single numerical thread (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`), `PYTHONDONTWRITEBYTECODE=1`, caches isolated to `./bib296/cache/`.
- Strictly metadata and published claims only; reserved Kepler Q13–Q17 numerical transit/TTV measurements and individual transit times are excluded.
