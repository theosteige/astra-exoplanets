# Nearby dwarfs with complementary spectrographs

**No discovery passed.** The held-out velocity series were never opened. The three combinations were fixed in `YR_PLAN.md` before retrieval. This is an experiment-specific null result. It cannot rule out other planets or establish public novelty.

## What was measured

The archive returned all 379 allowed Wolf 359 SPIRou discovery headers. Seven had incompatible versions, leaving 90 nights. The visual CARMENES discovery series on Wolf 359, GJ 625 and HD 147379 retained 73, 30 and 168 nights. One Wolf 359 row and four HD 147379 rows failed physical validity checks. The 159 discovery HARPS-N dates on GJ 625 exactly matched the independent date-only preflight and provided 154 nights. Several series had previously been used in other searches. The earlier control Gl 436 series provided 20 nights after two version mismatches. All sources, weights and rejected observations are accounted for in `yields/results/quality.csv`.

The registered free-phase maximum Q was below six on every host. The red-noise solution moved to a different period in all three. Each search had at least one maximum-over-grid null giving tenfold adjusted p = 1. These are stress diagnostics from the planned family of ten directions, with no program-wide false-alarm claim.

| Host | Best period, d | Q | Red-noise peak, d | Q, red | Additional problems |
|---|---:|---:|---:|---:|---|
| Wolf 359 | 20.04716 | 3.09 | 5.19573 | 3.15 | Minimum stress z = 0.92 and failed leave-one-night test |
| GJ 625 | 72.93332 | 4.87 | 64.83449 | 4.39 | Inside the stellar rotation range, with negative transfer and stress scores |
| HD 147379 A | 190.83860 | 5.52 | 54.18277 | 3.23 | Implied circular minimum mass of 16 Earth masses, half-year alias, barycentric velocity Q = 7.88, sodium index Q = 4.89 |

GJ 625's highest adjusted p among nulls was 1 despite a minimum of 0.0293. On HD 147379 A that range spanned 0.00244 to 1. Selecting one favorable calibration would have been misleading.

## Controls and limits

The previously observed Gl 436 b control at the known phase returned signed z = 3.80. The earlier half of the GJ 625 b HARPS-N discovery series predicted a signed signal at z = 5.25, and the published HD 147379 b conjunction returned z = 7.52. The opposite directions give the corresponding negative values. These controls check the reductions and phase conventions, with shared observations and prior knowledge.

Paired injections on the actual residuals use 13 frequencies and four directions, then their sign opposites. A recovery requires the highest grid peak within half an independent frequency of the injected clock, Q at least six and signed z at least five. For 3 Earth masses the positive and opposite counts out of 52 each were 52 and 52 for Wolf 359, 37 and 30 for GJ 625, and 0 and 0 for HD 147379 A. At 1 Earth mass the same counts were 3 and 0, 0 and 0, and 0 and 0. These are ideal circular perturbations under the discovery projection only. They omit trial-wide significance, alias, exterior, activity, covariance and chronology checks. They do not measure the probability of detecting or validating any given planet.

## Reproduction and chronology

Run `python -B yr_replay.py --verify` from this package to verify the SHA-256 records and permitted inputs. Run `python -B yr_replay.py --local` to reproduce the 12 result tables and synthetic sign tests with networking disabled. Input product counts are 379 SPIRou, 286 visual, 159 HARPS-N and 112 earlier Gl 436 control, totalling 936. The residuals and manifest preserve the failed checks. The package excludes transient remote links and the raw duplicate header log.

The private history recorded date selections at f0a760b7, corrections at 15862aeb and 97244e79, then the discovery allocation at 566aa05b and its HARPS-N preflight at 4cdb3d71 on 14 December 2026. The science release began after both discovery seals and the disk pause. All 66 Wolf 359 MAROON-X arm records, 36 later GJ 625 records and 117 HD 147379 HARPS-N records remain untested. The 219 are record counts, including two arms per MAROON-X night. No independent confirmation or release of those data was attempted.
