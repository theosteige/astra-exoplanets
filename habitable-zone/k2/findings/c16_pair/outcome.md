# Both forecasts failed

The pre-retrieval registration was externally timestamped in private commit `8893351c763b7f846933639e955e245f4c6f26e5`, reported verified at 2026-12-14 00:01:15 UTC. The seal SHA-256 is `14c467d8001b5885b7697f8b354041468340b0c1b5d2c21b5c43df6828d83ec4`. The verified result JSON SHA-256 is `0cf08b26d8c61bb23f344978938d9688a66ed6c97eae0a875066af0ccdde4610`.

| EPIC | PDCSAP score | PDCSAP phase rank | SFF score | SFF phase rank | Decision |
| --- | ---: | ---: | ---: | ---: | --- |
| 211840179 | 0.30 | 0.3842 | −0.95 | 0.8140 | Miss |
| 211693763 | −3.65 | 0.9921 | −1.27 | 0.8644 | Miss |

All five predicted windows had sufficient support in both reductions. PDCSAP event scores were 0.26 and −0.46 for 211840179. They were 0.80, −5.68 and 0.26 for 211693763. A negative score indicates brightening. Static catalog checks and agreement between reductions in discovery do not compensate for these misses. Correlated scatter was appreciable in C16, so a miss cannot exclude every possible planet. Neither trial is advanced for external confirmation. TESS, the ExoFOP K2 upload payloads, ground-based exposures, RVs and K2 target-pixel files remained unopened here.

## Reproduction

```
python verify_c16_pair.py 14c467d8001b5885b7697f8b354041468340b0c1b5d2c21b5c43df6828d83ec4 --refit --retrieve
```

This command was rerun successfully using only the 66 files in the registration package, the outcome JSON and the cached raw inputs. It recomputes both forecasts and verifies the sealed decisions and data hashes.
