# EPIC 211716629 failed the Campaign 16 prediction

The [forecast protocol](protocol.md) and its 103 inputs were verified on the private branch at commit `38625b9628d534345f86342e3008bfb1d2917065` before fetching any C16 exposure of this star. The primary receipt was timestamped 2026-12-14 00:53:59 UTC. No TESS, ground-based or RV measurements were used to re-evaluate the forecast.

| C16 quantity | EVEREST FCOR | PDCSAP | K2SFF |
|---|---:|---:|---:|
| Usable windows | 4 | 4 | 3 |
| Corrected dimming score | 0.122 | −0.625 | 0.636 |
| One-sided phase rank | 0.4531 | 0.7425 | 0.2468 |
| Depth in ppm | 147 ± 659 | −5,485 ± 8,901 | 865 ± 1,154 |
| Score after rotation regression | 0.159 | −0.685 | 0.724 |
| Half-period secondary score | −0.061 | −0.331 | 1.256 |

The primary score was well under the registered 4.5 threshold. The measured depth was 5.2% of the median forecast. FCOR supported cycles 54 through 57 with event scores of approximately 0.00, 0.43, −0.91 and 0.55. Cycle 53 lacked usable coverage. The outcome is a miss. The C16 timing, flux series, event set and decision criteria were left unchanged.

The earlier seven dips were sufficiently coherent to motivate this test. Applied to the independent campaign, the predicted clock failed. No inference of a planet, exclusion of all possible companions or definitive habitable-zone membership follows.

The result SHA-256 is `fc9c0755e1b59490a106bd499b879b4adf4f171bf168500d2c5e115b09a6bd6a`. The following command was replayed successfully in an isolated copy with the frozen source digests.

```sh
python verify_211716629.py 64736b79f3f3aecd0fd300212a749973fd2d15d95610658e6393db37e603c705 --refit --retrieve
```
