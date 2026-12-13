# TOI-2215 release verification

**13 December 2026 UTC** · [Discovery note](../release/TOI-2215/TOI-2215.pdf) · [Reproduction guide](../release/TOI-2215/README.md) · [Recorded outputs](../provenance/TOI-2215/)

The additional 14.245-day signal is a **candidate for independent review**. This record verifies the analysis and export on the research machine. It cannot establish priority, identify an unseen host, measure an orbital mass or provide independent observations.

## What was checked

| Artifact | Identity |
| --- | --- |
| Private GitHub commit | [681659998ec28273bb825f2e584ccf1da415182c](https://github.com/theosteige/astra-exoplanets/commit/681659998ec28273bb825f2e584ccf1da415182c) |
| Git tree at `release/TOI-2215` | `a82bc11590be0975ea15605969f0f8c3d987f82a` |
| PDF SHA-256 | `b0edb302d221c9c392351147190b26b546423401fb3a08b3ad226d400b4544ed` |
| ZIP SHA-256 | `6b2da359412315db9ebc736a05d81c8f9dcf32b563c285f2ff673f21d126d87c` |

The repository was private at verification. The GitHub directory ID matched the local tree and the downloaded PDF was byte-identical to the copy in the ZIP. Two exports with fixed ZIP metadata were identical on Git 2.50.1. A different compression library may change ZIP bytes. Verify the [288 individual digests](../release/TOI-2215/SHA256SUMS) inside the archive. The [export checker](../tools/check_toi2215.py) checked all files against the reference, the run inventory, data for three interactive figures, document links, the twelve PDF pages and the numerical sensitivity table. In a disposable preliminary export, a one-byte change to a data table caused a checksum error.

## Clean numerical replay

Two isolated Python 3.12.13 environments used the release pins on macOS arm64 with Apple Clang 21. The source tree was omitted from the Python search path. The following commands refer to a fresh extraction and the appropriate interpreter from the [setup instructions](../release/TOI-2215/README.md).

```sh
python reproduce.py --verify-download --verify-pixels --full
python controls.py --verify-archive
python community/skydex/findings/code/tic-425561347-14d245/check.py
```

[The full replay](../provenance/TOI-2215/numerical.txt) ran from 23:36:57 to 23:39:56 UTC. It recovered the discovery grid period of 14.245071685 d. A separate four-sector fit returned 14.24514148 d. The retained simultaneous fit gives 14.24516767 d. These use different data or models. The prediction on Sector 13 gave joint log-likelihood gains of 12.59676 in simple aperture and 11.11374 in corrected flux. The two results reuse exposures.

* Five original light curves and four target pixel FITS files matched their SHA-256 values. The on-demand Sector 13 cutout had different bytes. The full replay verified all used fluxes, errors, quality flags and times. A [separate download](../provenance/TOI-2215/cutout.txt) reproduced the exact original hash after substituting the six historical FITS checksum cards in memory. Every other byte matched, including the entire data payload. Run `python tools/check_toi2215_cutout.py` from the repository root to repeat this additional check.
* The replay rebuilt all 12 aperture reductions, 62,208 retained posterior log densities with zero maximum difference, the 4,096-phase controls including every nonempty sector subset, the image and dwarf tests, the 55-cycle forecast, mass limits and stellar-orbit tests at both period choices.
* [All 65 QLP files](../provenance/TOI-2215/controls.txt) matched the archived export. The [Skydex check](../provenance/TOI-2215/skydex.txt) used five fresh downloads. Its stricter exclusion of overlapping events leaves eight usable visits. The joint model has nine. Neither draft has been sent. The new-CTOI parameter template still needs an eligible publication URL.

## Statistical replay

Use the separate TRICERATOPS 1.1.0 environment for these commands.

```sh
python camera.py
python rerun_tr.py
python rerun_tr.py --config outer_gaiaBad_tic_soar_1.5_9_1000000_5_258299 --seed 258299
```

The [camera replay](../provenance/TOI-2215/camera.txt) reproduced all 35 distinct field, aperture and host combinations. The main audit reconstructed 7,146 probability weights from recorded log evidences across 218 integrations and 45 model configurations. Two seeded integrations were also simulated afresh, one in the [adopted core](../provenance/TOI-2215/core.txt) and one in [extreme outer Joint C](../provenance/TOI-2215/extreme.txt). The standalone simulation prints **fractions**, while the note gives replicated means in **percent**.

All 154 custom-aperture runs outside the extreme Joint C exercise passed the project limits. Four of the 45 configuration means miss at least one limit. Those failures include the no-imaging case, two wide-aperture reductions dominated by the independently tested companion, and the extreme outer case with contradictory input brightness. See [the unmodified results](../release/TOI-2215/validation/summary.csv). These models do not include the probability of an instrumental false alarm across the survey. Some noise tests flag the event, and the nearest faint sources are not separately resolved in transit. A fresh resolved transit and precision velocities would be the most informative next observations.
