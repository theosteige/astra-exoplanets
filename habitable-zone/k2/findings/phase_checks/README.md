# Single-campaign K2 checks and prior reports

The 40 exploratory clocks in `trials.json` were selected before requesting a different reduction, with 10 per sign from each of the blocked and external samples. They cover 39 distinct EPIC identifiers. The SHA-256 of the clock list is `35b6aa03803f8e21ec9747ad168678fcf4e1d3188b9d8a4b824768aaa10004b8`. The code in `phase_ranges.py` validates HTTP byte ranges and offsets, requests only discovery rows with an additional 0.25-day buffer at each boundary of a blocked interval, then checks all returned times. The central rows were never requested in these alternate reductions. Stored receipts give the exact ranges and their checksums. The earlier K2SFF text export had been streamed with the withheld lines discarded by timestamp. All reductions share photons.

The PDCSAP results for fixed clocks and multiple quality and baseline choices are in `mast.csv` and `mast_events.csv`. Three adaptive EVEREST checks have archived provenance in `ever_receipts.json`. These data cannot support an independent recovery. This material is preserved as an audit trail. Re-running new tests on the two previously reported systems would not answer the novelty question.

Two public reports materially changed the decisions.

- EPIC 247458708, TIC 68573783, showed six discovery dimmings near 11.661 days in C13. An initial search of indexes alone missed the prior report. The full Skydex tree led to [Nick Benoit's PHANTOM candidate](https://doi.org/10.5281/zenodo.24897893) at 11.662 days. No additional measurements were opened once this record was identified.
- EPIC 234047086, TIC 75568623, showed an apparent 16.44214-day period. Six times the published 2.7403567-day period is 16.4421402 days. The phase agrees to about 14 minutes with BKJD 2824.17, as reported on pages 77–79 of the [public thesis](https://lnu.diva-portal.org/smash/get/diva2%3A1270701/FULLTEXT01.pdf). Campaign 111 stayed closed.

A catalog index miss is insufficient evidence of novelty. Search period multiples, alias EPIC and TIC numbers, community tags, uploaded files, repositories, preprints and theses before any independent test.
