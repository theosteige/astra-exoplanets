# Kepler-1492 discovery-only variability checks

The 120.151941664 d clock failed its original search and the follow-up audit. These diagnostics use only the independent study's 13 existing discovery quarters for KIC 5780930. They give no new replication evidence. Each script imports the sibling relay directory, checks its initial allocation and exact discovery digests, and restricts the quarter list to 1, 3, 4, 5, 6, 7, 8, 10, 12, 13, 14, 15 and 17. None imports the held-out score or reads any held-out observations, of any instrument.

Use the sibling relay archive with its pinned Python environment. Under the default directory layout run the following from this directory. The LAST command compares the resulting bytes to the release.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -B activity.py
python -B stress.py
python -B aliases.py
shasum -a 256 -c SHA256SUMS
```

All fits hard-mask the 16.75255237 d planet's windows. Rotation fits additionally exclude centers within 1.5 trial durations of any 120.15194 d event. The long-period fit itself uses only seven previously known discovery windows. Positive flux losses denote dimming. PDC is Kepler's pipeline-corrected flux and SAP the simple aperture measurement with a catalog crowding correction.

- The proposed 17.12 d rotation and the exact seventh submultiple, 17.16456 d, have little power in three-hour binned discovery residuals after a quadratic trend removal per quarter. PDC Lomb–Scargle powers are 0.0003 and 0.0001, SAP 0.0033 and 0.0010. The strongest PDC peak is at 14.346 d with power 0.293. A secondary peak is at 14.133 d. The 17.12 and 17.16456 d two-harmonic quarter fits put only three of seven events on the faint half. Removing those slow trends changes PDC and SAP z by less than 0.04. Other strictly nonoverlapping windows on the shorter clocks have PDC z +0.50 and −0.62.
- Phase concentration is weak at the two dominant periods and 2P/17. It is larger at the secondary modulation near 7.018 d and at P/17 near 7.068 d. Fundamental phase vector lengths are 0.782 and 0.776 in PDC. Only one event falls on the faintest quartile of each fitted waveform. The seven-day models leave the long-clock PDC z near 8.5 and SAP z near 4.6. An extra-window transit search has PDC z −1.56 and −0.92 respectively.
- The alias diagnostic translates the entire observed event train at fixed spacing, preserving relative phases and comparing the maximum concentration over the eight periods and both channels on eligible seven-event windows. A 3.2% tail fraction is descriptive. Its 1,521 matched cells represent just 48 distinct sets of quarter and wrap indices with inverse concentration 18.6. Neither the periods nor the long clock were chosen independently, and the shifted fits still exclude the original event windows.
- All seven local profile depths increase in PDC relative to SAP, with a mean difference of 150.5 ppm. This can arise from conditioning on unusually high PDC values. For each event we move its center by whole cadences inside its own quarter with no original-window overlap and require the same coverage criterion. With random draws among the nearest 4% of PDC coefficients (at least 65 matches per quarter), 51% of sets increase at every event and 12.6% give at least this mean excess. The highest event in Q4 exceeds its entire comparison pool. The upper-4% comparison gives 69% and 28% respectively. Unconditioned results are inappropriate after the PDC search. None of these approximate checks reproduces the entire long-period search.

The strong rotational variability, timing pattern near 17 half-rotations and unequal SAP and PDC depths remain cautions. Removing low harmonics does not remove spot evolution or rule out instrumental and stellar explanations. This is a failed test and no candidate is promoted.
