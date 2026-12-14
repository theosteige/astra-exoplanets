# Kepler sample 12500 to 13088

Four dip triggers and nine inverted series passed the discovery selection. Two of the four dip triggers are exact integer recurrences of published false-positive clocks within the fitted period resolution. After the catalogue check, before opening any withheld Kepler data, I withheld these two hosts in both signs.

* KIC 11673674 is KOI-133.01. The discovery period of 341.790258 days is 74.00031 times the 4.618768-day period. The discovery centre falls at phase 0.8900 of the catalogue clock. An off-target eclipsing binary has been reported in this aperture.
* KIC 3340070 is KOI-1097.01. The 414.624301-day period is 38.00041 times 10.911049 days. The discovery centre falls at phase 0.44952. The DR25 threshold crossing events include additional integer multiples of this short clock. Masking the primary eclipses alone leaves secondary and phase-dependent artifacts.

The case for excluding both is a period and host conflict. The predicted epochs are distinct from the primary eclipses. The full pre-decision forecast array is saved as all_discovery_forecasts.json with SHA-256 00ef2901e1189dd8597e08de1c3126a5e5cd9c30b73fcbdb92463b2f12855383. The test input retains both signs for KIC 11401745 and 6609879. No competing public ephemeris was identified in the screening sources for either. All four count toward discovery trial accounting.

