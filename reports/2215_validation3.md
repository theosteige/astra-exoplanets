# Combined sensitivity checks for TOI-2215

2026-12-13 at 21:55 UTC. At this point, the search recovery and the pre-holdout check are reproducible and the core and outer single-change integrations are mostly complete. The wider default SPOC extraction has known nearby-probability exceptions, dominated by the independently resolved wide companion. Keep every configuration. Continue to report simple averages over independent runs and their dispersion, including maxima. Run counts describe Monte Carlo replications with the same data, never multiple observations.

Two further challenges for **each** aperture are warranted given the overlap of cycle 128 with the previously public 2.216-day signal, the exceptional S94 image and the residual uncertainty of the very faint Gaia sources.

* Remove S94 completely. Mask both earlier transits and retain the six other observed discovery events. Use the bright-neighbor assumptions (3.17 arcsec star T=17.4, northern source T=16.8), 0.5 mag weaker contrast constraints than the baseline, and 1.25 times the usual noise. In the wider extraction that inflation also compounds the already high nominal camera uncertainty. The aim is to explore several adverse choices together.
* Keep the seven discovery events. Use the same alternative contrast, the Gaia-based host estimate, inflated 1.25 times noise, and the quadratic baseline. Use the bright-neighbor assumptions throughout.
* As a separate nonphysical scenario, force both uncertain Gaia red magnitudes to be accurate (including a flux estimate based on a single RP observation, five magnitudes brighter than G) and combine the inferred magnitudes with deliberately mismatched stellar parameters and 50% extra noise. Test the envelope of code behavior. Measured G and zs fluxes and detector directions must be confronted separately. This experiment is intentionally inconsistent with the available photometry.

Use five replicates of 1,000,000 samples each per configuration and fixed seeds. Rebuild and report all six regardless of outcome. These experiments are data-informed sensitivity checks, without an independent timestamp. They do not amend the previous protocol.
