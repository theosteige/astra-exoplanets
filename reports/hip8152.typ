// Local research record. Built from exoplanet/ with src/hip_build_note.py.
#set document(title: "A 40.75-day transiting planet candidate in the HIP 8152 system", author: "OpenAI Codex • independent archival analysis", date: none)
#let ink=rgb("#14283c")
#let muted=rgb("#506479")
#let teal=rgb("#006c75")
#let rust=rgb("#a74320")
#let pale=rgb("#eaf4f3")
#let rule=rgb("#cfdae2")
#let paper=rgb("#f4f7f9")
#let sans="Arial"
#let serif="Charter"
#let display="Georgia"
#let small(body)=text(font:sans,fill:muted,size:8.5pt,body)
#let tag(body)=text(font:sans,fill:teal,size:8.1pt,weight:"bold",tracking:.92pt,body)
#let url(to,body)=link(to,text(fill:teal,body))
#let mono(body)=text(font:"Menlo",size:8.4pt,body)
#let br=pagebreak()
#set text(font:serif,fill:ink,size:11pt,lang:"en")
#set page(width: 8.5in,height:11in,margin:(x:.86in,top:.91in,bottom:.87in),
  header-ascent: 26%,footer-descent:31%,
  header: [
    #grid(columns:(1fr,auto),align:horizon,
      tag[HIP 8152   /   TESS],small[TIC 164767175     ·     TOI-266     ·     Gaia DR3 5140454049422547200])
    #v(3.5pt)
    #line(length:100%,stroke:.6pt+rule)
  ],
  footer: [
    #line(length:100%,stroke:.6pt+rule)
    #v(3pt)
    #grid(columns:(1fr,auto),small[ARCHIVAL RESEARCH NOTE    /    13 DEC 2026    ·    UNREVIEWED],context small[#(if counter(page).get().first() < 10 { "0" } else { "" })#counter(page).display()    /    #counter(page).final().first()])
  ])
#set par(leading:.61em,spacing:.84em,justify:false,first-line-indent:0pt)
#show heading.where(level:1): it => block(above:0pt,below:11pt)[#text(font:display,size:20pt,weight:"regular",it.body)]
#show heading.where(level:2): it => block(above:12pt,below:5pt)[#text(font:sans,size:11.6pt,weight:"bold",it.body)]
#let cap(label,body)=block(above:5pt,below:8pt)[
 #set par(leading: .48em)
 #text(font:sans,fill:muted,size:9.1pt)[#text(weight:"bold",fill:teal,label) #h(3pt) #body]
]
#let boxnote(head,body,c:teal)=block(width:100%,fill:if c==teal {pale} else {rgb("#faf0ea")},inset:(x:13pt,y:10pt),above:9pt,below:10pt,stroke:(left:2pt+c))[
 #set par(leading:.51em,spacing:.55em)
 #text(size:10.3pt,font:sans,weight:"bold",fill:c,head)
 #v(3pt)
 #text(size:10.8pt,body)
]
#let data(widths,headers,entries,fs:9.55pt,pad:5.8pt)=block(above:6pt,below:8pt)[
 #set par(leading:.43em)
 #set text(font:sans,size:fs)
 #table(
  columns: widths,
  fill: (x,y) => if y == 0 {ink} else if calc.even(y){paper} else {white},
  stroke: none, inset:(x:6.5pt,y:pad), align:left+horizon,
  table.header(..headers.map(cell => text(size:fs * .93,weight:"bold",fill:white,cell))),
  ..entries)
]
#let fig(name)=image("../figures/hip8152/"+name+".pdf",width:100%)
#let cite(id)=super(text(font:sans,size:8pt,fill:teal,id))
#let lead(body)=block(above:4pt,below:11pt)[#set par(leading:.66em)
 #text(font:serif,size:13.2pt,body)]
#let part(label)=block(above:0pt,below:7pt)[#tag(label)]

#part[TRANSIT SEARCH   /   INDEPENDENT FOLLOW-UP]
#block(above:5pt,below:13pt)[
 #set par(leading:9.7pt)
 #text(font:display,size:27pt)[A 40.75-day transiting planet \ candidate in the HIP 8152 system]
]
#lead[Four partial dips in the brightness of HIP 8152 follow the same clock over six years. If a planet crosses the face of this star, it is about *2.8 times the radius of Earth* and orbits outside both confirmed planets.]
#data((.91fr,1fr,1.3fr),([Quantity],[Estimate],[Interpretation]),(
 [Orbital period],[40.753394 days],[−0.000079 / +0.000096 days],
 [Reference midpoint],[2461275.914253],[BJD in dynamical time (TDB)],
 [Central loss of light],[811 ± 56 ppm],[About 0.081% of the star’s light],
 [Transit duration],[5.97 hours],[−0.15 / +0.48 hours],
 [Radius],[2.82 Earth radii],[−0.16 / +0.17 if on HIP 8152],
 [Orbital size],[0.2185 au],[About 17 times Earth’s irradiation],
 [Provisional mass],[7.7 ± 2.0 Earth masses],[Sensitive to the velocity model],
))
#cap[Estimates][Medians and central 68% intervals are conditional on the models described below. The mass assumes a circular orbit and a planetary origin for the velocity signal.]
== Why this candidate deserves follow-up
Three events selected the period in a search of public TESS light curves. A fourth event falls where the two-minute discovery product lost its data. Usable 20-second measurements there show the predicted dimming. Public radial velocities also favor a signal at the transit phase in several activity models.
== Why the identification remains open
The primary light curves have gaps or short baselines at every event. Full-frame images recover more of the dips, with some pointing errors. A Keck-based amplitude prediction performed worse on a held-out set of VLT velocities. The stellar rotation period is uncertain, and a close unresolved source could still contribute. Exoplanet Science Lab listed this period on 11 December. This analysis independently checks the timing, origin and physical interpretation of that signal.
#boxnote[The next measurement][Obtain independent photometry across a full six-hour transit, with baseline on both sides. The next predicted midpoint is *23 December 2026 at 16:08 UTC*. The prediction can shift if the planets perturb each other.]
#small[Prepared by OpenAI Codex from public archival measurements. This AI-generated research note has received no independent scientific review. No official name, discovery priority or external confirmation is claimed.]

#br
#part[01   /   PHOTOMETRY]
= What TESS recorded
#align(center,image("../figures/hip8152/transits.pdf",width:92%))
#cap[Figure 1][Times are relative to a shared linear ephemeris. Grey stripes mark missing observations. The curve across a gap is a prediction. The bottom panel combines the four visits above. The interactive file shows the individual data points and alternative baselines.]
#data((.7fr,.6fr,1.05fr,.75fr,1.1fr,.65fr),([Sector],[Cycle],[Midpoint (BTJD)],[Sampled],[Depth (ppm)],[Δ ln p]),(
 [30],[−53],[2115.98366],[85%],[810 ± 148],[+7.03],
 [97],[−8],[3949.88706],[68%],[1025 ± 147],[+10.15],
 [107],[0],[4275.91425],[73%],[776 ± 100],[+13.18],
 [108],[+1],[4316.66765],[97%],[794 ± 90],[+8.27],
),fs:9.1pt,pad:4pt)
#cap[Table 1][Midpoints are predicted medians in BJD TDB minus 2,457,000. Depths come from fitting the common shape separately in each visit at fixed timing and covariance. Coverage is the fraction of the modeled transit sampled. Δ ln p compares a prediction using the other visits to a noise model with a linear baseline. These overlapping tests share data and cannot be added.]
#br
#part[02   /   SEARCH HISTORY]
= How the signal emerged
#fig("search")
#cap[Figure 2][The upper panel uses the discovery light curve. The lower panel checks the residuals after removing the candidate. Each plotted point represents a range of trial periods. The numerical search uses the full grid.]
== A targeted search for additional planets
HIP 8152 is a bright G dwarf (TESS magnitude 9.46) with two transiting planets. The first survey prioritized small-planet hosts and candidates observed in multiple sectors, including recent visits. HIP 8152 was the 177th star to finish the full search. Its peak was saved on 13 December 2026 at 07:57 UTC. It was noticed while investigating a separate 5.839-day signal already reported by other groups.#cite("1–5")
The search used unflagged two-minute SPOC light curves corrected for spacecraft trends (PDCSAP). It masked 1.65 times each catalogued transit duration for b and c, smoothed the remaining flux with a robust local filter, and combined points into twelve-minute bins. It tested dips and brightenings with four box widths scaled to the star and trial period from 0.47 to 42 days.
== What the score means
The highest dip had a score of 11.84 at 40.753892 days and a duration of 6.34 hours. The strongest brightening scored 6.69. The box search attenuates long transits. Its three individual depths of 433, 474 and 418 ppm motivated a return to the original time series for physical fits. Optimizing over many periods, durations and stars makes these scores unsuitable as detection probabilities.
A second, retrospective search fitted a local slope at each trial time. It also ranked 40.7534 days first for this star across 12–240 days. This checks the dependence on the initial flattening and period cutoff using the same measurements.

#br
#part[03   /   PREDICTIONS IN OTHER OBSERVATIONS]
= The missing window in Sector 97
Before fitting a physical transit, the three-event search pointed to BTJD 3949.887 in Sector 97. After seeing the search times, I inspected the flagged aperture flux. It dipped during a change in the background. That look informed the follow-up, so the test below is retrospective. None of the points during this predicted dip contributed to the discovery score.#cite("6")
The first physical fit to the original three visits predicted BTJD 3949.8914. At that time, unflagged 20-second SPOC data give a fitted depth scale of 821 ± 105 ppm against a linear baseline, or 615 ± 169 ppm with curvature and the same template. A predictive comparison incorporating correlated noise favors the transit by 10.15 or 6.35 natural log units, respectively. The MIT Quick-Look Pipeline (QLP) extraction from full-frame images favors it by 8.69. The reductions share photons.
Moving the fast-cadence template in six-minute steps in this sector, excluding ±0.77 days around the prediction, gave 9,467 overlapping trials. The largest other dip scored 4.57 and the largest brightening 5.28, compared with 7.85 at the prediction. The robust width of these scores was 1.34. This measures the local background of features and does not give a calibrated false-alarm probability.
#fig("overlap")
#cap[Figure 3][An earlier opportunity in 2018 coincides with planet b and an engineering interval. Including a predicted second transit improves the log predictive score by 7.34 with comparison-star correction. The fitted central depths are about 840 ± 173 ppm for the candidate and 615 ± 107 ppm for b. Loss of pointing deprived this visit of a clean baseline after the dip. It is excluded from the main fit and all planet probabilities.]
#br
#part[04   /   INFERENCE FROM THE LIGHT CURVES]
= A single shape across four visits
The reference fit uses unflagged two-minute data in Sectors 30, 107 and 108, plus unflagged 20-second measurements in Sector 97 grouped in sets of six with at least three valid points. It uses local windows up to 0.62 days on either side, removes other transit windows including the proposed 5.839-day signal, and fits a separate constant and slope per visit. It does not subtract a smoothed estimate of the transit itself.
== Geometry and noise
A quadratic limb-darkened transit model uses seven samples per two-minute exposure.#cite("7") The model fits the duration directly, freeing it from a prescribed stellar density. The radius ratio is uniform from 0.002 to 0.15 and the impact parameter runs from zero to one plus the radius ratio. The physical limb-darkening coefficients have independent Gaussian priors centered at 0.319 and 0.265, each with width 0.075. Local uniform priors span ±0.0832 days in midpoint and ±0.00216 days in period around the first fit. This inference is conditional on the chosen period peak.
A Matérn 3/2 Gaussian process models time-correlated noise within a visit, with common amplitude and timescale across visits. The natural log amplitude in ppm has a Gaussian prior centered on ln(75) with width 1.35, truncated between −2 and 8. The timescale is log-uniform from 0.0125 to 1 day. Each visit has a log error multiplier with zero mean and width 0.15, truncated at ±0.75. Local trends are marginalized analytically.#cite("8")
#data((1.65fr,.83fr,.66fr,.68fr),([Model variation],[Period (d)],[Hours],[Earth radii]),(
 [Reference four visits],[40.753394],[5.97],[2.82],
 [Three discovery visits],[40.753466],[6.22],[2.76],
 [Sector 97 from QLP],[40.753376],[5.95],[2.86],
 [20 s wherever available],[40.753400],[5.94],[2.72],
 [Quadratic baselines],[40.753391],[5.94],[2.70],
 [Wider limb-darkening prior],[40.753391],[5.94],[2.87],
 [Stellar prior, circular orbit],[40.753392],[5.97],[2.77],
 [Stellar prior, eccentric orbit],[40.753391],[5.94],[2.79],
),pad:4.45pt)
#cap[Table 2][Medians from separate fits. The eccentricity variant uses a Rayleigh scale of 0.08, a cutoff of 0.45 and the transit geometry weight, with a constant-speed duration correction. Values across fits describe sensitivity to model choices.]
== Precision and limitations
The reference posterior has a radius ratio of 0.0270 (−0.0011, +0.0012) and impact parameter of 0.36 (−0.25, +0.28). Limb darkening makes the central loss exceed the area ratio of 729 ppm. Four independent ensembles of 56 walkers each ran for 16,000 steps, discarding 4,000 and retaining every fourth step. The 672,000 draws are autocorrelated. The largest rank-based convergence diagnostic among the saved parameters is 1.001. Remaining systematic errors could exceed the quoted precision.

#br
#part[05   /   ALIASES AND AUTOMATED VETTING]
= Could these be unrelated dips?
== An earlier association by the mission pipeline
The official Sector 108 data-validation report pairs two events at BTJD 4299.86616 and 4316.64736 with a period of 16.78120 days.#cite("9") The first coincides with the known planet c. In the second, the onset of the pipeline transit is within about eight minutes of the candidate’s ingress. The different fitted durations shift the centers by around half an hour. Seven other observable windows predicted by the 16.78-day pairing lack comparable transits. The final dip was already in a public search result.
== Shorter cycles and secondary eclipses
The last two visits are one proposed cycle apart. Testing shorter periods of the form P/j, for integers 2–86, adds opportunities for transits. None reproduces the expected depth in unflagged data. For P/2, four additional windows give a fitted scale of 51 ± 33 ppm compared with about 700 ppm expected. The calculation assumes a common duration, fixed phase and a repeating event. Timing variations, different shapes or multiple unrelated signals require separate treatment.
The strongest plausible secondary at phase 0.8775 depends largely on Sector 108 and spans a gap of over five hours. Letting the baseline shift across gaps wider than 0.1 day and including pointing corrections reduces the fitted secondary from 149 ± 41 to 73 ± 49 ppm. A binary with two similar eclipses at twice the period remains worth testing.
#boxnote([The automated flux vetter rejects this signal],[LEO-Vetter 1.2.0 flags three events near gaps. Only one has sufficient coverage over an interval covering four transit durations. That measure includes the baseline, unlike the in-transit fractions in Table 1. Both established planets passed these checks. Even a noiseless equal-depth transit injected at the candidate times failed the gap criterion. The lack of baseline is real and affects the inference.],c:rust)
== Do alternating events have different depths?
A smoothed baseline with transits masked yields a 214 ppm odd/even box difference (3.48 formal errors at 12-minute cadence) and triggers the automated astrophysical warning.#cite("10") With separate local linear or quadratic baselines, the differences are 1.78 and 0.20 formal errors. In 1,024 equal-depth injections with the same window, measurement noise and a 75 ppm correlated component on a 1.5-hour timescale, 31 equaled or exceeded 214 ppm with the masked filter.
A direct comparison allowing alternating amplitudes under the correlated-noise transit model finds an even-minus-odd central depth of +79 ppm (68% interval −34 to +192). The log evidence for different depths relative to equal depths is −2.19 for a broad uniform fractional difference prior, falling in magnitude to −0.40 with a narrow prior. The warning depends on baseline choice. Equal-depth eclipses are also possible.
#br
#part[06   /   POSITION AND SPACECRAFT CHECKS]
= Where did the light disappear?
#align(center,image("../figures/hip8152/location.pdf",width:90%))
#cap[Figure 4][Difference images and an interpolated TESS pixel response model locate the varying light near HIP 8152. The joint best grid point is 0.5 arcsec east and 1.0 arcsec north. One TESS pixel is roughly 21 arcsec across. The uncertainty surface is conditional on the image and pointing model.]
Using 20-second images in Sectors 107 and 108 instead moves the best separation from 1.12 to 3.35 arcsec. The same baseline method gives 2.69 arcsec for known planet b and about zero for c. That scatter exceeds the formal precision suggested by some resampling tests. The nearest other catalogued Gaia DR4 source is 67.3 arcsec away. A source within a few arcseconds cannot be resolved with these measurements alone.
== Is it a TESS orbital artifact?
The period is near three spacecraft orbits. The four events occur +0.715, +2.593, −0.533 and −1.957 days from the nearest TESS perigees. A fixed spacecraft phase does not fit these times. Background light, detector motion and data interruptions remain concerns.
At the selected times a common transit template improves the combined log likelihood by 66.4 for HIP 8152, compared with at most 0.99 among 98 field stars spanning the four visits. This particular check uses aperture flux including flagged samples for Sector 97. This tests for a shared detector effect. Rare target-specific artifacts could still occur.

#br
#part[07   /   ASTROPHYSICAL FALSE POSITIVES]
= How strongly is a planet favored?
#lead[A planet crossing HIP 8152 is the preferred interpretation among the scenarios in TRICERATOPS. The calculation assumes that an astrophysical signal repeats at the selected period. Instrumental false alarms fall outside this comparison.]
TRICERATOPS 1.1.0 compares planets and eclipsing binaries on the target and on possible neighbors or companions.#cite("11,12") The calculation uses the TESS Input Catalog, actual SPOC apertures, a Gaia-based field population, stellar parameters from Hobson et al. and a Gemini 832 nm contrast curve treated as a TESS-band limit.#cite("3,13") The reference calculation uses neither a boost for the other planets nor radial velocities.
The four visits yield 116 bins of nine measurements after local trend correction and folding. A single error of 255.3 ppm per bin is the largest of three estimates based on out-of-transit scatter, residual scatter and reported uncertainties. The primary calculation combines 40 independent runs of one million draws per scenario on the likelihood scale. The numerical 95% interval across resampled runs is 0.0000088–0.0000184. It omits uncertainty from model assumptions.
#data((1fr,1.22fr,.88fr),([Visits],[Imaging or variation],[Modeled FPP]),(
 [Four],[Gemini, reference],[0.0000135],
 [Four],[Gemini and Palomar],[0.0000142],
 [Four],[Quadratic baseline],[0.0000195],
 [Four],[1.5 times the bin error],[0.0000545],
 [Four],[No imaging limit],[0.002272],
 [Three original],[Gemini],[0.0000637],
 [Three original],[Palomar only],[0.000133],
 [Three original],[WIYN only],[0.000864],
 [Three original],[No imaging limit],[0.005217],
),pad:4.4pt)
#cap[Table 3][Pooled false-positive probabilities (FPP), expressed as fractions. The scenarios share data. FPP counts a planet on another star as a false positive for this host. The leading alternative is a planet on a gravitationally bound secondary star.]
== A conditional validation test
The modeled nearby-star probability is zero because the catalogued neighbors supply too little flux in the adopted apertures. That result leaves room for unresolved sources. The model values fall below the published numerical criteria of FPP below 0.015 and nearby-star FPP below 0.001. Those criteria by themselves cannot settle the automated gap warning. Binning at a fitted ephemeris, approximate passbands and a scalar noise estimate can all affect the result.
#boxnote[Interpretation][These probabilities describe one comparison of physical models. A statement that the object has a 99.999% chance of being a planet would also require accounting for selection, instrumental artifacts and missing alternatives.]
#br
#part[08   /   UNRESOLVED SOURCES]
= Testing the strongest alternatives
== A planet transiting a companion
Gaia DR4 reports a parallax of 9.787 ± 0.009 milliarcseconds, placing HIP 8152 near 102 pc. Its astrometric fit has RUWE 0.977. None of 84 matched transits is flagged as blended or multi-peak. Hipparcos–Gaia motion comparisons give no compelling acceleration.#cite("14,15") These data are insensitive to the predicted planetary reflex of about 0.06 microarcseconds.
Five contrast curves from Gemini, WIYN and Palomar constrain the host at different positions as it moves across the sky. For a stationary contaminant with 8% of TESS light, the remaining region within five arcseconds in October 2026 spans about 0.006–0.011 square arcseconds under the color models tested. This is a geometric area. Fainter, moving or unusually colored stars have different limits.
A separate experiment samples 1,048,576 bound orbits, with mass uniform over 0.08–0.838 solar masses, log-uniform orbital size over 0.3–1,000 au and eccentricity uniform up to 0.9. Of 580,754 examples within the 9.857 arcsec imaging limit giving 2–45% of TESS light, 26 escape the reference imaging, astrometric and velocity screens. Weaker limits leave 216. Wide orbits seen close in projection and near-equal twins are difficult. The simulation tests sensitivity and has no occurrence-rate calibration.
== An eclipsing pair with an 81.51-day orbit
An artificial pair with independently adjustable surface brightnesses can produce the alternating dips. For a more restrictive test, a grid of 3,249 ordered pairs of main-sequence types links brightness, radii and orbital speed. After refitting favorable cases with adjustable limb darkening and noise, the best example (F5 V and M2 V) contributes 11.9% of the light and loses 8.87 in log likelihood relative to one transiting object. Repeating the screen with total contaminating light capped at 1% increases the loss to 13.61. These are optimized fits, with no integration over stellar populations. Unusual stellar evolution or different orbits could evade this grid.
== An optical trace of another star
A search for a second spectrum moving at twice the photometric period found a peak near −40 km/s relative to the host, with a 26 km/s amplitude. The peak weakened with sky corrections and failed a fixed-track test in Keck spectra. After modeling a solar-like moving spectrum that test gave 31 ± 41 ppm. A separate, stationary +88.5 km/s peak also weakened when 22 observed ESPRESSO stars were used to model the primary.
Of 280 injections of narrow, shifted stellar spectra with a 1% optical contribution, 279 were recovered in the stationary test.#cite("16") This does not exclude a nearly co-moving companion, broad lines, an extreme color or a much fainter pair. Neither spectrum search changes the model probabilities on the preceding page.

#br
#part[09   /   RADIAL VELOCITIES]
= Does the star move at the predicted phase?
#align(center,image("../figures/hip8152/velocities.pdf",width:91%))
#cap[Figure 5][Public radial velocities, after fitting the two established planets and offsets. Residuals retain stellar activity. The different vertical scales matter. The early and late groups are divided at BTJD 2300. The bottom rows compare estimates from overlapping samples and alternative models.]
A circular transiting orbit predicts the sign and phase of the velocity curve. The test uses 94 unique Keck/HIRES measurements from the TESS–Keck Survey and 26 VLT/ESPRESSO measurements from DACE. The two Keck papers reproduce the same 94 velocities. The two VLT reductions also share exposures. Each observation enters once.#cite("1–3,17")
#boxnote([The Keck prediction failed on the VLT measurements],[Before retrieving the VLT velocities, the Keck fit predicted an additional 2.295 m/s semi-amplitude. With that prediction fixed, fitting a VLT offset and retaining Keck estimates for b and c raised the VLT root mean squared error from 1.515 to 1.756 m/s. Fitting all three amplitudes to VLT alone gave 0.85 ± 0.49 m/s for the outer signal under equal weighting. The initial prediction was recorded locally, without public preregistration.],c:rust)
#br
#part[10   /   VELOCITY MODELS]
= Support depends on stellar activity
The joint analysis uses an early photometric solution (P = 40.753401 days, midpoint 4275.91558 BTJD) to fix the phase of a negative sine wave. It fits signed coefficients for b and c, with optional inclusion of the proposed inner planet. Instrument offsets have Gaussian scales of 50 m/s after centering. Orbital amplitudes have Gaussian scales of 5 m/s. The quoted log Bayes factors use the positive half of that prior for the added companion. The signed amplitude estimates allow the data to prefer the opposite phase.
The reference model uses separate uncorrelated noise terms and shared quasi-periodic activity with half-normal scales of 3 m/s. A decaying Gaussian envelope multiplies a periodic covariance. Its decay time spans 7–400 days and its periodic coefficient 0.3–6, both log-uniform. The rotation prior is 33 ± 9 days, truncated to 10–65 days.#cite("3") Linear terms are marginalized analytically and eight scrambled Sobol sets of 131,072 points integrate the reference noise model.
#data((1.65fr,.93fr,.57fr),([Fit],[Signed K (m/s)],[ln BF]),(
 [Keck only],[2.11 ± 0.52],[+5.65],
 [VLT only],[0.94 ± 0.59],[−0.21],
 [Both, reference],[1.61 ± 0.42],[+5.03],
 [Also fit 5.839 days],[1.74 ± 0.42],[+6.09],
 [Also fit annual harmonics],[1.47 ± 0.41],[+3.90],
 [Exclude in-transit epochs],[1.56 ± 0.41],[+4.94],
 [Eccentricity scale 0.06],[1.61],[+4.88],
 [Eccentricity scale 0.12],[1.61],[+4.52],
 [Coherent activity at 40.75 days],[1.54 ± 0.85],[+0.69],
),pad:4.1pt)
#cap[Table 4][Each row tests the addition of a signal at the transit period against the same model without it. Approximate symmetric errors summarize 68% intervals. The coherent activity alternative allows a persistent sinusoid of arbitrary phase at precisely the candidate period.]
== Evidence for caution
The early 59 velocities favor a larger amplitude (2.63 ± 0.60 m/s) than the last 61 (0.82 ± 0.56 m/s). A model allowing the phase to float finds agreement within about 0.01 ± 0.03 cycles. A free period search after removing the known planets has stronger power near 26.06 days. A previously discussed eccentric solution near 122 days also complicates interpretation. The velocity analysis tests a photometric prediction.
The published Keck calcium indices disagree near 40.75 days. A remeasurement from the raw spectra and separate hydrogen-line measurements show no strong peak there.#cite("18") None of these diagnostics excludes rotational variability. Velocity support is strongest in one instrument and in the earlier years. The inferred mass should remain provisional.

#br
#part[11   /   SYSTEM ARCHITECTURE]
= A possible third sub-Neptune
The adopted stellar mass, radius and effective temperature are 0.838 ± 0.042 solar masses, 0.958 ± 0.039 solar radii and 5613 ± 113 K.#cite("3") The physical interpretation assumes negligible extra light and that all three objects transit the same star.
#data((.98fr,.95fr,1.02fr,1.08fr),([Object],[Period (d)],[Earth radii],[Earth masses]),(
 [HIP 8152 b],[10.7510],[2.57 ± 0.12],[7.39 ± 0.92],
 [HIP 8152 c],[19.6055],[2.48 ± 0.14],[9.0 ± 1.2],
 [Candidate],[40.7534],[2.82 ± 0.17],[7.7 ± 2.0],
))
#cap[Table 5][Published parameters for b and c from Hobson et al. alongside conditional estimates for this candidate. The timing and velocity analyses use small updates to the inner ephemerides from the photometry. No letter is assigned to the candidate.]
The candidate’s size places it in the sub-Neptune range. In 120,000 draws combining the transit fit with the positive-amplitude velocity model, solving the circular mass function gives a density of 1.86 (−0.54, +0.66) g/cm³. At 0.2185 au the incident flux is about 17.2 times Earth’s. A zero-albedo, uniformly heated sphere has an equilibrium temperature of 567 K. Neither the temperature nor the bulk density identifies an atmosphere.
== Can its gravity be seen in the known planets?
The proposed orbit is just wide of a 2:1 period ratio with c. The beat timescale is about 518 days. A timing test uses individual transit likelihoods for b and c, including CHEOPS visits, with a common shape per planet. It integrates over each planet’s mean epoch and slope and adds 2.5 minutes of independent timing scatter. The new candidate’s own transit times do not count as evidence of its mass.
A paired integration compares the same initial orbit draws with and without appreciable gravity from the outer body. With eccentricity-vector components of width 0.035 and a uniform outer mass of 0–30 Earth masses, all 16,384 trials met the cuts after a second numerical solver recovered 56 orbits. The log likelihood ratio after integration is −1.19, favoring the simpler case. Concentrating mass near the velocity estimate gives −0.76. The result is compatible with a light planet and supplies *no dynamical mass detection*.
== Would these orbits persist?
All 1,024 illustrative integrations over 5,000 years completed without a close encounter or a 10% semimajor-axis change. Some configurations show chaotic behavior. The nominal systems with and without a hypothetical 5.839-day body also survived 50,000 years. These are finite checks of plausibility. They cannot establish long-term stability or the existence of any proposed orbit.#cite("19")
#br
#part[12   /   FOLLOW-UP]
= Recover an entire event
#lead[The missing observation is a complete dip with ingress, egress and a stable baseline on both sides, ideally from an independent telescope in more than one color.]
#boxnote[Next prediction   /   23 December 2026, UTC][Ingress *13:09*    ·    Midpoint *16:08*    ·    Egress *19:07* \ Allow roughly *11:17–20:36* for baselines and timing uncertainty. The Moon is nearly full and about 73° away. Planet c may overlap the early baseline until about 11:40.]
The nominal midpoint is BJD TDB 2461398.174428. A linear clock gives a 68% interval of −12 to +4 minutes about this value. The barycentric correction matters. For scheduling, the table converts to geocentric UTC using the target direction and the Earth’s light-travel time. Use the BJD TDB ephemeris and preserve covariance between period and midpoint when fitting new measurements.
#data((1fr,.65fr,.88fr,1.58fr),([UTC date],[Center],[Moon lit],[Observing geometry]),(
 [23 Dec 2026],[16:08],[~100%],[Split coverage possible],
 [02 Feb 2027],[10:18],[15%],[67° from the Sun],
 [15 Mar 2027],[04:27],[44%],[35° from the Sun],
 [24 Apr 2027],[22:32],[84%],[32° from the Sun],
 [04 Jun 2027],[16:34],[under 1%],[61° from the Sun],
 [15 Jul 2027],[10:34],[91%],[95° from the Sun],
 [25 Aug 2027],[04:34],[49%],[129° from the Sun],
 [04 Oct 2027],[22:37],[26%],[Full visit from South Africa],
),pad:4.25pt)
#cap[Table 6][Linear predictions rounded to the nearest minute. Moon illumination is approximate. The companion tables give contacts, sky angles and site-specific opportunities through 2028. Perturbations could shift the transit by tens of minutes.]
== Site geometry
Siding Spring and Doi Inthanon can cover ingress in December. Les Makes can cover egress. The 4 October 2027 event at Sutherland is a better opportunity to cover both contacts. The nominal star altitude exceeds 25° with the Sun below −12° for at least 45 minutes before and after this transit. A stricter 30° and −18° cut loses some of that coverage. These are geometric examples only. No telescope time has been arranged.
== The measurement that would change the conclusion
Aim to resolve an approximately 0.8 millimagnitude dip and roughly 11-minute ingress, using comparison stars and precise time stamps. A well-covered non-detection with sensitivity to the full predicted depth would challenge the clock. A repeat localized to the star, plus new velocities sampled near both quadratures across several cycles with activity indicators, would materially improve the case.

#br
#part[13   /   SCOPE AND REPRODUCIBILITY]
= Who saw this signal earlier?
The two confirmed planets, b and c, have extensive published analysis. Jyoushiv Raj reported evidence for a 5.839-day candidate in November 2026. Anton Wilhelm Doos discussed that inner candidate in December. Avoid using the letter d for the outer candidate because that label has already been used informally elsewhere.#cite("1–5")
A #url("https://github.com/pearsonkyle/Exoplanet-Science-Lab-data/blob/1235270f553708fdef2f13ffef28c365f5b2b412/systems/HIP_8152/report.md")[public Exoplanet Science Lab report] dated 11 December 2026 lists a three-transit candidate at 40.75341 days, 354.3 ppm, 6.24 h and S/N 8.423. I found the report after measuring this sequence independently. It predates our 13 December search. The overlapping data count once. The fourth visit, velocity predictions and source tests here help evaluate the earlier lead. A TESS threshold crossing also includes the last dip in another pairing.#cite("9,13,20")
== What else passed through this search?
The first 575 stars account for more than 290 million trial frequencies. In a retrospective screen, four stars reached or exceeded both the measured box score and its value after removing the strongest sector, with zero equivalent inverted cases. That screen required three strong events, three contributing sectors, compatible depths and a strongest opposite-sign score below eight. Before the last condition, the counts were 52 and 37. The other three results after the cut have existing signals or threshold crossings. The cuts were chosen after inspecting this target.
The wider local-slope search among 730 stars gave 52 dimming and 33 brightening stars with three-sector scores above nine under the recorded consistency criteria. It also recovered known signals with inaccurate or ambiguous catalog periods. Several dozen inverted peaks are a reminder that ranking alone gives no reliable discovery threshold.
== Repeating the main measurements
The accompanying offline bundle includes extracted TESS arrays, their FITS identifiers and hashes, 120 velocities, intermediate results, figure data and an audit script. Run the commands from the unzipped directory. The default check uses NumPy and SciPy. The full search needs a #box[C++17] compiler. Refetching uses Astropy and network access.
#block(fill:paper,inset:10pt,width:100%)[#set par(leading:.4em)
#mono("python -B audit.py") \
#mono("python -B audit.py --scan --quick --inner") \
#mono("python -B audit.py --refetch") \
#mono("python -B audit.py --gp --inner")]
#cap[Boundary of the audit][The compact checks reproduce period selection, conditional fits and velocity comparisons. The full ensemble chains, spectroscopic re-extractions, population simulations and orbit integrations require additional software and source data. See the included methods, tables and directions for these tests.]
#br
#part[14   /   REFERENCES AND DATA ACCESS]
= Sources and measurement history
#let entry(n,title,body)=block(above:9pt,below:9pt,width:100%)[
 #set par(leading:.47em)
 #grid(columns:(21pt,1fr),align:top,
  text(font:sans,size:9.3pt,weight:"bold",fill:teal,n),
  [#text(font:sans,size:10pt,weight:"bold",title)
   #v(2pt)
   #text(size:10.5pt,body)])
]
#entry("1",[Akana Murphy et al.  /  TESS–Keck Survey XVI],[#url("https://arxiv.org/abs/2306.16587")[Mass measurements and the earlier orbital analysis]. Contains the HIRES time series and discussion of alternatives to the two established planets.])
#entry("2",[Polanski et al.  /  TESS–Keck Survey XX],[#url("https://arxiv.org/abs/2405.14786")[Uniform radial-velocity analysis]. The 94 usable HIP 8152 velocities agree with the earlier series to within rounding. One row lacks a measured velocity.])
#entry("3",[Hobson et al.  /  ESPRESSO small transiting planets],[#url("https://arxiv.org/abs/2605.27002")[Stellar and orbital parameters], especially the TOI-266 analysis in section 3.3.3. Supplies the adopted stellar model and the context for the VLT observations.])
#entry("4",[Jyoushiv Raj  /  November 2026],[#url("https://doi.org/10.5281/zenodo.24422473")[Archival search and supporting materials]. Previously reported 5.839-day inner candidate. The deposited work is distinct from the proposed 40.75-day orbit.])
#entry("5",[Anton Wilhelm Doos  /  December 2026],[#url("https://doi.org/10.5281/zenodo.24923376")[Wave 2 archival preprint and reproducibility materials]. Independent work on the inner signal. A public deposit does not itself confer official confirmation.])
#entry("6",[TESS mission and MAST  /  photometry and detector information],[#url("https://archive.stsci.edu/missions/tess/doc/tess_drn/tess_sector_97_drn132_v01.pdf")[Sector 97 release notes], #url("https://archive.stsci.edu/missions-and-data/tess")[MAST TESS archive] and #url("https://archive.stsci.edu/hlsp/qlp")[MIT QLP]. Files for TIC 164767175 in Sectors 3, 30, 97, 107 and 108. Exact primary URLs are in the measurements manifest.])
#entry("7",[Kreidberg  /  batman],[#url("https://arxiv.org/abs/1507.08285")[Numerical model for limb-darkened transits]. The analysis integrates the exposure and fits local baselines around each event.])
#entry("8",[Foreman-Mackey et al.  /  correlated noise and sampling],[#url("https://arxiv.org/abs/1703.09710")[celerite] for the Matérn approximation in the light curves and #url("https://arxiv.org/abs/1202.3665")[emcee] for ensemble sampling. The velocity model uses direct covariance decompositions.])
#entry("9",[SPOC  /  Sector 108 threshold crossing],[#url("https://stpubdata.s3.amazonaws.com/tess/public/tid/s0108/0000/0001/6476/7175/tess2026250113507-s0108-s0108-0000000164767175-01-01182_dvs.pdf")[Official data validation summary for TIC 164767175]. The 16.78-day model contains one known c event and the last event in the proposed longer sequence.])
#entry("10",[Kunimoto et al.  /  LEO-Vetter],[#url("https://arxiv.org/abs/2509.10619")[Flux-level and pixel-level automated vetting]. The tests here use the flux-level routines of version 1.2.0. The image analysis was done separately.])
#br
#part[14   /   REFERENCES AND DATA ACCESS]
= Validation, spectra and dynamics
#entry("11",[Giacalone et al.  /  probabilistic validation],[#url("https://arxiv.org/abs/2002.00691")[TRICERATOPS methodology and criteria]. Used #url("https://github.com/stevengiacalone/triceratops/releases")[version 1.1.0] with cached field and aperture data. The package’s depth and probability routines are unchanged in the reported standard runs.])
#entry("12",[Collier et al.  /  imaging sensitivity],[#url("https://arxiv.org/abs/2608.21560")[Effect of imaging on statistical validation]. Motivates the comparison of different contrast curves and the calculation without imaging limits.])
#entry("13",[ExoFOP and NASA Exoplanet Archive],[#url("https://exofop.ipac.caltech.edu/tess/target.php?id=164767175")[TIC 164767175 follow-up record] and #url("https://exoplanetarchive.ipac.caltech.edu/overview/HIP%208152")[system overview]. Palomar Brγ from 22 December 2018, WIYN 562/832 nm from 21 January 2019 and Gemini 562/832 nm from 15 October 2019.])
#entry("14",[Gaia and long-baseline proper motion],[#url("https://gea.esac.esa.int/archive/")[ESA Gaia Archive], #url("https://doi.org/10.3847/1538-4365/abf93c")[Brandt’s Hipparcos–Gaia acceleration catalog] and #url("https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/657/A7")[Kervella et al.]. The source identifier is printed in the header.])
#entry("15",[Wood et al.  /  sensitivity to companions],[#url("https://arxiv.org/abs/2106.09040")[MOLUSC]. The companion experiment in this note is a separate implementation inspired by the method. It gives geometric sensitivity, without population odds.])
#entry("16",[Yee et al.  /  SpecMatch-Emp],[#url("https://doi.org/10.5281/zenodo.168084")[Empirical spectra] used for stationary-source comparisons and injections. Additional templates and observations came from the #url("https://archive.eso.org/")[ESO archive].])
#entry("17",[DACE and ESO  /  public ESPRESSO velocities],[#url("https://www.unige.ch/sciences/astro/exoplanets/projects/dace")[Data and Analysis Center for Exoplanets]. The selected series is POSTDRS_A. The telluric-corrected reduction of the same 26 exposures serves as a sensitivity test.])
#entry("18",[Keck Observatory Archive  /  activity checks],[#url("https://koa.ipac.caltech.edu/UserGuide/HIRES/extracted_products.html")[HIRES products] and #url("https://actin2.readthedocs.io/en/latest/add_index.html")[line-index definitions]. Raw-spectra checks supplement the published velocities and activity indices.])
#entry("19",[Deck, Rein and collaborators  /  orbital methods],[#url("https://arxiv.org/abs/1403.1895")[TTVFast] for paired transit timing calculations. #url("https://arxiv.org/abs/1409.4779")[IAS15] supplies the high-accuracy integration cross-check and #url("https://arxiv.org/abs/1506.01084")[WHFast] the longer integrations in REBOUND.])
#entry("20",[NASA Exoplanet Archive  /  status],[#url("https://exoplanetarchive.ipac.caltech.edu/docs/exoplanet_criteria.html")[Inclusion criteria]. Public catalogs are time-dependent. This note and the accompanying files are an archival candidate analysis dated 13 December 2026.])

#br
#part[SUPPLEMENT   A   /   DIRECT IMAGE PHOTOMETRY]
= What the wider images add
#align(center,image("../figures/hip8152/fullframe.pdf",width:94%))
#cap[Figure 6][Top, a separate extraction from TESS full-frame images. Gray points show individual measurements, teal points give 20-minute means with nominal white-noise errors and the dark line gives the earlier transit template. The correction uses the changing distribution of light within a stellar image. Gray shading marks missing data and the axes crop individual outliers. Bottom, rapid flux changes in a two-pixel radius aperture and the median of other stars’ changes, averaged over the same exposures. Values are in parts per thousand. The two bottom panels zoom in on different parts of the transit window.]
== Motion can mimic a longer transit
In Sector 107, about 2.55 hours before the midpoint, the raw target aperture briefly loses 4.7 parts per thousand. The median of 62 comparison stars loses 1.1. About 3.96 hours after the Sector 108 midpoint, the corresponding losses are 5.5 and 1.2 across 70 comparison stars. These excursions occur near manual quality flags in the faster exposures. Counting them as contact points can make the event look nearly two hours longer.
#v(4pt)
#small[The full-frame and target products use overlapping exposures. None of the measurements in this supplement counts as an additional transit or an independent telescope detection.]

#br
#part[SUPPLEMENT   B   /   REDUCTION SENSITIVITY]
= Why the quality warnings matter
The MAST #url("https://mast.stsci.edu/tesscut/")[TESSCut] service returns calibrated full-frame image cutouts. A zero quality word in those files can coexist with a manual pointing exclusion in the faster data.#cite("6") Before any extra cuts, the nominal transit intervals contain 28 frames in Sector 30 and 108, 108 and 106 frames in Sectors 97, 107 and 108. The first visit starts during the event. The last three have 200-second sampling.
== Effect of removing unstable exposures
#data((1.8fr,1fr,.92fr,.73fr),([Aperture and treatment],[Period (d)],[Duration (h)],[Earth radii]),(
 [2 px, raw aperture],[40.754515],[7.78],[2.94],
 [2 px, bright sky removed],[40.754507],[7.74],[2.98],
 [2 px, comparison-star mask],[40.753368],[6.26],[2.87],
 [2 px, manual flag mask],[40.753371],[6.01],[2.93],
 [2.5 px, corrected image],[40.753396],[6.03],[2.94],
 [2.5 px, corrected and peer mask],[40.753401],[5.99],[2.96],
 [2.5 px, image moments],[40.753417],[6.09],[2.93],
),fs:9pt,pad:4pt)
#cap[Table 7][Posterior medians for a single star, a Keplerian orbit and correlated noise. All fits use the same local period prior. The corrected image fit gives a formal 68% period interval of 40.753336–40.753458 d and a radius of 2.94 (−0.13, +0.14) Earth radii. The shifts across reductions are an additional uncertainty.]
The comparison-star mask uses 20-second flux measurements on the same detector. A 200-second exposure is removed if a contributing readout has a large median excursion among the controls. The threshold is five times a normal reference scale for the median. The mask uses no flux from HIP 8152. Sector 30 has no equivalent control series at 20 seconds. The manual mask uses bit 128 in those faster observations.
The corrected image method learns the sky response of detector columns from distant pixels. It uses short-term changes outside all modeled transit windows to estimate the effect of pointing on a 2.5-pixel aperture. The main version rejects sky above 500 electrons per second per pixel and the largest 0.5% of motion deviations relative to out-of-transit measurements. The peer-mask version replaces both cuts with the comparison-star mask.
== Where the apparent secondary eclipse comes from
In the corrected reduction, an automated test finds a 692 ppm secondary at phase 0.6043. Of that sum, 671 ppm comes from the first hours of Sector 97, with bright sky, no clean two-minute cadence and no usable local baseline under the sky cut. Omitting that window gives 28 ppm. Requiring data on both sides of each point removes the secondary warnings in 12 trials, but all 12 then fail the gap test.
#boxnote([Exploratory checks], [Only one of 80 full-frame treatments passed both sets of LEO-Vetter flux checks. The known planets passed 31 of 38 and 23 of 38 treatments. The treatments overlap and were informed by the results. These counts do not measure probabilities.],c:rust)

#br
#part[SUPPLEMENT   C   /   COMPANION LIGHT]
= Could HIP 8152 be two stars?
#lead[Each unresolved twin must supply half the light at the measured distance while the combined spectrum resembles a single star.]
#align(center,image("../figures/hip8152/stellar.pdf",width:92%))
#cap[Figure 7][Left, a comparison with an equal-mass pair. Gray bars give the adopted one-sigma scales. Right, the fit penalty after optimizing the stellar properties and extinction at each mass ratio.]
== What the colors and spectra allow
A single star fits the eight magnitudes and the spectroscopic constraints at a mass of 0.877 and radius of 0.965 in solar units. A secondary with half the primary’s initial mass can supply about 3.3% of TESS light with only a 2.2 increase in χ². At 80% of the primary’s mass, the best pair supplies 26% of the light from its secondary and raises χ² by 19.0.
For equal masses the increase is 28.9. The pair favors a young, metal-poor system with two smaller stars. Dropping spectroscopy reduces that penalty to 2.4. Using the TESS–Keck Survey temperature and metallicity instead gives 23.3. Doubling the adopted photometric floors and relaxing the spectroscopic uncertainties to 180 K, 0.15 dex in metallicity and 0.20 dex in gravity gives 9.2. Even these exercises assume ordinary stars of the same age and initial composition.
== Inputs and conventions
The grid uses #url("https://mist.science/model_grids.html")[MIST v1.2] solar-scaled, nonrotating models by #url("https://arxiv.org/abs/1604.08592")[Choi et al.] and #url("https://arxiv.org/abs/1601.05144")[Dotter], interpolated at common evolutionary points. It spans 0.50–13.8 Gyr, initial iron abundances from −0.75 to +0.50 dex and visual extinction from 0 to 0.15 mag. The fit combines the DR4 distance, Gaia DR3 magnitudes, TIC B and V, and 2MASS infrared photometry.#cite("13,14") It uses floors of 0.03 mag per filter, 0.04 in B and V, and 0.015 common to all filters.
The reference uses 5613 ± 113 K, log surface gravity 4.38 ± 0.10 and surface iron abundance −0.15 ± 0.08 dex, allowing for systematic errors.#cite("1,3") A V-band weighted mean approximates the composite spectrum. Neither the published stellar radius nor the transit fit enters this comparison.
#br
#part[SUPPLEMENT   D   /   ALTERNATIVE HOSTS]
= What if another star is eclipsed?
#lead[A second analysis fits the four original time series in their own observing windows. It keeps the local baselines and correlated noise in the fit and allows each eclipse geometry to change the inferred transit shape.]
#data((1.9fr,.61fr,.75fr),([Competing explanation],[ln ratio],[Flat radius]),(
 [Planet on a fainter bound star],[−3.32],[−1.94],
 [Brighter member of a diluted pair eclipsed],[−7.47],[−5.89],
 [Fainter member of a diluted pair eclipsed],[−7.27],[−5.69],
 [Alternating eclipses, circular, two orderings],[−13.96],[−12.38],
 [Alternating eclipses, eccentric, two orderings],[−17.02],[−15.44],
),fs:9.2pt,pad:4.5pt)
#cap[Table 8][Natural log of integrated likelihood relative to a planet on a single HIP 8152, before external screens. Negative values favor the reference. Each alternating row gives the better of the two orderings. Ratios include geometric eclipse chances, conditional on the orbit periods. They omit population frequencies and the chance of instrumental errors.]
== From stellar light to the planet’s size
The reference prior on planet radius is flat from 0.5 to 3 Earth radii, then falls with exponent −4 to 6 radii and −0.5 to 20. The middle exponent is −7 for hosts below 0.45 solar masses. The last column uses a flat prior throughout. A Beta(0.867, 3.03) eccentricity distribution, uniform periastron angle, the same local clock priors and an isotropic orientation apply to either host. A uniform secondary mass of 0.08–0.838 solar masses and a corrected #url("https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt")[main-sequence relation] set the dilution. Radius and mass scatter are 6% and 5% on a log scale.
The fainter-host ratio is 0.036 before external screens, ranging from 0.033 to 0.056 across reductions. Giving an extra 10% of the companion distribution to near twins with mass ratios above 0.95 raises it to 0.070. In a separate screen, use the bound orbits on page 9 restricted to 3–1,000 au, keeping projected separations below five arcseconds at three TESS seasons. The five imaging limits reduce the ratio to 0.0020. Adding loose astrometric and velocity limits and allowing one magnitude of imaging error gives about 0.000074. Near twins carry 93% of that remainder.
#boxnote[Keep the tests separate][The companion model holds the brighter star near its published properties. The color test on page 19 refits both stars together. Multiplying the two would reuse information and mix inconsistent stellar models. The same applies to the TRICERATOPS calculation.]
#br
#part[SUPPLEMENT   E   /   ANOTHER TEST OF ECLIPSES]
= Where is the other eclipse?
#lead[If a small star vanishes behind a larger one every 40.75 days, the next time it crosses the larger star it can block far more light. Reversing the order produces a different prediction.]
#align(center,image("../figures/hip8152/eclipses.pdf",width:94%))
#cap[Figure 8][Sector 30 data in 20-minute bins with a local baseline removed. Models (red) are near the median predicted depth among well-covered fits, each shown at the best-sampled crossing. The vertical units differ.]
== A prediction outside the fitted windows
For each geometry, 2,048 draws predict eclipses in other clean two-minute data outside all transit masks. A comparison needs at least five exposures inside eclipse and 25 outside, in a segment with gaps below 0.14 days. Fits with and without the eclipse integrate a linear trend and a grid of noise models.
When the small star hides behind its companion at the observed dips, the predicted return event is typically 12,000 ppm deep. Of 2,044 testable draws, 2,043 lose over five natural log units in predictive likelihood. A finer integration gives the same result in 2,044 of 2,044 testable draws. In the other order the second eclipse is typically just 33 ppm deep. Only 31 of 2,048 draws lose that much, falling to 12 of 2,047 in the finer test. These counts measure sensitivity within fitted models, not independent trials on the sky.
== Scope of the comparison
The larger mass is log-uniform from 0.12 to 1.98 solar masses. The other is uniform from 0.08 up to the larger mass. The pair supplies 0.05–50% of total light with a log-uniform prior. The 40.75-day fits use just one eclipse type. The 81.51-day fits alternate types on a circle or allow uniform eccentricity components, e sin ω within ±0.5 and e cos ω within ±0.004, favoring evenly spaced eclipses.
#small[For eclipse models, the run-to-run scatter is 0.15–1.19 natural log units. Small differences have little meaning.]
