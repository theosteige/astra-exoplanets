// Standalone research note. Compile with python book.py.
#set document(title: "A 14.245-day transiting planet candidate around TOI-2215",
  author: "Astra archival search • AI-assisted research note",date:none)
#let ink=rgb("#152e43")
#let dim=rgb("#415b70")
#let sea=rgb("#006d70")
#let rust=rgb("#a04420")
#let pale=rgb("#e9f5f3")
#let sand=rgb("#fbf0e9")
#let rule=rgb("#cddde3")
#let mist=rgb("#f2f6f8")
#let sans="Arial"
#let serif="Charter"
#let display="Georgia"
#let mono="Menlo"
#let tiny(body)=text(font:sans,fill:dim,size:8.45pt,body)
#let tag(body,c:sea)=text(font:sans,size:8.15pt,weight:"bold",fill:c,tracking:.88pt,body)
#let key(body)=text(font:sans,size:9.85pt,weight:"bold",fill:ink,body)
#let url(to,body)=link(to,text(fill:sea,body))
#let fn(body)=text(font:mono,size:8.7pt,fill:dim,body)
#let new=pagebreak()
#set text(font:serif,size:11pt,fill:ink,lang:"en")
#let stats=json("evidence.json")
#set page(width:8.5in,height:11in,margin:(x:.84in,top:.92in,bottom:.86in),
 header-ascent:26%,footer-descent:30%,
 header:[
   #grid(columns:(1fr,auto),align:horizon,tag[TOI-2215    /    TESS],tiny[TIC 425561347     ·     Gaia DR4 6756796546685748864])
   #v(3.5pt)
   #line(length:100%,stroke:.65pt+rule)
 ],
 footer:[
   #line(length:100%,stroke:.65pt+rule)
   #v(3pt)
   #grid(columns:(1fr,auto),tiny[#(if stats.draft {"DRAFT"}else{"ASTRA"})   /   ARCHIVAL RESEARCH NOTE     ·     13 DEC 2026     ·     UNREVIEWED],
   context tiny[#(if counter(page).get().first() < 10 {"0"} else {""})#counter(page).display()   /   #counter(page).final().first()])
 ])
#set par(leading:.61em,spacing:.82em,justify:false,first-line-indent:0pt)
#show heading.where(level:1): h => block(above:0pt,below:10.5pt)[#text(font:display,weight:"regular",size:20.6pt,h.body)]
#show heading.where(level:2): h => block(above:11.7pt,below:4.8pt)[#text(font:sans,weight:"bold",size:11.2pt,h.body)]
#let cap(label,body)=block(above:4.8pt,below:8pt)[
 #set par(leading:.44em)
 #text(font:sans,fill:dim,size:9pt)[#text(fill:sea,weight:"bold",label) #h(3pt) #body]
]
#let note(head,body,c:sea)=block(width:100%,fill:if c==sea {pale} else {sand},inset:(x:12.5pt,y:10pt),above:9.5pt,below:9.5pt,stroke:(left:2pt+c))[
 #set par(leading:.52em,spacing:.52em)
 #text(font:sans,size:10.15pt,weight:"bold",fill:c,head)
 #v(3pt)
 #text(size:10.75pt,body)
]
#let data(widths,heads,entries,fs:9.55pt,pad:5.55pt)=block(above:6pt,below:7pt)[
 #set par(leading:.42em)
 #set text(font:sans,size:fs)
 #table(columns:widths,align:left+horizon,stroke:none,inset:(x:6pt,y:pad),
  fill:(x,y)=>if y==0{ink}else if calc.even(y){mist}else{white},
  table.header(..heads.map(v=>text(size:fs*.94,weight:"bold",fill:white,v))),
  ..entries)
]
#let fig(name)=image("figures/"+name+".svg",width:100%)
#let metric(value,label)=block[
 #text(font:display,weight:"regular",fill:sea,size:18pt,value)
 #v(2pt)
 #tiny(label)
]
#let label(name)=block(above:0pt,below:6pt,tag(name))
#let source(num,body)=block(above:5.6pt,below:5.6pt)[
 #set par(leading:.46em)
 #grid(columns:(24pt,1fr),tag(num),text(size:10.35pt,body))
]
#let cen=stats.core
#let ext=stats.outer

#label[TRANSITING PLANET CANDIDATE   /   RESEARCH NOTE]
#block(above:2pt,below:10pt)[
 #set par(leading:.28em)
 #text(font:display,size:26pt)[A 14.245-day transit signal #linebreak() around the K dwarf TOI-2215]
]
#text(size:12pt)[Seven dips in four TESS sectors predict two earlier dips in archival observations. The timing, shape and position favor an additional planet orbiting the bright star. The inferred size depends on that host assignment.]

#block(above:14pt,below:13pt)[
 #grid(columns:(1fr,1fr,1fr),gutter:9pt,
   metric([14.245168 d],[Orbital period   ·   ± 0.000025 d]),
   metric([2.62 Earth radii],[Estimated radius   ·   −0.19 / +0.21]),
   metric([3.46 hours],[Total duration   ·   −0.09 / +0.08 h]))
]
#fig("folded")
#cap([Fig. 1],[Corrected flux in 30-minute bins centered on the four-sector prediction. Left, the discovery observations. Right, Sector 13, withheld from the search and timing fit. Shading marks the predicted interval. Curves show the discovery profile. Each dot combines exposures with local baselines.])

== What the evidence supports
TESS observed nine usable events from 2019 to 2025. They follow a different period from the previously reported 5.777-day and 2.216-day signals on this star. The search for earlier reports found neither a catalog entry nor a public claim for this 14.245-day signal as of 13 December 2026.

With the measured SOAR imaging limits, the small-aperture TRICERATOPS runs give mean false-positive probability #cen.fpp and nearby-source probability #cen.nfpp. The second extraction gives #ext.fpp and #ext.nfpp. The limitations of those estimates matter as much as the numbers.

#note([Status   /   Candidate for independent review],[Two wider-aperture tests and one extreme neighbor model exceed the nearby-source limit. Images disfavor the sources involved. Some automated noise checks flag the signal. A resolved transit, a mass measurement and an official designation remain outstanding.],c:rust)


#new
#label[01   /   DISCOVERY AND RECOVERY]
= Two earlier transits at the predicted times
A search across 8,103 preprocessed TESS targets looked for repeated dips in different sectors. It also scored brightenings as a control. For TIC 425561347, an 8-minute period grid and 12-minute time grid selected a 2.3-hour box with period 14.245071685 days. The rank statistic of 9.518 served only to select events for inspection. Six of seven windows exceeded three local standard errors in the initial screen.

The four discovery sectors gave a refined prediction of 14.24515433 ± 0.000028 days and midpoint BTJD 2044.13907 ± 0.00293. An initial coarse prediction preceded retrieval of Sector 13. Its output was on disk before refinement. The refined prediction was saved before examining those measurements. Both tests share the same two events. This sequence is documented locally without an external timestamp.

#fig("epochs")
#cap([Fig. 2],[One fitted depth per visit in parts per million (ppm), with local one-standard-error intervals. The dashed line marks the four-sector model depth. Asterisks identify overlaps with the previously reported signals at cycles −27 and 128. Dates use barycentric dynamical time.])

== What Sector 13 contributed
The Quick-Look Pipeline recorded both predicted windows at 30-minute cadence. A shared set of 2,048 discovery-only model draws predicted both events. The comparison with a model containing only the previously reported signals gave the following gains in predictive log likelihood.

#data((1.65fr,1fr,1fr,1fr),([Sector 13 series],[Cycle −27],[Cycle −26],[Joint]),(
 [Simple aperture],[+6.40],[+6.17],[+12.60],
 [Corrected],[+6.06],[+5.01],[+11.11]),pad:4.8pt)
The joint calculation averages over shared parameters after combining the visits. The two flux products use the same photons. Their scores cannot be added. The second held-out transit has no overlap with either previously reported signal.
#new
#label[02   /   FALSE ALARMS]
= Could stellar variability mimic the dips?
Gaia reports 9.23-day rotation. TESS shows power near 4.7 days, about a third of the candidate period. A Gaussian process fitted each sector with both prior signals modeled and the proposed transit left in.

#fig("phase")
#cap([Fig. 3],[A fixed waveform at 4,096 trial phases. The score is fitted depth divided by conditional error. Comparable controls are more than 1.5 transit durations from the prediction and have at least half its information. The scores are correlated and apply at the selected period.])

== A test against shifts in time
Corrected flux gives 1,173 ± 113 ppm at the prediction, a local score of 10.40. Among 3,967 comparable shifts the strongest dip scores 3.38 and the strongest brightening 3.55. Discovery and archive scores are 8.66 and 5.87. In both reductions the dip exceeds controls of either sign in all ten three-sector combinations. Three single sectors fail in corrected flux.

After transit subtraction and independent sector shifts, 5 of 4,096 searches matched rank and recurrence. One also passed depth and omission tests. Keeping the transit gave 15 and 5. We chose these rules after selection.

== Did other stars dim at the same times?
Fitting both prior signals in Sector 13 gives a mean corrected dip of 863 ppm. No deeper mean dip appeared among 64 detector controls. Two brightened more. In the largest aperture one control dipped more. None of 364 shifted pairs went deeper in any of four series. Exposures overlap.

== Where automated vetting disagrees
#url("https://doi.org/10.3847/1538-3881/ae070a")[LEO-Vetter] flags weak, uneven or non-unique events. With a rotation model and no transit masking, corrected flux fails its five-sector false-alarm tests. Simple-aperture flux passes. Both pass the binary checks.

#note([A limit on the interpretation],[Of 5,238 stars with ≥4 sectors, 34 reached this rank in dips and 19 in brightenings. Pages 8–9 omit survey selection and instrumental false alarms.],c:rust)


#new
#label[03   /   PHYSICAL FIT]
= What the light curve implies
The star is at right ascension 286.073116° and declination −32.354282° (Gaia DR4, reference epoch 2017.5). Its parallax is 14.089 ± 0.009 milliarcseconds, about 71 parsecs by simple inversion. The TESS magnitude is 9.98. The assumed effective temperature is 4,792 K.

#note([Linear ephemeris for the proposed transit],[Midpoint in BJD#sub[TDB] = 2459044.13866 + 14.24516767 × E, where E is an integer. The reference epoch is the first usable Sector 27 transit. BTJD subtracts 2,457,000 days. For scheduling, propagate the joint epoch and period samples.])

#data((1.62fr,1.12fr,1.16fr,1.08fr),([Parameter],[Median],[− / + error],[Unit]),(
 [Period],[14.245168],[0.000025 each],[days],
 [Midpoint at E = 0],[2044.13866],[0.00241 / 0.00219],[BTJD],
 [Radius ratio],[0.03321],[0.00177 / 0.00169],[fraction],
 [Impact parameter],[0.249],[0.168 / 0.178],[stellar radii],
 [Inclination],[89.55],[0.33 / 0.31],[degrees],
 [Model depth],[1,284],[131 / 135],[ppm],
 [Total duration],[3.459],[0.086 / 0.082],[hours],
 [Ingress duration],[7.14],[0.60 / 1.11],[minutes],
 [Semimajor axis],[0.1056],[0.0039 / 0.0035],[au],
 [Planet radius],[2.62],[0.19 / 0.21],[Earth radii]),pad:4.45pt)
#cap([Table 1],[Marginal medians with distances to the 16th and 84th percentiles. Values assume the transit is on TIC 425561347. The fitted mid-transit depth includes the effect of limb darkening.])

== How the model was fitted
The simultaneous fit includes the two reported signals at 5.777202 and 2.216137 days. A common star has Gaussian priors of 0.770 ± 0.088 solar masses and 0.730 ± 0.052 solar radii. The quadratic limb-darkening coefficients have means 0.458 and 0.184, each with width 0.08 and physical restrictions. Sector 13 has a free multiplicative depth scale with log width 0.21.

The primary fit uses a rotation-plus-correlated-noise model per sector with fixed nuisance estimates. Eccentricity-vector components have Gaussian width 0.055, with transit weighting and eccentricity below 0.65. Four 72-walker ensembles gave 62,208 retained states. Split-chain diagnostics for period, epoch, duration and radius are below 1.003. These states are correlated.

== Sensitivity to the assumptions
A circular orbit, broader eccentricity prior, free duration, revised stellar priors, alternative flux reduction, different masking and removal of Sector 94 give median radii from 2.59 to 2.73 Earth radii. The period shifts by less than one second among these medians. Dilution by an unseen host could change the inferred size substantially.
#new
#label[04   /   SOURCE LOCALIZATION]
= Which star lost the light?
TIC 425561258 is just 0.22 TESS magnitudes fainter and 62.61 arcseconds away, about three pixels. Large apertures centered on this likely comoving star also show a dip.

#fig("location")
#cap([Fig. 4],[Left, missing light (dot) with 68% and 95% Gaussian reference contours. The star marks the target and the cross omits Sector 94. Right, depths on both bright stars. PRF denotes pixel response function.])

== Where the pixels point
With local trends, overlaps and available pointing corrections, the lost light falls 0.49 ± 0.96 arcseconds west and 0.74 ± 0.91 south of the target. Errors use 48-minute blocks and omit absolute calibration uncertainty. Dropping Sector 94 gives 0.38 ± 1.02 west and 0.30 ± 0.97 south.

The final visit, during a field disturbance and the 2.216-day signal, gives an outlying position about 10 arcseconds west and 14 south. A second predicted event in Sector 94 had bad-calibration flags on all 107 in-transit samples and contributes no evidence.

== A separate telescope tests the wide companion
Near mid-transit on 25 August 2020, SkyMapper measured companion losses of 0.27%, 0.02% and −0.46% in r, i and z against eight isolated references per filter. Across-date scatter was 0.66–0.97%. The wide pipeline aperture would require a 7.06% eclipse on this star.

#note([What these images can resolve],[The four-source fit gives 1,287 ± 63 ppm on the target and −92 ± 72 ppm on the companion. SkyMapper disfavors a deep eclipse there. It cannot measure the target’s 0.13% transit.])


#new
#label[05   /   FAINT NEIGHBORS]
= How close could a contaminant be?
The two closest catalog sources are 3.17 and 3.53 arcseconds from the target, far inside a TESS pixel. Three tests constrain them. A contaminant must be bright enough to remove the observed light, reproduce the transit shape, and put the deficit at the measured position.

#data((1.12fr,1.48fr,.82fr,.94fr,1.09fr),([Distance],[Source],[Gaia G],[T model],[Image cost]),(
 [3.17″ SE],[Gaia …9632128],[20.48],[19.20],[10.77],
 [3.53″ N],[TIC 1826535286],[18.56],[17.51],[18.13],
 [7.03″ SE],[TIC 1826535285],[19.32],[18.76],[50.01],
 [7.60″ SE],[TIC 1826535271],[17.45],[16.96],[59.54],
 [9.02″ SE],[TIC 425561332],[14.74],[14.02],[65.59],
 [62.61″ SW],[TIC 425561258],[10.86],[10.19],[370.11]),pad:4.5pt)
#cap([Table 2],[T model gives the nominal TESS magnitude, including assumed values for faint stars. The image cost is the loss of profile log likelihood relative to the target at fixed position and diagonal pixel weights. It ranks possible hosts. Residuals are correlated, so these costs have no direct probability interpretation.])

== Can either source supply the missing light?
At the SE star’s measured G contrast, the brightest of 1,428 trial spectra supplies about 586 ppm in TESS. A total eclipse would fall short. Its very bright catalog red magnitude comes from one RP observation. The second star, to the north, has 662 ppm of the primary’s G flux. Of the same 1,428 models, 650 could supply 1,256 ppm in TESS. Every one of those predicts at least 1,704 ppm in both red filter approximations.

Differential fits to 25 archival LCO image pairs in the zs band give 306 ± 68 ppm SE and 630 ± 177 ppm north. A similar-offset source near the reference star complicates the northern measurement. Changing the fitted basis or dropping a camera gives estimates as high as 1,210 ppm there. Artificial sources recover well at the catalog position, but a shift of 0.33 pixels in each axis can strongly bias the fit.

== Are the shape and direction consistent?
A primary eclipse on a star supplying only 0.6% of the total light loses at least 10.98 log-likelihood units across three reductions, allowing limb darkening and geometry to vary. This test does not exclude a faint object passing behind a larger star.

For simulated equal-strength losses at the SE and N positions, 2.51% and 1.09% of off-time trials yielded directional scores as low as observed. With a quadratic baseline and extra sky term the fractions rise to 6.82% and 2.66%. These reuse windows. Together the flux, shape and location tests disfavor both sources. No resolved transit observation isolates these stars individually.
#new
#label[06   /   TESTING THE NORTHERN STAR]
= Could the reference star hide an eclipse?
Both bright stars have faint neighbors to the north. When the images are aligned, the faint sources almost coincide. Subtracting one image from the other can conceal light.

#fig("contrasts")
#cap([Fig. 5],[Left, three halo models give the northern flux relative to each bright star. Dots mark free fits. Shading spans the broad dwarf range at the reference. Right, maximum eclipse against the fitted TESS depth (orange, central 68%).])

== Two faint stars fitted together
Fitting 25 pairs together gives 633 ± 177 ppm north and 465 ppm at the reference (correlation 0.95). Hiding 1,704 ppm requires 1,516 ppm at the reference. The broad dwarf grid allows 710 ppm.

Correcting scale and rotation moves the sources by ≤ 0.013 pixel. Shifting each position by up to 0.10 pixel per axis gives at most 1,316 ppm. At 0.20 pixel one fit reaches 2,093 ppm. Rotated controls scatter by up to 326 ppm, exceeding the formal error.

== How much light could a pair of dwarfs remove?
With parallax 0.56 ± 0.27 mas, allowing 3σ plus 0.10 mas gives a faint limit of absolute G = 9.4. The #url("https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt")[2022 dwarf sequence] of #url("https://arxiv.org/abs/1307.2657")[Pecaut and Mamajek] supplies 64 templates. The #url("https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr=286.073115744%20-32.354282196%20equ%20J2000")[IRSA dust map] gives E(B−V) ≈ 0.095 mag. We allow up to 0.5 mag of visual extinction in the colors and ignore it in the luminosity cut to admit fainter stars.

The broad grid allows ±0.5 mag in luminosity and ±15% in radius. At twice the mean surface brightness the largest loss is 998 ppm. The severe grid reaches the depth with 5σ parallax tolerance, up to 1.5 mag of extinction, ±0.10 mag in G, ±0.75 mag in luminosity and ±20% in radius.

#note([Scope of the exclusion],[An ordinary eclipsing pair is disfavored. Unusual stars or biased astrometry remain possible. This test leaves the TRICERATOPS probabilities unchanged.])
#new
#label[07   /   STATISTICAL VALIDATION]
= A conditional probability test
#url("https://arxiv.org/abs/2002.00691")[TRICERATOPS] compares planetary and astrophysical false-positive explanations. FPP is the probability outside the package’s on-target planet scenarios. NFPP is the subset assigned to nearby catalog stars. The project requires FPP below 1% and NFPP below 0.1%. These criteria are stricter in FPP than the published 1.5% and 0.1% criteria for short-cadence data. #url("https://exoplanetarchive.ipac.caltech.edu/docs/exoplanet_criteria.html")[Archive inclusion] also requires peer review and acceptance for publication.

== The primary and alternative extractions
A radius of 1.25 pixels defines the core aperture. A second aperture uses a radius of 1.85 pixels, excluding pixels within 2.85 pixels of the wide companion. Both use measured pixel counts in the four discovery sectors only, normalized to the camera response of the target. Earlier signals are subtracted. Outside-transit points constrain pointing and local trends. Sector 13 stays outside this comparison.

#data((1.51fr,1fr,1fr,1fr,1fr),([Extraction],[Runs],[Noise],[FPP],[NFPP]),(
 [Core],[8 × 1.5 M],[264 ppm],[#cen.fpp],[#cen.nfpp],
 [Outer],[6 × 1.5 M],[418 ppm],[#ext.fpp],[#ext.nfpp],
 [SPOC standard],[8 × 1.5 M],[225 ppm],[0.0798%],[0.0167%],
 [SPOC quadratic],[4 × 1.25 M],[#stats.quadnoise],[0.334%],[0.287%],
 [SPOC noise × 1.5],[4 × 1.25 M],[337 ppm],[0.203%],[0.137%],
 [SPOC, no imaging],[5 × 1.25 M],[225 ppm],[1.317%],[0.0163%]),fs:9.25pt,pad:4.6pt)
#cap([Table 3],[Mean of seeded integrations using version 1.1.0. M denotes one million Monte Carlo draws per run. The uncertainty per time bin is the largest of propagated noise, residual scatter and out-of-transit scatter. The core FPP has run-to-run standard deviation #cen.fpp_std and the outer FPP #ext.fpp_std.])

== Why the wider aperture matters
Two SPOC variants breach the nearby limit. Over 99.9% of the nearby probability there belongs to TIC 425561258, the star tested on page 5. Its predicted contribution depends on the camera model. The package’s Gaussian approximation gives a different leakage fraction from the measured profiles. The custom aperture tests were designed after seeing these failures.

As a sensitivity check, retaining one quarter of this star’s scenario weight and renormalizing gives a maximum nearby probability of 0.09045% across those two tests. This is a hypothetical reweighting. It does not replace the raw results. No neighbor has been manually removed to obtain the reported aperture probabilities.

#note([The imaging dependence is real],[Without the observed SOAR contrast curve, the larger no-imaging experiment fails the FPP limit. The conclusion depends on the imaging, its passband conversion and assumptions about unresolved stars.],c:rust)
#new
#label[08   /   SENSITIVITY]
= How the probabilities change
Each pair uses the actual pixels selected in the two custom apertures. Entries are mean probabilities in percent. The field includes the nearest Gaia-only source. Unmodified TRICERATOPS routines calculate required eclipse depths and scenario probabilities with the dilution-corrected setting and the archived Gaia background population.

#data((1.87fr,.87fr,1.06fr,.88fr,1.05fr),([Change from adopted model],[Core FPP],[Core NFPP],[Outer FPP],[Outer NFPP]),stats.table,fs:8.95pt,pad:4.05pt)
#cap([Table 4],[The first row has eight and six runs. Each remaining cell summarizes five one-million-draw runs. The table reports sensitivity to assumptions on shared observations. The probability thresholds are 1% and 0.1%, respectively.])

== Model variations
The smaller and larger host cases use mass and radius pairs (0.69, 0.680) and (0.85, 0.782) in solar units. The Gaia-based alternative uses (0.78, 0.750). The brighter neighbor case assumes T = 17.4 and 16.8. The red catalog case uses T = 15.325 and 16.29, including the single RP measurement. A further mismatch keeps the extreme brightness but changes the assumed stellar properties.

Joint A masks the two earlier periods and removes Sector 94. Joint B uses a quadratic baseline and the Gaia-based star. Both brighten the neighbors, weaken the contrast curve by another 0.5 mag and increase the noise by 25%. Joint C adds 50% noise to the mismatched case. It assumes 7,258 ppm of TESS flux relative to the target at the SE star, 12.4 times the maximum on the spectral grid.

#note([Across the two custom apertures],[Excluding Joint C, the largest single-run FPP is #stats.physical.high and the largest single-run NFPP is #stats.physical.near across #stats.physical.runs integrations. #stats.verdict])


#new
#label[09   /   ECLIPSING BINARIES AND MASS LIMITS]
= What the velocity data can exclude
A stellar companion in a two-week orbit would usually produce much larger velocity changes than a planet of this radius. The available spectra test that explanation on the bright target. They lack the precision and sampling needed to detect the expected motion of a small planet.

== Timing and eclipse tests
At the four-sector prediction, the locally corrected odd and even transit depths are 1,178 ± 98 and 1,279 ± 163 ppm. Their difference is 0.53 combined standard errors. Excluding both overlaps gives 1,236 ± 89 ppm. A 20-second extraction in Sectors 67, 92 and 94 gives 1,159 ± 92 ppm over five visits. It shares the underlying observations with the two-minute data.

The full-sector model finds a secondary depth of −53 ± 109 ppm at half phase after removing the primary. Extra identical transits at divisors 2 through 24 of the period are strongly disfavored. A secondary in an eccentric binary can occur at a different phase or escape detection.

== A null velocity measurement
Gaia provides 21 usable velocities. Three CHIRON spectra from 10 June 2021 and one from 23 March 2023 give a night-to-night difference of +12 ± 21 m/s by resampling spectral orders. Atmospheric lines show shifts approaching 100 m/s. The uncertainty from orders alone understates the possible instrumental error.

#data((2.5fr,1.12fr,1.2fr),([Velocity model],[Added floor],[95% ceiling]),(
 [Gaia alone],[—],[7.00 Jupiter masses],
 [Gaia and CHIRON],[0.10 km/s],[2.01 Jupiter masses],
 [Gaia and CHIRON],[0.30 km/s],[4.59 Jupiter masses],
 [Gaia and CHIRON],[1.00 km/s],[6.69 Jupiter masses],
 [Allow drift and large nuisance signals],[0.30 km/s],[5.96 Jupiter masses]),fs:9.2pt,pad:4.4pt)
#cap([Table 5],[Conditional upper limits at the measured period, using sampled transit geometry, a flat mass prior from zero to 150 Jupiter masses and a free velocity zero point. The added floor applies to the CHIRON difference. The combined models also include 0.15 km/s of Gaia scatter.])

== What if the true period is twice as long?
A separate Gaia-only grid permits either velocity sign, a free slope and offset, 1 km/s additional noise and eccentricities up to 0.8. For a 0.075 solar-mass companion or larger on a 1.04 solar-mass star, the best sampled single-spectrum orbits lose 24.0 and 14.7 log-likelihood units at the nominal and double periods against a straight line. Restricting double-period eclipses to within 90 minutes of half-cycle separation raises the latter loss to 41.8.

Blended or nearly identical spectra may hide velocity changes. No dynamical mass follows from these limits or from the transit times.
#new
#label[10   /   PUBLIC RECORD AND FOLLOW-UP]
= What was already reported?
The subject of this note is the 14.245-day signal alone. These searches used the host identifiers, position, earlier periods and stated ephemeris. A missing match is conditional on what was public, searchable and correctly indexed on 13 December 2026.

#source([01],[#url("https://exoplanetarchive.ipac.caltech.edu/")[NASA Exoplanet Archive] and #url("https://exofop.ipac.caltech.edu/tess/target.php?id=425561347")[ExoFOP]. The planet table returned no host or small-field match. The TOI record lists TOI-2215.01 at 5.777212 days. The TOI and community lists, target data, eight tag groups and 62 public attachments yielded no corresponding 14.245-day report. The nearby-eclipse note in file 207982 concerns another time.])
#source([02],[#url("https://doi.org/10.5281/zenodo.24033274")[H Company], #url("https://github.com/macrogrants/skydex/blob/b9583cb8d5d5b351a4d26a9eae8dee5a1e94dfee/findings/tess-three-planet-candidates.md")[Skydex], #url("https://github.com/macrogrants/skydex/blob/b9583cb8d5d5b351a4d26a9eae8dee5a1e94dfee/findings/tic-425561347-vultur-confirmation.md")[VULTUR] and #url("https://github.com/colindm/exofinder/blob/076f4e388afc5de00a04f6b646cc104c958dae32/checked/425561347-tce-2216.json")[Exofinder]. The previously reported additional signal on this target is near 2.21614 days. A 14.68-day entry in the H Company archive belongs to TOI-2289. The attachment check included text recognition on 257 ExoFOP plots and seven H Company plots. Image labels can be missed.])
#source([03],[#url("https://arxiv.org/search/?query=%22425561347%22&searchtype=all")[arXiv], #url("https://scixplorer.org/")[ADS / SciX], SIMBAD and OpenAlex. Searches included TIC 425561347, TOI-2215, TYC 7414-326-1, 2MASS J19041755−3221152 and Gaia aliases. Seven ADS queries returned no target hit. A known speckle survey contains the target in a table, showing the limits of text searches. The #url("https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/A%2BA/703/A8?format=html&tex=true")[2025 radius compilation] lists a 5.781385-day signal. No 14.245-day claim was identified.])

== Observations that would change the conclusion
Obtain time-resolved imaging that separates the target from the 3.17″ and 3.53″ stars. Simultaneous red and blue photometry could test whether the depth varies with color. Verify the phase in future TESS data before treating the period as secure. Independent precision velocities over many stellar rotation cycles could test the orbital mass.

#data((1.15fr,1.1fr,1.32fr,1.23fr),([2027 date],[Midpoint UTC],[Planning window],[Moon distance]),(
 [13 April],[01:13],[22:19–04:08],[173°],
 [27 April],[07:04],[04:10–09:59],[9°],
 [23 June],[06:32],[03:37–09:26],[35°],
 [7 July],[12:25],[09:30–15:19],[130°]),pad:4.5pt)
#cap([Table 6],[UTC windows include one hour of baseline beyond the outer 95% contact estimates. The first window begins 12 April. The April dates fall within #url("https://tess.mit.edu/observations/sector-116/")[the planned Sector 116 dates]. Coverage, weather and schedule are uncertain. Linear forecasts omit future timing variations.])

#note([Best ground-based window in this list],[On 7 July 2027, Siding Spring has favorable geometry for both contacts. The predicted midpoint is 12:24:31 UTC, with timing uncertainty of about five minutes. This is a prediction. No telescope time has been booked.])


#new
#label[11   /   REPRODUCIBILITY AND DATA CREDIT]
= How to check this result
The archive contains photometry, cutouts around nine events, model draws and calibration data. It records #stats.runs probability integrations in #stats.configs configurations, including failed tests. The full project preserves earlier searches and rejections.

#note([Reproduce the analysis offline],[In the extracted package, use a Python 3.12 environment with #fn[requirements.txt] and a C++17 compiler. Run #fn[python reproduce.py --full]. The script checks the data hashes, repeats the four-sector search, evaluates the Sector 13 prediction and rebuilds the detector position, validation inputs, probability tables, timing controls and velocity limits.])

#fn[python fit.py --seed 143010] runs a fresh posterior ensemble. For an independent numerical draw, change the seed. In the separate TRICERATOPS environment, #fn[python rerun_tr.py] recomputes one archived integration from the catalog and camera geometry. The full probability audit recomputes scenario weights from saved log evidences. It does not simulate every draw again.

The checks use archived discovery-only draws to test the prediction, fitted camera calibrations for extraction and pre-estimated noise terms for the main replay. Alternative reductions share exposures. Read #fn[README.md] for the exact scope of each check, including optional downloads of the five light curves and five image products. No proprietary observations are required.

== Data and methods
#source([01],[#url("https://archive.stsci.edu/missions-and-data/tess")[NASA TESS / MAST]. SPOC two-minute light curves and target pixel files in Sectors 27, 67, 92 and 94. Huang et al., #url("https://archive.stsci.edu/hlsp/qlp")[Quick-Look Pipeline], and #url("https://mast.stsci.edu/tesscut/")[TESSCut] for Sector 13. The exact product IDs, retrieval links and digests are in the two archive manifests under #fn[inputs/].])
#source([02],[#url("https://gea.esac.esa.int/archive/")[ESA Gaia and DPAC] for positions, field populations, brightness and velocities. The TIC supplies target priors. The local catalog excerpts and archive queries are under #fn[checks/scene/]. Ground data include the #url("https://skymapper.anu.edu.au/")[SkyMapper Southern Survey] and #url("https://archive.lco.global/")[Las Cumbres Observatory] public images.])
#source([03],[#url("https://doi.org/10.3847/1538-3881/ac17f6")[Ziegler et al.], SOAR TESS survey. The #url("https://exofop.ipac.caltech.edu/tess/get_file.php?id=89376")[31 October 2020 I-band sensitivity curve] was weakened by 0.25 mag, or 0.75 mag in the loose case, with no constraint inside 0.05″. Approximate #url("https://www.ctio.noirlab.edu/~atokovin/papers/SOAR16.pdf")[instrument responses] and #url("https://ssb.stsci.edu/cdbs/grid/phoenix/phoenixm00/")[PHOENIX models] test the passband conversion. The looser case spans the grid.])
#source([04],[#url("https://doi.org/10.3847/1538-3881/abc6af")[Giacalone et al.], #url("https://github.com/stevengiacalone/triceratops")[TRICERATOPS] 1.1.0. #url("https://doi.org/10.3847/1538-3881/ae070a")[LEO-Vetter] for alternative automated tests. CHIRON spectra are ExoFOP files 1037708–1037710 and 1039872. The team and archive credits remain with the original observers.])

#v(3pt)
#tiny[Prepared with an AI research assistant from public data. No independent peer review or submission has taken place. No authorship, priority ruling or official planet designation is implied.]
