# Adversarial Population & Physical Envelope Study: Sub-Saturn and Giant Planet Rate Density on 0.060–0.100 $M_\odot$ Bound Companions at $P = 26.671524\text{ d}$

**Scope & Independence Statement:** This report is an independent, adversarial literature, empirical-sensitivity, and physical-model study. It uses **only** published peer-reviewed occurrence summaries, aggregate survey sensitivities, evolutionary/structural models, and orbital dynamics. It uses **no** target photometry, spectra, radial velocities, images, epoch data, posterior files, or private measurements (and does not inspect or reuse any measurements for any specific target). No statistical validation claims are made. All calculations are reproduced deterministically by [`compute_rates.py`](./compute_rates.py).

---

## 1. Executive Summary & Identifiability Verdict

We evaluate the planet rate density $\lambda(R_p, P_0 \mid M_{\text{sec}}) \equiv \left.\frac{\partial^2 N}{\partial R_p\,\partial\ln P}\right|_{P_0=26.671524\text{ d}}$ (planets per star per $R_\oplus$ per unit $\ln P$) for a bound companion of mass $M_{\text{sec}} \in [0.060, 0.100]\,M_\odot$ (massive brown dwarf to M6.5V–M9V star across the hydrogen-burning limit $\approx 0.075\,M_\odot$) across the 9 radius bins `[0.5, 1, 2, 3, 4, 6, 8, 12, 16, 20]` $R_\oplus$, relative to the baseline reference rate density $\bar{\lambda}_{\text{ref}}$ of $1$–$2\,R_\oplus$ planets orbiting $0.28$–$0.36\,M_\odot$ M dwarfs at $P_0 = 26.671524\text{ d}$.

### Core Findings

1. **Direct Empirical Identifiability Gap:** **Zero** transiting or radial-velocity sub-Saturn or giant planets ($R_p \ge 4\,R_\oplus$ or $M_p \ge 0.15\,M_J$) are currently known around any host with $M_* \in [0.060, 0.100]\,M_\odot$ at $P \approx 10$–$100\text{ d}$. The lowest-mass confirmed transiting giant host is TOI-6894 ($M_* \approx 0.207\,M_\odot$, $P = 3.37\text{ d}$; Bryant et al. 2025), and the lowest-mass RV giant host is GJ 3512 ($M_* \approx 0.123\,M_\odot$, $P = 203.6\text{ d}$; Morales et al. 2019). Direct $M_* \le 0.11\,M_\odot$ transit surveys at $P = 26.67\text{ d}$ (K2 UCDs: $N_{\text{eff}} \approx 3.9$–$7.6$; PINES; Spitzer; EDEN) are **statistically uninformative on their own** (95% Poisson upper limits $\sim 0.40$–$0.77$). Only Keck/NIRSPEC RV monitoring of 59 late-M/L dwarfs (Blake et al. 2010) provides a direct $M_* \le 0.11\,M_\odot$, $P \le 30\text{ d}$ empirical bound ($\lesssim 6.7$–$10\%$ at 95% CL for $M_p \sin i \gtrsim 1$–$2\,M_J$, where $K_{1\,M_J} = 314$–$439\text{ m s}^{-1}$).
2. **Audit of TRICERATOPS Default Prior ($M_* \le 0.45\,M_\odot$):** TRICERATOPS (Giacalone et al. 2021) applies a single host-mass-independent broken power law (`p ~ R^0` on `[0.5, 3]`, `R^-7` on `[3, 6]`, `R^-0.5` on `[6, 20]` $R_\oplus$) and sets `lnprior_Mstar_planet = 0` across all $M_* \le 0.45\,M_\odot$, with no irradiation, age, or binary-suppression dependence. Relative to `[1, 2]` $R_\oplus$, TRICERATOPS assigns integrated ratios of **0.0957** to `[4, 8]` $R_\oplus$, **0.0243** to `[8, 12]` $R_\oplus$, and **0.0386** to `[12, 20]` $R_\oplus$ (including **0.0181** in `[16, 20]` $R_\oplus$).
3. **Hard Physical Truncation Above $\sim 12.5$–$13.5\,R_\oplus$:** At $P = 26.671524\text{ d}$ around $0.060$–$0.100\,M_\odot$ ($a_p = 0.068$–$0.081\text{ AU}$), orbit-averaged bolometric irradiation is $S \le 6.1 \times 10^5\text{ erg s}^{-1}\text{ cm}^{-2}$ at $t \ge 0.1\text{ Gyr}$ ($S \le 2.1 \times 10^5\text{ erg s}^{-1}\text{ cm}^{-2}$ at $t \ge 0.5\text{ Gyr}$) — **$300\times$ to $57{,}000\times$ below** the Demory & Seager (2011) giant-planet inflation threshold ($2 \times 10^8\text{ erg s}^{-1}\text{ cm}^{-2}$). Uninflated H/He planets peak at $R_{p,\max} \le 12.9\,R_\oplus$ at $t \ge 0.5\text{ Gyr}$ ($\le 12.5\,R_\oplus$ at $t \ge 1\text{ Gyr}$; $\le 14.3\,R_\oplus$ at $t = 0.1\text{ Gyr}$). Moreover, for $t \ge 0.5\text{ Gyr}$, $R_{\text{sec}} = 8.8$–$14.9\,R_\oplus$, so `[16, 20]` $R_\oplus$ is **both above the H/He cooling ceiling and larger than the host secondary itself** — physically excluded for unringed planets at $t \ge 0.1\text{ Gyr}$.
4. **Two-Sided Comparison Against TRICERATOPS:**
   - **Plausible astrophysical rates** ($t \ge 0.5\text{ Gyr}$, moderate binary suppression $S_{\text{bin}} \approx 0.4$, core-accretion/disk-mass scaling) are **$7\times$–$35\times$ below TRICERATOPS** across `[2, 12]` $R_\oplus$, **$\sim 200\times$ below** in `[12, 16]` $R_\oplus$, and **zero** in `[16, 20]` $R_\oplus$.
   - **Deliberately pessimistic adversarial upper bounds** (Tier B: adjacent $0.088$–$0.30\,M_\odot$ 95% empirical upper limits with zero binary suppression $S_{\text{bin}} = 1.0$, conservative low denominator $\bar{\lambda}_{\text{ref}} = 0.15$, and $5\times$ period-extrapolation safety margin) **cannot empirically rule out rates $4\times$–$14\times$ above TRICERATOPS** in `[4, 6]`, `[6, 8]`, and `[8, 12]` $R_\oplus$ without theoretical priors, **and** a degenerate-radius tight substellar/BD binary channel ($13$–$90\,M_J$, Blake et al. 2010) adds up to $\sim 0.02\text{ per }\ln P$ in `[8, 12]` $R_\oplus$. Conversely, in `[16, 20]` $R_\oplus$ (and $>13.5\,R_\oplus$ in `[12, 16]` $R_\oplus$ for $t \ge 0.5\text{ Gyr}$), **physics strictly rules out unringed planets regardless of survey sample size**.

---

## 2. Reference Baseline ($1$–$2\,R_\oplus$ on $0.28$–$0.36\,M_\odot$ at $P \approx 26.67\text{ d}$)

Because the reference bin $[1, 2]\,R_\oplus$ has width $\Delta R_{\text{ref}} = 1.0\,R_\oplus$, the bin-averaged linear rate density $\bar{\lambda}_{\text{ref}}$ [planets star$^{-1}$ $R_\oplus^{-1}$ $(\ln P)^{-1}$] equals the integrated bin rate $\Gamma_{\text{ref}} = \left.\frac{\partial N_{[1,2]}}{\partial \ln P}\right|_{P=26.67\text{ d}}$. Five independent transit and RV studies converge tightly:

| Study | Method & Stellar Mass | Period & Planet Window | Reported Rate | Implied $\bar{\lambda}_{\text{ref}}$ ($R_\oplus^{-1}\,\ln P^{-1}$) |
| :--- | :--- | :--- | :--- | :--- |
| Dressing & Charbonneau (2015) | Kepler transit ($0.15$–$0.60\,M_\odot$) | $P < 50\text{ d}$; HZ ($\sim 15$–$50\text{ d}$), $1$–$2\,R_\oplus$ | $1.02 \pm 0.09$ ($<50\text{ d}$); $0.28$–$0.45$ (HZ) | $0.22$ (avg) to $0.35$ (HZ $\sim 27\text{ d}$) |
| Hardegree-Ullman et al. (2019) | Kepler transit (M3V–M5V, $0.15$–$0.40\,M_\odot$) | $0.5$–$10\text{ d}$, $0.5$–$2.5\,R_\oplus$ | M3V $0.86^{+1.32}_{-0.68}$; M4V $1.36^{+2.30}_{-1.02}$ | $\sim 0.25$–$0.40$ ($1$–$2\,R_\oplus$, $P$-extrap.) |
| Hsu et al. (2020) | Kepler DR25 ABC (M dwarfs) | $16$–$32\text{ d}$ direct bin, $1$–$2\,R_\oplus$ | $\sim 0.20$–$0.30$ in $[16, 32]\text{ d}$ | $\sim 0.29$–$0.43$ |
| Pinamonti et al. (2022) | HADES RV ($0.30$–$0.71\,M_\odot$) | $10$–$100\text{ d}$, $1$–$10\,M_\oplus$ | $0.85^{+0.05}_{-0.19}$ | $0.37^{+0.02}_{-0.08}$ |
| Bonfils et al. (2013) & Ribas et al. (2023) | HARPS & CARMENES RV (M dwarfs) | $10$–$100\text{ d}$, $1$–$10\,M_\oplus$ | $0.35^{+0.45}_{-0.11}$ (HARPS); $1.44 \pm 0.20$ (all $P$, CARMENES) | $0.15$ (HARPS low) to $0.35$ (CARMENES) |

**Adopted Baseline:** Nominal $\bar{\lambda}_{\text{ref}} = 0.30$ (68% range $[0.20, 0.45]$) planets star$^{-1}$ $R_\oplus^{-1}$ $(\ln P)^{-1}$. For deliberately pessimistic upper ratios, we use the conservative lower denominator $\bar{\lambda}_{\text{ref, low}} = 0.15$ (maximizing the ratio of secondary-hosted to primary-hosted rate density), while also reporting ratios against $0.30$ in [`outputs/rate_envelope_bins.csv`](./outputs/rate_envelope_bins.csv).

---

## 3. Physical Limits: Secondary Size, Irradiation, Degeneracy Ceiling & Roche/Binary Stability

Using benchmark solar-metallicity evolutionary tracks from BHAC15 (Baraffe et al. 2015), Sonora Bobcat (Marley et al. 2021), and Chabrier et al. (2023) across $M_{\text{sec}} \in [0.060, 0.100]\,M_\odot$ and ages $0.03$–$10\text{ Gyr}$ (full 48-row grid in [`outputs/physical_limits_grid.csv`](./outputs/physical_limits_grid.csv)):

| $M_{\text{sec}}$ ($M_\odot$) | Age (Gyr) | $R_{\text{sec}}$ ($R_\oplus$) | $T_{\text{eff}}$ (K) | $a_p$ (AU) | $S / S_{\text{infl}}$ | $T_{\text{eq}}$ (K) | $a_p / a_{\text{Roche,Sat}}$ | $a_{\text{bin,min}}$ ($e=0.4$, AU) | $K_{1\,M_J}$ ($\text{m s}^{-1}$) | $R_{p,\max}$ ($R_\oplus$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.060 | 0.10 | 16.16 | 2650 | 0.0684 | $1.42 \times 10^{-3}$ | 188 | 12.1 | 0.79 | 439.2 | 14.3 |
| 0.060 | 0.50 | 11.25 | 2110 | 0.0684 | $2.76 \times 10^{-4}$ | 125 | 12.1 | 0.79 | 439.2 | 12.9 |
| 0.060 | 1.00 | 10.26 | 1780 | 0.0684 | $1.16 \times 10^{-4}$ | 101 | 12.1 | 0.79 | 439.2 | 12.5 |
| 0.060 | 5.00 | 9.06 | 1180 | 0.0684 | $1.75 \times 10^{-5}$ | 63 | 12.1 | 0.79 | 439.2 | 11.9 |
| 0.075 | 0.10 | 18.35 | 2810 | 0.0737 | $1.99 \times 10^{-3}$ | 205 | 12.1 | 0.80 | 379.3 | 14.3 |
| 0.075 | 0.50 | 12.23 | 2460 | 0.0737 | $5.19 \times 10^{-4}$ | 146 | 12.1 | 0.80 | 379.3 | 12.9 |
| 0.075 | 1.00 | 11.03 | 2280 | 0.0737 | $3.11 \times 10^{-4}$ | 129 | 12.1 | 0.80 | 379.3 | 12.5 |
| 0.075 | 5.00 | 9.94 | 2000 | 0.0737 | $1.50 \times 10^{-4}$ | 107 | 12.1 | 0.80 | 379.3 | 11.9 |
| 0.100 | 0.10 | 22.39 | 2970 | 0.0811 | $3.05 \times 10^{-3}$ | 228 | 12.1 | 0.81 | 313.7 | 14.3 |
| 0.100 | 0.50 | 14.85 | 2800 | 0.0811 | $1.06 \times 10^{-3}$ | 175 | 12.1 | 0.81 | 313.7 | 12.9 |
| 0.100 | 1.00 | 13.54 | 2780 | 0.0811 | $8.56 \times 10^{-4}$ | 166 | 12.1 | 0.81 | 313.7 | 12.5 |
| 0.100 | 5.00 | 13.32 | 2780 | 0.0811 | $8.29 \times 10^{-4}$ | 164 | 12.1 | 0.81 | 313.7 | 11.9 |

### Key Physical Takeaways

- **Roche Limits Do NOT Exclude $P = 26.67\text{ d}$:** Because $a_p \propto M_{\text{sec}}^{1/3} P^{2/3}$ and the fluid Roche limit $a_{\text{Roche}} = 2.44 R_{\text{sec}} (\rho_{\text{sec}}/\rho_p)^{1/3} = 2.44 (3 M_{\text{sec}} / 4\pi \rho_p)^{1/3}$, host mass cancels identically: $a_p / a_{\text{Roche}} = 12.1$ for a Saturn-density planet ($\rho_p = 0.687\text{ g cm}^{-3}$), $15.1$ for Jupiter density ($1.326\text{ g cm}^{-3}$), and $6.4$ even for an ultra-low-density $\rho_p = 0.1\text{ g cm}^{-3}$ super-puff. The Eggleton (1983) Roche-lobe radius for a $1\,M_J$ planet at $a_p \approx 0.075\text{ AU}$ is $R_L \approx 155$–$170\,R_\oplus \gg R_p$.
- **Zero Irradiation Inflation:** $S / S_{\text{infl}} \le 3.05 \times 10^{-3}$ even at $0.1\text{ Gyr}$, and $\le 1.06 \times 10^{-3}$ for $t \ge 0.5\text{ Gyr}$ ($T_{\text{eq}} \approx 63$–$175\text{ K}$). Cold/mildly irradiated H/He planets ($0.3$–$13\,M_J$) follow pure electron-degeneracy cooling tracks (Fortney et al. 2007; Thorngren et al. 2016; Marley et al. 2021), capping at $R_{p,\max} \approx 12.9\,R_\oplus$ ($0.5\text{ Gyr}$), $12.5\,R_\oplus$ ($1\text{ Gyr}$), and $11.9\,R_\oplus$ ($5\text{ Gyr}$) for coreless H/He (realistic enriched giants with $M_Z \ge 10\,M_\oplus$ sit at $9.5$–$12.0\,R_\oplus$).
- **Host-Size Inversion & Age Sensitivity:** For $t \ge 0.5\text{ Gyr}$, $R_{\text{sec}} \le 14.9\,R_\oplus$ across the entire $0.060$–$0.100\,M_\odot$ range (and $\le 13.5\,R_\oplus$ at $t \ge 1\text{ Gyr}$). An opaque companion in `[16, 20]` $R_\oplus$ is **physically impossible** as an unringed planet at $t \ge 0.1\text{ Gyr}$ and exceeds the host radius at $t \ge 0.5\text{ Gyr}$; a stellar companion of $16$–$20\,R_\oplus$ at $t \ge 0.5\text{ Gyr}$ would require $M_2 \approx 0.12$–$0.16\,M_\odot > M_{\text{sec}}$ (making it the primary of an eclipsing binary, not a planet on a $0.060$–$0.100\,M_\odot$ host). Only extreme youth ($t \lesssim 30\text{ Myr}$, where $R_{p,\max} \approx 16.5\,R_\oplus$ and $R_{\text{sec}} \approx 27$–$37\,R_\oplus$) or optically thick wide circumplanetary rings could produce an effective $16$–$20\,R_\oplus$ occulting size.
- **Hierarchical Binary Stability & Suppression:** Treating the $0.28$–$0.36\,M_\odot$ primary as perturber ($\mu_{\text{pert}} \approx 0.76$–$0.84$), Holman & Wiegert (1999) S-type stability requires $a_{\text{bin}} \ge 0.45$–$0.50\text{ AU}$ ($e_{\text{bin}} = 0$) or $a_{\text{bin}} \ge 0.79$–$0.81\text{ AU}$ ($e_{\text{bin}} = 0.4$). However, protoplanetary disk truncation strongly suppresses close-in planets out to much wider separations (Moe & Kratter 2021): $S_{\text{bin}} = 0$ for $a_{\text{bin}} \lesssim 1\text{ AU}$, $S_{\text{bin}} = 0.15^{+0.17}_{-0.12}$ at $a_{\text{bin}} \approx 10\text{ AU}$, rising to $S_{\text{bin}} \approx 1$ only for $a_{\text{bin}} \gtrsim 200\text{ AU}$. Because $a_{\text{bin}}$ is unknown here, our plausible estimate adopts moderate suppression ($S_{\text{bin}} \approx 0.4$), whereas our adversarial upper envelope sets $S_{\text{bin}} = 1.0$.

---

## 4. Empirical Survey Evidence, Theoretical Constraints & Selection Biases

Full tabular catalog is provided in [`outputs/survey_constraints.csv`](./outputs/survey_constraints.csv).

1. **Direct $M_* \le 0.11\,M_\odot$ Surveys (Tier A):**
   - **Blake et al. (2010, Keck/NIRSPEC RV, 59 late-M/L dwarfs):** Precision $\sim 200\text{ m s}^{-1}$; at $P = 26.67\text{ d}$ on $0.06$–$0.10\,M_\odot$, a $1\,M_J$ planet yields $K = 314$–$439\text{ m s}^{-1}$ ($2\,M_J \implies 628$–$878\text{ m s}^{-1}$). Zero giant planets detected; tight ($a < 1\text{ AU}$) binary fraction $= 2.5^{+8.6}_{-1.6}\%$. Conservative effective sample $N_{\text{eff}} = 30$–$45$ yields a direct 95% Poisson upper limit of $\le 6.7$–$10.0\%$ for $\ge 1$–$2\,M_J$ ($R_p \sim 8$–$13\,R_\oplus$) at $P \le 30\text{ d}$, while leaving sub-Saturns ($\lesssim 0.3\,M_J$, $K \lesssim 130\text{ m s}^{-1}$) unconstrained.
   - **Sestovic & Demory (2020, K2, 702 UCDs) & Sagear et al. (2020, K2, 827 UCDs):** Over $P \in [1, 20]\text{ d}$ ($\Delta\ln P = 3.00$), Sestovic & Demory find $\eta < 1.14$ ($1$–$2\,R_\oplus$), $\eta = 0.20^{+0.16}_{-0.11}$ ($2$–$4\,R_\oplus$, 1 short-period detection), and $\eta < 0.29$ ($4$–$6\,R_\oplus$, 95% CL $\implies < 0.097\text{ per }\ln P$ if log-uniform). Strictly at $P = 26.67\text{ d}$, geometric transit probability is $p_{\text{geo}} = 0.0065$ (central) to $0.0127$ (grazing $1\,R_J$), giving $N_{\text{eff}} \approx 3.9$–$7.6$ in 702 K2 UCDs (with $\sim 85\%$ window completeness over $\sim 75\text{ d}$), so K2 UCD transits alone yield a weak 95% UL of $0.40$–$0.77$.
   - **Tamburo et al. (2022, PINES + K2, L/T dwarfs), He et al. (2017, Spitzer, 44 BDs, $P < 1.28\text{ d}$), Dietrich et al. (2023, EDEN, 22 late-M):** Zero planet detections; strong limits only at $P \lesssim 5$–$10\text{ d}$, negligible standalone statistical power at $P = 26.67\text{ d}$.
2. **Adjacent $0.088$–$0.30\,M_\odot$ Anchors (Tier B):**
   - **Pass et al. (2023, AJ 166, 11 — 200 volume-complete $0.10$–$0.30\,M_\odot$ M dwarfs within 15 pc):** Zero giant detections. 95% CL upper limits: **$< 1.5\%$** (68% CL $< 0.57\%$) for $M_p \sin i > 1\,M_J$ out to the water snow line (directly enclosing $P = 26.67\text{ d}$); beyond the snow line, **$< 1.5\%$** ($3$–$10\,M_J$), **$< 1.7\%$** ($0.8$–$3\,M_J$), and **$< 4.4\%$** ($0.3$–$0.8\,M_J$).
   - **Bryant et al. (2023, MNRAS 521, 3663 — 91,306 TESS low-mass stars):** For $0.6$–$2.0\,R_J$ ($6.7$–$22.4\,R_\oplus$) at $P \lesssim 10\text{ d}$, occurrence is **$0.137 \pm 0.097\%$** in $0.088$–$0.26\,M_\odot$ (95% upper bound $\approx 0.33\%$; $0.108 \pm 0.083\%$ in $0.26$–$0.42\,M_\odot$).
   - **Ment & Charbonneau (2023, AJ 165, 265 — 363 TESS $0.10$–$0.30\,M_\odot$ M dwarfs, $P \in [0.4, 7]\text{ d}$):** $0.61^{+0.24}_{-0.19}$ terrestrial planets/star with a **14:1 terrestrial-to-sub-Neptune ratio** above $1.5\,R_\oplus$.
   - **Sabotta et al. (2021) & Ribas et al. (2023, CARMENES):** Pronounced deficit of $>10\,M_\oplus$ planets for $M_* < 0.34\,M_\odot$ compared to earlier M dwarfs.
3. **Theory & Formation Channels:**
   - **Core accretion:** Millimeter ALMA surveys find a steeper-than-linear dust-mass scaling $M_{\text{dust}} \propto M_*^{1.3\text{--}1.9}$ (Pascucci et al. 2016), leaving only $\sim 0.3$–$3\,M_\oplus$ of dust around $0.060$–$0.100\,M_\odot$ hosts — far below the $\sim 10\,M_\oplus$ core required for runaway gas accretion. Population synthesis (Burn et al. 2021; Miguel et al. 2020; Schlecker et al. 2022) predicts effectively **zero** core-accretion gas giants below $M_* \approx 0.2$–$0.3\,M_\odot$ unless disk masses are anomalously high and Type I migration is suppressed.
   - **Disc instability & tight substellar binaries:** Hydrodynamical disc-instability models (Mercer & Stamatellos 2020) require unusually massive disks ($M_{\text{disk}}/M_* \gtrsim 0.3$–$0.6$) and preferentially form massive ($>1$–$5\,M_J$) companions at wide radii ($>10$–$50\text{ AU}$), requiring subsequent inward migration. Turbulent fragmentation produces tight VLMS/BD binaries ($q \gtrsim 0.1$, $13$–$90\,M_J$), whose observed $a < 1\text{ AU}$ rate is $\sim 2.5^{+8.6}_{-1.6}\%$ (Blake et al. 2010; while overall BD binary separation peaks at $2.9^{+0.8}_{-1.4}\text{ AU}$ per Fontanive et al. 2018). Because $13$–$90\,M_J$ degenerate bodies have radii $9$–$13.5\,R_\oplus$ at $t \ge 0.5\text{ Gyr}$, they occupy the same radius bins (`[8, 12]` and lower `[12, 16]` $R_\oplus$) as cold giant planets and are tracked explicitly as a separate adversarial channel.
4. **Selection Biases:**
   - **Geometric & window bias at $P = 26.67\text{ d}$:** Single-sector TESS (27.4 d) loses nearly all multi-transit sensitivity near $P = 26.7\text{ d}$; K2 ($\sim 75\text{ d}$) and ground-based UCD surveys suffer low $p_{\text{geo}} \approx 0.006$–$0.013$ and optical faintness ($I, K_p > 17$).
   - **Unresolved binary flux dilution:** In transit surveys, a deep giant-planet transit ($\delta_{\text{true}} \approx 30$–$100\%$) on a faint $0.060$–$0.100\,M_\odot$ secondary ($\Delta m \sim 4$–$10\text{ mag}$ fainter than a $0.32\,M_\odot$ primary) is diluted by $10^2$–$10^4\times$, appearing as a shallow apparent terrestrial transit on the primary (or escaping detection altogether), whereas known-single field UCDs lack this dilution.
   - **Stellar activity & rotation:** Late-M/BD hosts are frequently rapid rotators ($v \sin i \gtrsim 10$–$30\text{ km s}^{-1}$) and flare-active, reducing RV precision (biasing RV surveys toward slow rotators like Pass et al. 2023's inactive sample) and degrading small-planet transit recovery, though leaving deep ($\gtrsim 10$–$100\%$) sub-Saturn/giant transits easily recoverable once transiting.

---

## 5. Quantified Rate Density & Confidence Envelope by $R_p$ Bin

Table values are **bin-averaged linear rate-density ratios** $\mathcal{R}_{\text{dens}, i} = \bar{\lambda}_{\text{sec}, i} / \bar{\lambda}_{\text{ref}}$ at $P_0 = 26.671524\text{ d}$ for $t \ge 0.5\text{ Gyr}$ (multiply by bin width $\Delta R_i$ for integrated bin rate ratios; full absolute & normalized tables in [`outputs/rate_envelope_bins.csv`](./outputs/rate_envelope_bins.csv) and [`outputs/rate_envelope_bins.json`](./outputs/rate_envelope_bins.json)).

- **TRICERATOPS ($M_* \le 0.45\,M_\odot$):** Exact analytical linear PDF ratio from Giacalone et al. (2021) (`lnprior_Mstar_planet = 0`).
- **Plausible (Med [68%]):** Physically informed bound-companion planet model ($S_{\text{bin}} \approx 0.4$, $\bar{\lambda}_{\text{ref}} = 0.30$ $[0.15, 0.45]$).
- **Pess. Tier B (Planet / +BD bin):** Deliberately pessimistic 95% adversarial upper envelope ($S_{\text{bin}} = 1.0$, $\bar{\lambda}_{\text{ref, low}} = 0.15$, non-increasing below $0.10\,M_\odot$, $5\times$ period margin; `+BD` adds tight substellar binary channel).
- **Direct Tier A UL:** Strictly $M_* \le 0.11\,M_\odot$ surveys only (no cross-mass extrapolation; vs $\bar{\lambda}_{\text{ref, low}} = 0.15$).

| $R_p$ Bin ($R_\oplus$) | $\Delta R$ | TRICERATOPS $\mathcal{R}_{\text{dens}}$ | Plausible $\mathcal{R}_{\text{dens}}$ (Med [Range]) | Pess. Tier B Planet (vs $0.30$ / vs $0.15$) | Pess. Tier B + BD Bin (vs $0.15$) | Direct Tier A UL (vs $0.15$) | TRIC / Plaus | Identifiability & Physical Status ($t \ge 0.5\text{ Gyr}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `[0.5, 1]` | 0.5 | 1.00000 | 0.800 [0.18–4.0] | 4.000 / 8.000 | 8.000 | unconstr. | $1.2\times$ | Weakly constrained; TRAPPIST-1 analog regime |
| `[1, 2]` | 1.0 | 1.00000 | 0.333 [0.067–1.67] | 1.500 / 3.000 | 3.000 | 2.533* | $3.0\times$ | Weakly constrained (*K2 $1$–$20\text{ d}$ extrap.) |
| `[2, 3]` | 1.0 | 1.00000 | 0.050 [0.0089–0.30] | 0.400 / 0.800 | 0.800 | 1.133* | $20.0\times$ | Sharply depleted (14:1 TESS drop; *K2 $1$–$20\text{ d}$) |
| `[3, 4]` | 1.0 | 0.41101 | 0.0117 [0.0018–0.080] | 0.200 / 0.400 | 0.400 | 0.800* | $35.2\times$ | Weakly constrained (*K2 $1$–$20\text{ d}$; CARMENES drop) |
| `[4, 6]` | 2.0 | 0.04059 | 0.00167 [0.00022–0.013] | 0.083 / 0.167 | 0.167 | 0.323* | $24.4\times$ | Poorly constrained at $27\text{ d}$ (*K2 $1$–$20\text{ d}$ UL) |
| `[6, 8]` | 2.0 | 0.00725 | 0.00100 [0.00011–0.0083] | 0.050 / 0.100 | 0.100 | unconstr. | $7.3\times$ | Weakly constrained directly; Pass/Bryant bounded |
| `[8, 12]` | 4.0 | 0.00608 | 0.00029 [0.000028–0.0025] | 0.0167 / 0.0333 | 0.0667 | 0.167† | $20.9\times$ | †Direct Blake (2010) RV; cold giant + BD pile-up |
| `[12, 16]` | 4.0 | 0.00513 | 0.000025 [0.000001–0.00042] | 0.0042 / 0.0083 | 0.0167 | 0.050† | $205\times$ | Truncated $>12.9\,R_\oplus$ ($t \ge 0.5\text{ Gyr}$); age-sensitive |
| `[16, 20]` | 4.0 | 0.00452 | **0.00000** ($<10^{-6}$) | **0.0000 / 0.0000** | **0.0000** | forbidden‡ | $\infty$ | ‡Physically forbidden unringed ($t \ge 0.1\text{ Gyr}$, $>R_{\text{sec}}$) |

### Aggregate Bin-Integrated Rate Ratios (Relative to $1$–$2\,R_\oplus$ Baseline)

| Composite Radius Band | TRICERATOPS | Plausible Med (vs $0.30$) | Pess. Tier B Planet (vs $0.15$) | Pess. Tier B + BD Bin (vs $0.15$) | TRIC / Plausible |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Sub-Saturns `[4, 8]` $R_\oplus$ | 0.09568 | 0.00533 | 0.5333 | 0.5333 | $17.9\times$ |
| Cold Giants `[8, 12]` $R_\oplus$ | 0.02433 | 0.00117 | 0.1333 | 0.2667 | $20.9\times$ |
| Super-Jovians `[12, 20]` $R_\oplus$ | 0.03858 | 0.00010 | 0.0333 | 0.0667 | $386\times$ |
| All Giants `[6, 20]` $R_\oplus$ | 0.07741 | 0.00327 | 0.3667 | 0.5333 | $23.7\times$ |
| All Large `[4, 20]` $R_\oplus$ | 0.15859 | 0.00660 | 0.7000 | 0.8667 | $24.0\times$ |

---

## 6. Explicit Extrapolation Uncertainty Audit

Full structured table in [`outputs/extrapolation_uncertainties.csv`](./outputs/extrapolation_uncertainties.csv).

1. **Extrapolating from $P < 10\text{ d}$ to $P = 26.67\text{ d}$ ($0.5\times$–$5.0\times$ uncertainty on giants):** Transit surveys (Bryant et al. 2023; Gan et al. 2023; Ment & Charbonneau 2023; He et al. 2017) primarily probe $P \lesssim 7$–$10\text{ d}$. On FGK and early-M hosts, warm giants ($10$–$100\text{ d}$) can exceed hot-Jupiter rates per $\ln P$ by $\sim 1.5\times$–$5\times$ (Bonfils et al. 2013). We therefore attach a $5\times$ upward margin to $P < 10\text{ d}$ transit rates and anchor Tier B directly against RV surveys (Pass et al. 2023; Blake et al. 2010) that directly cover $P = 26.67\text{ d}$.
2. **Extrapolating from Higher Stellar Masses ($0.10$–$0.45\,M_\odot \to 0.060$–$0.100\,M_\odot$; $0.01\times$–$2.0\times$):** While core-accretion theory and ALMA disk-mass scaling ($M_{\text{dust}} \propto M_*^{1.3\text{--}1.9}$) strongly favor a monotonic decline below $0.10\,M_\odot$, the unexpected existence of TOI-6894b ($0.207\,M_\odot$), GJ 3512b ($0.123\,M_\odot$), and LHS 3154b ($0.112\,M_\odot$) cautions against extrapolating pure core-accretion zero-predictions as hard upper bounds. Tier A avoids cross-mass extrapolation completely; Tier B assumes non-increasing occurrence with a $2\times$ safety margin plus an explicit BD-binary channel.
3. **Field Stars vs. Bound Multiples ($S_{\text{bin}} \in [0, 1]$):** Close bound companions strongly suppress S-type planets ($S_{\text{bin}} = 0$ at $a_{\text{bin}} \le 1\text{ AU}$; $0.15^{+0.17}_{-0.12}$ at $10\text{ AU}$; Moe & Kratter 2021), and circumsecondary disks are truncated tighter than circumprimary disks. Without a constraint on $a_{\text{bin}}$, wide unresolved pairs ($a_{\text{bin}} \gtrsim 100$–$200\text{ AU}$) could have $S_{\text{bin}} \approx 1$; adversarial upper bounds therefore set $S_{\text{bin}} = 1.0$.
4. **Converting RV Masses ($M\sin i$) to Radii ($R_p$) ($2\times$–$3\times$ bin-assignment uncertainty):** Between $15$ and $100\,M_\oplus$ ($R \propto M^{0.59}$; Chen & Kipping 2017; Otegi et al. 2020), heavy-element enrichment (Thorngren et al. 2016) produces large radius scatter spanning `[4, 6]`, `[6, 8]`, and `[8, 12]` $R_\oplus$. Above $\sim 0.4\,M_J$, electron degeneracy flattens $R \propto M^{-0.04}$, collapsing $0.4$–$70\,M_J$ (giant planets through massive brown dwarfs) into a narrow $9$–$12.9\,R_\oplus$ band at cold $T_{\text{eq}}$.
5. **White Dwarfs (Excluded — Physically Invalid Proxy):** Although white dwarfs share compact degenerate radii and have K2 transit limits (van Sluijs & Van Eylen 2018: hot Jupiters $< 1.5\%$), their post-main-sequence engulfment, mass-loss, and tidal-scattering histories are physically unrelated to primordial planet formation on $0.060$–$0.100\,M_\odot$ VLMS/BD hosts. White-dwarf limits are therefore **not** used in any bound.
6. **Unsupported / Age-Sensitive Ranges:** Unringed planets in `[16, 20]` $R_\oplus$ (and $>12.9\,R_\oplus$ at $t \ge 0.5\text{ Gyr}$) are physically unsupported at $P = 26.67\text{ d}$ unless the system is very young ($t \lesssim 30\text{ Myr}$) or possesses optically thick wide rings (whose occurrence around VLMS/BDs is completely unidentifiable empirically).

---

## 7. References (Peer-Reviewed DOIs & Publisher URLs)

Full machine-readable bibliography in [`provenance/references.json`](./provenance/references.json).

- Baraffe, I., Homeier, D., Allard, F., & Chabrier, G. (2015), *A&A*, 577, A42 — [doi:10.1051/0004-6361/201425481](https://doi.org/10.1051/0004-6361/201425481)
- Berta, Z. K., Irwin, J., & Charbonneau, D. (2013), *ApJ*, 775, 91 — [doi:10.1088/0004-637X/775/2/91](https://doi.org/10.1088/0004-637X/775/2/91)
- Blake, C. H., Charbonneau, D., & White, R. J. (2010), *ApJ*, 723, 684 — [doi:10.1088/0004-637X/723/1/684](https://doi.org/10.1088/0004-637X/723/1/684)
- Bonfils, X., Delfosse, X., Udry, S., et al. (2013), *A&A*, 549, A109 — [doi:10.1051/0004-6361/201014704](https://doi.org/10.1051/0004-6361/201014704)
- Bryant, E. M., Bayliss, D., & Van Eylen, V. (2023), *MNRAS*, 521, 3663 — [doi:10.1093/mnras/stad626](https://doi.org/10.1093/mnras/stad626)
- Bryant, E. M., Jordán, A., Hartman, J. D., et al. (2025), *Nature Astronomy*, 9, 1031 — [doi:10.1038/s41550-025-02552-4](https://doi.org/10.1038/s41550-025-02552-4)
- Burn, R., Schlecker, M., Mordasini, C., et al. (2021), *A&A*, 656, A72 — [doi:10.1051/0004-6361/202140390](https://doi.org/10.1051/0004-6361/202140390)
- Chabrier, G., Baraffe, I., Phillips, M., & Debras, F. (2023), *A&A*, 671, A119 — [doi:10.1051/0004-6361/202243832](https://doi.org/10.1051/0004-6361/202243832)
- Chen, J., & Kipping, D. (2017), *ApJ*, 834, 17 — [doi:10.3847/1538-4357/834/1/17](https://doi.org/10.3847/1538-4357/834/1/17)
- Demory, B.-O., & Seager, S. (2011), *ApJS*, 197, 12 — [doi:10.1088/0067-0049/197/1/12](https://doi.org/10.1088/0067-0049/197/1/12)
- Dietrich, J., Apai, D., Schlecker, M., et al. (2023), *AJ*, 165, 149 — [doi:10.3847/1538-3881/acba0b](https://doi.org/10.3847/1538-3881/acba0b)
- Dressing, C. D., & Charbonneau, D. (2015), *ApJ*, 807, 45 — [doi:10.1088/0004-637X/807/1/45](https://doi.org/10.1088/0004-637X/807/1/45)
- Eggleton, P. P. (1983), *ApJ*, 268, 368 — [doi:10.1086/160960](https://doi.org/10.1086/160960)
- Fontanive, C., Biller, B., Bonavita, M., & Allers, K. (2018), *MNRAS*, 479, 2702 — [doi:10.1093/mnras/sty1682](https://doi.org/10.1093/mnras/sty1682)
- Fortney, J. J., Marley, M. S., & Barnes, J. W. (2007), *ApJ*, 659, 1661 — [doi:10.1086/512120](https://doi.org/10.1086/512120)
- Gan, T., Wang, S. X., Wang, S., et al. (2023), *AJ*, 165, 17 — [doi:10.3847/1538-3881/ac9b12](https://doi.org/10.3847/1538-3881/ac9b12)
- Giacalone, S., Dressing, C. D., Jensen, E. L. N., et al. (2021), *AJ*, 161, 24 — [doi:10.3847/1538-3881/abc6af](https://doi.org/10.3847/1538-3881/abc6af)
- Hardegree-Ullman, K. K., Cushing, M. C., Muirhead, P. S., & Christiansen, J. L. (2019), *AJ*, 158, 75 — [doi:10.3847/1538-3881/ab21d2](https://doi.org/10.3847/1538-3881/ab21d2)
- He, M. Y., Triaud, A. H. M. J., & Gillon, M. (2017), *MNRAS*, 464, 2687 — [doi:10.1093/mnras/stw2391](https://doi.org/10.1093/mnras/stw2391)
- Holman, M. J., & Wiegert, P. A. (1999), *AJ*, 117, 621 — [doi:10.1086/300695](https://doi.org/10.1086/300695)
- Hsu, D. C., Ford, E. B., & Terrien, R. (2020), *MNRAS*, 498, 2249 — [doi:10.1093/mnras/staa2391](https://doi.org/10.1093/mnras/staa2391)
- Marley, M. S., Saumon, D., Visscher, C., et al. (2021), *ApJ*, 920, 85 — [doi:10.3847/1538-4357/ac141d](https://doi.org/10.3847/1538-4357/ac141d)
- Ment, K., & Charbonneau, D. (2023), *AJ*, 165, 265 — [doi:10.3847/1538-3881/acd175](https://doi.org/10.3847/1538-3881/acd175)
- Mercer, A., & Stamatellos, D. (2020), *A&A*, 633, A116 — [doi:10.1051/0004-6361/201936954](https://doi.org/10.1051/0004-6361/201936954)
- Miguel, Y., Cridland, A., Ormel, C. W., Fortney, J. J., & Ida, S. (2020), *MNRAS*, 491, 1998 — [doi:10.1093/mnras/stz3007](https://doi.org/10.1093/mnras/stz3007)
- Moe, M., & Kratter, K. M. (2021), *MNRAS*, 507, 3593 — [doi:10.1093/mnras/stab2328](https://doi.org/10.1093/mnras/stab2328)
- Morales, J. C., Mustill, A. J., Ribas, I., et al. (2019), *Science*, 365, 1441 — [doi:10.1126/science.aax3198](https://doi.org/10.1126/science.aax3198)
- Otegi, J. F., Bouchy, F., & Helled, R. (2020), *A&A*, 634, A43 — [doi:10.1051/0004-6361/201936482](https://doi.org/10.1051/0004-6361/201936482)
- Pascucci, I., Testi, L., Herczeg, G. J., et al. (2016), *ApJ*, 831, 125 — [doi:10.3847/0004-637X/831/2/125](https://doi.org/10.3847/0004-637X/831/2/125)
- Pass, E. K., Winters, J. G., Charbonneau, D., et al. (2023), *AJ*, 166, 11 — [doi:10.3847/1538-3881/acd349](https://doi.org/10.3847/1538-3881/acd349)
- Pinamonti, M., Sozzetti, A., Maldonado, J., et al. (2022), *A&A*, 664, A65 — [doi:10.1051/0004-6361/202142828](https://doi.org/10.1051/0004-6361/202142828)
- Ribas, I., Reiners, A., Zechmeister, M., et al. (2023), *A&A*, 670, A139 — [doi:10.1051/0004-6361/202244879](https://doi.org/10.1051/0004-6361/202244879)
- Sabotta, S., Schlecker, M., Chaturvedi, P., et al. (2021), *A&A*, 653, A114 — [doi:10.1051/0004-6361/202140968](https://doi.org/10.1051/0004-6361/202140968)
- Sagear, S. A., Skinner, J. N., & Muirhead, P. S. (2020), *AJ*, 160, 19 — [doi:10.3847/1538-3881/ab9224](https://doi.org/10.3847/1538-3881/ab9224)
- Schlecker, M., Burn, R., Sabotta, S., et al. (2022), *A&A*, 664, A180 — [doi:10.1051/0004-6361/202142543](https://doi.org/10.1051/0004-6361/202142543)
- Sestovic, M., & Demory, B.-O. (2020), *A&A*, 641, A170 — [doi:10.1051/0004-6361/202037732](https://doi.org/10.1051/0004-6361/202037732)
- Stefánsson, G., Mahadevan, S., Miguel, Y., et al. (2023), *Science*, 382, 1031 — [doi:10.1126/science.abo0233](https://doi.org/10.1126/science.abo0233)
- Tamburo, P., Muirhead, P. S., McCarthy, A. M., et al. (2022), *AJ*, 164, 252 — [doi:10.3847/1538-3881/ac9a52](https://doi.org/10.3847/1538-3881/ac9a52)
- Thorngren, D. P., Fortney, J. J., Murray-Clay, R. A., & Lopez, E. D. (2016), *ApJ*, 831, 64 — [doi:10.3847/0004-637X/831/1/64](https://doi.org/10.3847/0004-637X/831/1/64)
- van Sluijs, L., & Van Eylen, V. (2018), *MNRAS*, 474, 4603 — [doi:10.1093/mnras/stx3068](https://doi.org/10.1093/mnras/stx3068)
- Winters, J. G., Henry, T. J., Jao, W.-C., et al. (2019), *AJ*, 157, 216 — [doi:10.3847/1538-3881/ab05dc](https://doi.org/10.3847/1538-3881/ab05dc)
