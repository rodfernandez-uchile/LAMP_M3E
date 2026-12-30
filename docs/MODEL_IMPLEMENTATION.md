# How LAMP_M3E implements the theory

This document explains how rock-magnetic theory becomes numbers and curves in LAMP_M3E. It describes version 6.6.0 (30 December 2026). It says which values come from the literature, which are interpolated or extrapolated, and which were simply chosen.

**The app is a forward model.** You describe a mixture and it calculates the measurements you could expect. It does not fit data, and a good match between model and data does not prove that the mixture is correct: other mixtures can give the same curves.

## 1 How to Read the Labels

Every value or rule in this document carries one of these labels.

**Table 1. Labels used in this document.**

| Label | Meaning | How much to trust it |
|---|---|---|
| L | Literature value or published equation | Good, within the spread of the published data |
| D | Derived from a literature value by a stated calculation | Good to moderate; depends on the calculation |
| I | Interpolated between two known values | Moderate; the ends are supported, the path between them is assumed |
| X | Extrapolated: used outside the mineral, size or range where it was measured | Low to moderate |
| A | Assumption: a fixed value chosen because no suitable measurement was found | Low; good for teaching trends, not for absolute values |
| U | Set by the user, within a fixed range | Depends on your sample knowledge |

## 2 The Calculation in Five Steps

![Figure 1. Path of the calculation. All experiments use the same components, so a change in the mixture table changes every tab consistently.](img/calculation_flow.png)

*Figure 1. Path of the calculation. All experiments use the same components, so a change in the mixture table changes every tab consistently.*

- **Step 1. Table to fractions.** The abundances are converted to volume fractions with the mineral densities.
- **Step 2. Fractions to components.** Each mineral row is split into up to seven columns: SP, SD, PSD, MD, Hard, Para and Dia. One mineral in one column is a component, for example "SD magnetite".
- **Step 3. Properties.** Each component receives a grain-size distribution, Ms, susceptibility, Mrs/Ms, a median coercivity and its spread, and the fraction of its grains that can hold a remanence.
- **Step 4. Experiments.** Each tab adds the responses of all components. The sum is linear: components do not interact.
- **Step 5. Plots and results.** Most curves are normalized to their maximum. The results boxes and exports give absolute values per kilogram.

## 3 From the Mixture Table to Components

### 3.1 Abundance

```
φᵢ = (mᵢ/ρᵢ) / Σⱼ (mⱼ/ρⱼ)          ρ_mix = Σᵢ φᵢ ρᵢ
```

φ is the volume fraction, m the mass fraction and ρ the mineral density. In the default basis, Magnetic fraction %, rows 1–7 are the relative masses of the magnetic minerals and rows 8–9 divide the matrix. The concentration links both groups. If it is Unknown, the model contains only magnetic minerals and results are "per kg of magnetic minerals". "Relative model %" is treated as volume %.

### 3.2 Grain size

The size you type is the **median** of a log-normal distribution of equivalent-sphere diameters (A: natural distributions may have several modes). The size spread CV sets its width:

```
σ = √[ln(1 + CV²)]          CV = 0.35 by default (U, range 5–200 %)
```

### 3.3 Domain limits

Domain states change gradually with size, so the limits are smooth steps on a logarithmic size scale:

```
S(d) = 1 / {1 + exp[−(ln d − ln d_limit)/σ_b]}          σ_b = 0.75·√[ln(1 + CV_b²)], kept between 0.08 and 0.60
```

CV_b is the boundary spread (U, 20 % by default). The logistic shape and the factor 0.75 are assumptions (A).

**Table 2. Size limits between domain states (nm).**

| Mineral | SP/SD | SD/PSD | PSD/MD | Basis |
|---|---|---|---|---|
| Magnetite | 30 | 100 | 1000 | A: rounded, magnetite-like |
| Titanomagnetite | 30–35 | 100–150 | 1000–1500 | I/A: linear from TM0 to TM60 |
| Maghemite | 25 | 80 | 800 | A |
| Greigite | 35 | 150 | 1000 | A |
| Pyrrhotite | 20 | 200 | 2000 | A; no SP column |
| Hematite | 27.5 | – | – | L: Jiang et al. (2014); all larger grains are "Hard" |
| Goethite | 58.7 | – | – | D: 35 × 110 nm rods (Jiang et al. 2026) as an equal-volume sphere |

**These limits are lower than some published PSD/MD boundaries (for example 15 µm, against 1 µm here).** The model value separates coercivity behavior, not observed domain structure. Published values differ widely.

"Domains from size" also gives a fixed "Hard" share to ferrimagnets: 5 %, or 10 % for greigite and pyrrhotite and 3 % for maghemite (A). It gives hematite a 10 % and goethite a 5 % induced (Para) share (A).

**When the table and the size disagree.** You may assign, for example, 10 % MD to a row with a median of 80 nm. The size distribution cannot supply those grains. The model then takes the missing part from typical MD sizes, spread evenly on a logarithmic scale over the MD window (A).

## 4 Mineral Properties

**Table 3. Room-temperature properties in the library.**

| Mineral | Ms (kA/m) | χ (10⁻⁶ m³/kg) | B½ (mT) | n | d_ref (nm) | Labels |
|---|---|---|---|---|---|---|
| Magnetite | 480 | 596 | 50 | 0.27 | 60 | Ms, χ: L; B½: L; n: D |
| Titanomagnetite TM35 | 286 | 365 | 62 | 0.27 | 83 | Ms: D; χ, B½, d_ref: I; n: X |
| Maghemite | 380 | 360 | 55 | 0.27 | 40 | Ms, χ: L; B½, d_ref: A; n: X |
| Hematite | 2.5 | 0.6 | 400 | 0.25 | 500 | Ms, χ, B½: L; n, d_ref: A |
| Goethite | 0.43 | 0.7 | 4000 | 0.20 | 1000 | Ms, χ, B½: L (wide ranges); n, d_ref: A |
| Greigite | 239 | 320 | 70 | 0.27 | 120 | Ms, χ, B½: L; d_ref: A; n: X |
| Pyrrhotite (Fe₇S₈) | 80 | 30 | 95 | 0.44 | 200 | L/D: Dunlop (2021); Dekkers (1988) |
| Paramagnetic silicate | 0 | 0.15 | – | – | – | L: typical illite or chlorite |
| Quartz/calcite | 0 | −0.0053 | – | – | – | L: mean of both |

B½ is the field at which half of the remanence is acquired (the median remanence coercivity) of the finest stable grains. Sources: Dunlop & Özdemir (1997); Dunlop (2021); Dearing (1999); Dekkers (1988); Chang et al. (2008); Roberts et al. (2011); Kruiver et al. (2001); Egli (2004). The ranges are wide for some minerals: published goethite Ms varies more than tenfold.

**Table 4. Values that depend on the domain column.**

| Property | SP | SD | PSD | MD | Hard | Labels |
|---|---|---|---|---|---|---|
| Mrs/Ms, ferrimagnets | 0.50\* | 0.50 | 0.18 | 0.02 | 0.50 | L magnetite; X others; Hard: A |
| Mrs/Ms, hematite | 0.60\* | – | – | – | 0.60 | L |
| Mrs/Ms, goethite | 0.50\* | – | – | – | 0.50 | A |
| κ relative to SD, ferrimagnets | 1.68 | 1 | 1 | 1 | 0.30 | SP: L magnetite, X others; Hard: A |
| B½ multiplier, ferrimagnets | 0.35 | 1 | 1 | 1 | 3 | SP: D; Hard: A |
| Spread DP (log₁₀ units) | 0.31 | 0.15 | 0.36 | 0.40 | 0.25 | L (Egli 2004); Hard: A |

\* For blocked grains only; the blocked fraction is calculated in Section 5.2. Hematite uses DP 0.44 and goethite 0.40 (L). For SP hematite the model uses κ = 0.85 × bulk (D). For SP goethite only 18 % of κ comes from grains that relax (D).

### 4.1 Titanomagnetite

The selector sets x in Fe₃₋ₓTiₓO₄ from 0.10 to 0.60.

```
Tc = 578 − 580x − 150x²  (°C)
Ms(20 °C) = 480·(1 − x)·[(1 − T/Tc)/(1 − T/Tc₀)]^0.43  (kA/m; T in kelvin; Tc₀ = magnetite)
ρ = 5.17 − 0.39x  (g/cm³)
```

Tc follows Bleil & Petersen (1982) and Lattard et al. (2006), as used by Jackson & Bowles (2018) (L). Ms is a calculation that assumes a linear loss of moment with Ti (D); for TM60 it gives 146 kA/m, against published values of 125–141. Susceptibility, B½, d_ref, K, field dependence and domain limits change linearly from magnetite to the values used for TM60 (I). Micromagnetic results show that the real domain limits do not change linearly (Cych et al. 2024).

## 5 The Shared Building Blocks

### 5.1 Coercivity

Each component has a distribution of switching fields. The app uses a cumulative log-Gaussian curve (Robertson & France 1994; Kruiver et al. 2001):

```
F(B) = ½·{1 + erf[(log₁₀B − log₁₀B½)/(√2·DP)]}
```

F(B) is the fraction of grains that switch in a field up to B. Hysteresis, IRM, backfield, ARM, AF and Lowrie curves all use this function, with the same B½ and DP. That is why the tabs agree with each other. Coarser grains switch more easily:

```
B½(d) = B½,ref · M_dom · M_shape          for d ≤ d_ref
B½(d) = B½,ref · (d_ref/d)ⁿ · M_dom · M_shape          for d > d_ref
```

The size factor is never below 0.1 (A). d is the geometric mean size of the component. For magnetite, n = 0.27 reproduces about 30 mT at 0.4 µm and 10–18 mT for MD grains (D). Using this exponent for maghemite, greigite and titanomagnetite is an extrapolation (X).

**Grain shape.** ShapeID selects a sphere, a 3:3:1 plate, a 3:1:1 rod or an 8:1:1 needle. The difference between the demagnetizing factors, ΔN, is calculated exactly for these ellipsoids (L). Its effect on the measurements is set by chosen factors (A):

```
M_shape = 1 + 0.50ΔN     Mrs × (1 + 0.20ΔN)     ARM × (1 + 0.35ΔN)
```

### 5.2 Blocking: which grains hold a remanence?

Thermal energy can flip small grains. The relaxation time follows Néel (1949):

```
τ = τ₀ · exp[K(T)·V/(k_B·T)]          τ₀ = 10⁻⁹ s (A: published values are about 10⁻⁹–10⁻¹⁰ s)
```

A grain is blocked when τ is longer than the measurement. The blocking temperature Tb solves:

```
K(Tb)·V/(k_B·Tb) = ln(t/τ₀)
K(T) = K₂₀ · [Ms(T)/Ms(20 °C)]ᵐ          Ms(T) ∝ (1 − T/Tc)^β
```

This is the principle of the Pullaiah et al. (1975) nomograms. The equation is solved numerically for each of 600 grain sizes. The stable fraction of a component is the share of its grains blocked at 20 °C for 100 s (A: representative JR-6 time). Around each Tb the model uses a smooth step 5 °C wide (A).

**Table 5. Blocking parameters.**

| Mineral | K₂₀ (kJ/m³) | m | β | Ceiling (°C) | Labels |
|---|---|---|---|---|---|
| Magnetite | 13 | 2 | 0.43 | 580 | K₂₀: A; m, β, ceiling: L |
| Titanomagnetite TM35 | 10.1 | 2 | 0.43 | 357 | K₂₀: I/A; m, β: X |
| Maghemite | 13 | 2 | 0.43 | 600 | K₂₀: X; m, β: X; ceiling: A |
| Hematite | 9.4 | 4 | 0.50 | 675 | K₂₀: D (27.5 nm limit); m: L; β: A |
| Goethite | 0.97 | 4 | 0.50 | 120 | K₂₀: D (59 nm limit); m: X; ceiling: L |
| Greigite | 13 | 2 | 0.43 | 330 | K₂₀, m, β: X |
| Pyrrhotite | 20 | 2 | 0.43 | 325 | K₂₀: A; m, β: X |

The K₂₀ values are **effective** values. For hematite and goethite they were adjusted so that the model reproduces the published size limit; they are not measured anisotropy constants. The theory is valid for single-domain grains. Using it for PSD grains is an extrapolation (X). MD grains use a different, empirical rule (Section 6.7).

## 6 What Each Tab Calculates

In the equations, w = φ × (domain fraction) is the volume fraction of a component and s is its stable fraction.

### 6.1 χ(f), Tab 1

```
κ(f) = Σ w·κ·⟨r + (1 − r)/[1 + (2πfτ)²]⟩     for SP grains, with r = 1/ln(τ/τ₀)
```

The average ⟨ ⟩ is taken over the SP size distribution. r is the small susceptibility that remains when a grain is blocked (Néel 1949; Egli 2009) (L). SD, PSD, MD, Hard, Para and Dia components do not depend on frequency (L between 465 and 4650 Hz; X outside). A very narrow size distribution can give χfd near 24 %, higher than in nature.

### 6.2 χ(H), Tab 2

```
κ(H) = κ₀·(1 + β_R·H_eff)          H_eff = 600·tanh{[√(H² + 30²) − 30]/600}  (A/m)
```

This is Rayleigh’s law for grains with domain walls. β_R is set so that the model gives the published increase between 30 and 300 A/m, k_Hd: magnetite, maghemite and greigite 0.5 %; titanomagnetite 0.5 % at TM0 to 20 % at TM60 (I); pyrrhotite 4 % at 30 µm to 45 % at 250 µm (L, power law; capped at 45 %); hematite 0 below 15 µm to 65 % at 1 mm (I). PSD grains take half the MD value (A). The 600 A/m limit, which slows the increase at high field, is an assumption (A). SP grains follow the Langevin function (L).

### 6.3 AMS, Tab 3

Each component receives a small tensor. MD and PSD grains use k = 1/(N + 1/κᵢ), so the long axis has the highest susceptibility (normal fabric). SD grains have the lowest susceptibility along the long axis (inverse fabric; Ferré 2002). Hematite and pyrrhotite use a basal plane 100 times more susceptible than the c-axis (A). Paramagnetic silicates use P = 1.3 (D). The "Anisotropy strength" slider mixes each tensor with an isotropic one: 0 is random, 50 % is the maximum.

**One alignment degree is used for all minerals (A).** The ferrimagnetic susceptibility is also multiplied by 1 + a·cos 2θ, where a is the anisotropy strength and θ the angle between the field and the easy axis (A). At the default settings this is +9 %. It does not apply to Ms or remanence. The model gives no scatter between specimens and no confidence ellipses.

### 6.4 Hysteresis and Day plot, Tab 4

Each component has an irreversible part, which switches, and a reversible part, which returns to zero with the field (after Fabian & von Dobeneck 1997). For the descending branch:

```
M(B) = Ms·r·F(B_max) + Ms·(1 − r)·tanh(B/B_rev)          for B ≥ 0
M(B) = Ms·r·[F(B_max) − 2F(|B|)] + Ms·(1 − r)·tanh(B/B_rev)          for B < 0
r = (Mrs/Ms)·s·(1 + 0.20ΔN), at most 0.95          B_rev = μ₀·Ms·(1 − r)/κ
```

B_rev is chosen so that the reversible slope at the origin equals the susceptibility of the component (D). The tanh shape is an assumption (A): real loops approach saturation more slowly. The maximum field is 1005 mT, as in the VFTB. Minerals that are not saturated at that field, such as hematite and goethite, are not corrected; they appear as unsaturated, as in the laboratory. Hc is read from the loop and Hcr from the backfield of the same components, so Hcr/Hc is a result, not an input. A line of slope κ adds the paramagnetic and diamagnetic parts.

### 6.5 IRM, backfield, S-ratio and HIRM, Tab 5

```
IRM(B) = Σ w·Ms·r·F(B)          Backfield: Σ w·Ms·r·[F(B_sat) − 2F(|B|)]
S = −IRM₋₃₀₀/SIRM          HIRM/SIRM = ½·(1 + IRM₋₃₀₀/SIRM)
```

SIRM is the IRM at your highest step, not a perfect saturation. IRM₋₃₀₀ is interpolated linearly between backfield steps (I); include a −300 mT step to avoid this.

### 6.6 ARM and AF demagnetization, Tabs 6 and 7

```
ARM(B) = Σ w·Ms·r·e·H_bias·(1 + 0.35ΔN)·F(B)          H_bias = bias/μ₀
AF: M(B) = Σ w·Ms·(Mrs/Ms)·s·[1 − F(B)]
```

e is the ARM efficiency, χARM/SIRM, in 10⁻³ m/A: SD 2 (D, within a published range of about 1–5); blocked SP 1.3 (D); PSD 0.4 (A); MD 0.1 (D); Hard ferrimagnets 2 (A); hematite and goethite 0.1 (A). ARM is taken as proportional to the bias field, which is reasonable up to about 100 µT.

**What matters most.** Each value was changed in turn and eight sediment presets were recalculated. Halving or doubling the PSD value changed χARM/SIRM by −10 to +19 %. Multiplying the hematite and goethite values by ten had no visible effect. Halving the SD value reduced it by 40–47 %. The SD value is therefore the first one to calibrate with LAMP samples.

AF demagnetization uses the IRM switching fields (A). Real AF and IRM curves of the same grains differ because of thermal effects and interactions. Above the ARM peak field the curve falls by up to 4 % for display (A).

### 6.7 Thermal demagnetization and Lowrie test, Tabs 8 and 11

For SP, SD, PSD and Hard grains, the remanence left after each step is the share of grains whose blocking temperature, for the plateau time you set (U, 50 min by default), is above the step. The curve starts at 1 because it is divided by the remanence at 20 °C. The starting remanence is an IRM-like one; the app does not model how a TRM or DRM was acquired.

MD grains use a smooth step centered on the Curie temperature, with a chosen width of 30–50 °C (A). It does not depend on time. The geological curve repeats the calculation for 100 000 years; this extends the laboratory equation by many orders of magnitude in time (X).

The Lowrie test applies 2.7 T, 0.4 T and 0.1 T along three axes. The app calculates the switching of randomly oriented Stoner–Wohlfarth grains (600 directions × 21 coercivities) and then heats each part with the same blocking model (L for SD grains; X for PSD and MD).

### 6.8 χ(T) and M(T), Tabs 9 and 10

**These two tabs are the most schematic part of the app.** They show where the transitions occur; the shapes and heights are mostly chosen.

- **High-temperature χ(T).** Ferrimagnetic susceptibility falls as a smooth step at Tc, with a chosen width of 30–50 °C (A). A Hopkinson peak of 20 % is placed 25 °C below Tc for every mineral and grain size (A). Alteration losses on heating and gains on cooling are fixed percentages (A).
- **Low-temperature χ(T).** The Verwey transition is a step at 120 K (−153 °C) and the Morin transition a step at 263 K (−10 °C). The temperatures are literature values (L); amplitudes and widths are chosen (A). A linear increase of 10 % per 221 °C of cooling is also chosen (A). The curve starts at −192 °C, the limit of the CS-L. Paramagnetic silicates follow the Curie law, 1/T (L).
- **M(T).** Ms(T) = Ms₀(1 − T/Tc)^β above 20 °C (L for magnetite, X for the others). Below 20 °C, Ms keeps rising with the same initial slope, which falls to zero at −123 °C; magnetite gains 5.5 % down to the Verwey transition, as measured (L; Özdemir, 2000), and the others follow the same rule (X). The curve starts at −180 °C, the limit of the VFTB with liquid nitrogen. Below the Verwey transition magnetite is harder to saturate, so the magnetization in the field drops: 7 % at 0.4 T (L; 6.7–7.5 % in two crystals; Özdemir, 2000). For other fields the drop is taken as proportional to 1/B, with a maximum of 33 % (A). The response to the applied field is a simple ratio, B/(3B½), limited to 1 (A). M(T) does not include paramagnetic minerals; in clay-rich samples they grow as 1/T on cooling and can hide the Verwey step.

Low- and high-temperature curves are calculated separately and scaled to meet at 20 °C.

### 6.9 FORC, Tab 12

**This tab is a drawing, not a calculation of a FORC experiment.** Each component adds a smooth oval at its coercivity. The vertical position and spread of each domain state are fixed numbers (A). Use it to learn where signals plot. Do not compare it quantitatively with data.

## 7 Interpolations and Extrapolations

**Table 6. Interpolations (I).**

| Where | How | Consequence |
|---|---|---|
| Titanomagnetite χ, B½, d_ref, K, k_Hd, domain limits | Linear in x between TM0 and TM60 | Values between the ends are not measured |
| Hematite k_Hd, 15 µm to 1 mm | Linear in the logarithm of size | Affects χ(H) of coarse hematite only |
| S-ratio and HIRM at −300 mT | Linear between backfield steps | Small if a −300 mT step exists |
| Hc, Hcr, B½, MDF, T50 | Linear between points where the curve crosses the level | Depends on your steps |
| Derivative curves | Cubic spline (about 100 points per step), then Gaussian smoothing of 15 points (U, 3–40) | Peaks between steps can be artefacts; compare with the original points |

**Table 7. Extrapolations (X).**

| Where | Measured for | Used for |
|---|---|---|
| Mrs/Ms of PSD and MD grains | Magnetite | All ferrimagnetic minerals, including sulfides |
| SP susceptibility ratio 1.68 | Magnetite | All ferrimagnetic minerals |
| Coercivity–size exponent 0.27 | Magnetite | Titanomagnetite, maghemite, greigite |
| β = 0.43 and m = 2 | Magnetite | Titanomagnetite, maghemite, greigite, pyrrhotite |
| m = 4 | Hematite | Goethite |
| Single-domain blocking theory | SD grains | PSD grains |
| Blocking equation at 100 000 years | Laboratory times | Geological curve of Tab 8 |
| Rayleigh increase above about 300 A/m | 30–300 A/m | Up to 750 A/m, slowed by the 600 A/m term |
| Frequency independence of stable grains | 465–4650 Hz | Plot range 10–10 000 Hz |

## 8 Values Fixed by Choice

These numbers have no direct measurement behind them. They are the first candidates to replace when LAMP data become available.

**Table 8. Fixed assumptions, and what they affect.**

| Assumption | Value | Affects | Importance |
|---|---|---|---|
| Components add without interacting | – | All tabs, ARM most | High |
| Domain size limits (Table 2) | 30, 100, 1000 nm for magnetite | Domains from size; coercivity | High |
| ARM efficiency of SD grains | 2 × 10⁻³ m/A | Tab 6 | High |
| Orientation factor for susceptibility (see Section 6.3) | 1 + a·cos 2θ | Absolute χ in Tabs 1 and 2 | Medium for absolute χ |
| K₂₀ of magnetite, pyrrhotite | 13; 20 kJ/m³ | Tabs 1, 8, 11; SP stability | Medium |
| Shape factors | 0.50; 0.20; 0.35 | Coercivity, Mrs, ARM | Medium |
| Hard share of ferrimagnets, and its coercivity | 3–10 %; 3 × B½ | S-ratio, HIRM | Medium |
| B½ of titanomagnetite (TM60) and maghemite | 70; 55 mT | Tabs 4–7, 11 | Medium |
| tanh approach to saturation | – | Loop shape | Medium |
| Curie step widths; Hopkinson peak | 30–50 °C; 20 % | Tabs 8 (MD), 9 | Medium for shape |
| Alteration on heating and cooling | 15–55 % | Tab 9 | Medium for shape |
| Verwey and Morin amplitudes in χ(T) | ±20 %; 25 % | Tab 9 | Medium for shape |
| Verwey drop in M(T) for fields other than 0.4 T | 7 % × 0.4 T/B, up to 33 % | Tab 10 | Medium for shape |
| M(T) field response | B/(3B½) | Tab 10 | Medium for shape |
| Goethite remanence loss near 315 °C | 35 % | Tab 8 | None: goethite is already unblocked at 120 °C |
| PSD field dependence | half of MD | Tab 2 | Low |
| ARM efficiency: PSD, hematite, goethite | 0.4; 0.1; 0.1 × 10⁻³ m/A | Tab 6 | Low in mixtures |
| FORC positions and widths | fixed | Tab 12 | Drawing only |

## 9 Values You Can Change

**Table 9. User controls, ranges and defaults (U).**

| Control | Range | Default | Limited by |
|---|---|---|---|
| Magnetic mineral concentration | 10⁻⁶–100 mass % | Unknown | – |
| Titanomagnetite composition | TM10–TM60, 7 options | TM35 | Tc formula and data |
| Size spread | 5–200 % | 35 % | Choice |
| Boundary spread | 5–100 % | 20 % | Choice |
| ShapeID | 1–4 | Per mineral | Four fixed shapes |
| Anisotropy strength; field angle | 0–50 %; 0–90° | 12 %; 20° | Choice |
| ARM bias field | 1–500 µT | 50 µT | LDA5/PAM1; linear to about 100 µT |
| ARM peak field; AF steps | 5–200 mT; 0–200 mT | 100 mT; – | LDA5 |
| IRM and backfield steps | 3–2700 mT | – | IM-10-30, coils #1 to #3 |
| M(T) field; temperature | 1–1000 mT; −180 to 800 °C (steps from 20 °C) | 400 mT | VFTB with liquid nitrogen |
| Thermal plateau time | 0.1–600 min | 50 min | TD-48 practice |
| Derivative smoothing | 3–40 points | 15 | Choice |

## 10 Known Limitations

- **No magnetostatic interactions.** Real clusters and magnetofossil aggregates can have lower ARM and different FORC, AF and Mrs/Ms.
- **Shape is treated slightly differently in AF demagnetization than in IRM.** IRM includes the factor 1 + 0.20ΔN and AF does not. The effect on normalized curves is small.
- **No vortex-state physics.** PSD is an average behavior between SD and MD.
- **No oxidation, exsolution, stress or Al and Mg substitution.**
- **No laboratory data yet.** Modules to import and use laboratory data are under development. This version imports only Bartington MS2B dual-frequency files.
- **Not yet calibrated with LAMP measurements.** The values come from published work on other samples.

**Table 10. What each tab is good for.**

| Tab | Confidence | Use it for |
|---|---|---|
| 1 χ(f) | Moderate to good | Effect of SP grains on χfd |
| 2 χ(H) | Moderate | Which minerals can be field-dependent |
| 3 AMS | Moderate, qualitative | Normal, inverse and mixed fabrics |
| 4 Hysteresis, 5 IRM | Moderate to good for magnetite; moderate for others | Trends with size and mineral; planning steps and fields |
| 6 ARM | Trends moderate; absolute values low | Relative role of fine grains |
| 7 AF demagnetization | Moderate | Soft and hard fractions; choice of steps |
| 8 Thermal, 11 Lowrie | Moderate for SD; low for PSD and MD | Unblocking order of minerals; effect of holding time |
| 9 χ(T), 10 M(T) | Temperatures good; shapes low | Recognizing Curie, Verwey and Morin temperatures |
| 12 FORC | Drawing only | Learning where signals plot |

## 11 Where to Find It in the Code

**Table 11. Main functions.**

| Function | Content |
|---|---|
| mineralProperties, addCalibratedProperties | Tables 3 and 4, with sources in the comments |
| applyTitanoComposition | Titanomagnetite equations |
| addRelaxationDefaults | Table 5 |
| domainThresholdsNm, domainMembershipCurves | Table 2 and the smooth limits |
| getMixtureState | Builds all components from the table |
| componentCoercivity, coercivityFromSize, clgCDF | Section 5.1 |
| blockingTemperatureKT, stableRemanenceFraction | Section 5.2 |
| modelFrequencyChi, modelFieldChi, modelAMS | Tabs 1–3 |
| modelHysteresis, modelIRM, modelARM, modelAF | Tabs 4–7 |
| modelThermalDemag, modelLowrie3Axis | Tabs 8 and 11 |
| modelFullChiT, modelMT, modelFORCConcept | Tabs 9, 10 and 12 |
| absoluteMixtureProperties | Absolute values per kilogram |

The history of the model is in `CHANGELOG.txt`.

**How it was checked.** The calculation functions were run outside the interface in GNU Octave and compared with limiting cases, for example Mrs/Ms = 0.5 for SD magnetite, χfd = 0 without SP grains and no goethite remanence above about 140 °C. These tests show that the code does what this document says. They do not replace a comparison with measured samples.

## 12 References

- Bishop, S., & Egli, R. (2011). Discovery prospects for a supernova signature of biogenic origin. Icarus, 212(2), 960-962. Preprint: https://arxiv.org/abs/1010.5109
- Chang, L., Roberts, A. P., Tang, Y., Rainford, B. D., Muxworthy, A. R., & Chen, Q. (2008). Fundamental magnetic parameters from pure synthetic greigite (Fe₃S₄). Journal of Geophysical Research, 113, B06104. https://doi.org/10.1029/2007JB005502
- Clark, D. A. (2016). Field-dependent susceptibility of rocks and ores: Implications for magnetic petrophysics and magnetic modelling. ASEG Extended Abstracts, 2016, 1-9. https://doi.org/10.1071/ASEG2016ab233
- Cych, B., Paterson, G. A., Nagy, L., Williams, W., & Moskowitz, B. (2024). Magnetic domain states and critical sizes in the titanomagnetite series. Journal of Geophysical Research: Solid Earth, 129(6), e2024JB028805. https://doi.org/10.1029/2024JB028805
- Dearing, J. A. (1999). Environmental magnetic susceptibility: Using the Bartington MS2 system (2nd ed.). Chi Publishing.
- Dekkers, M. J. (1988). Magnetic properties of natural pyrrhotite Part I: Behaviour of initial susceptibility and saturation-magnetization-related rock-magnetic parameters in a grain-size dependent framework. Physics of the Earth and Planetary Interiors, 52, 376-393. https://doi.org/10.1016/0031-9201(88)90129-X
- Dunlop, D. J. (2021). Magnetic hysteresis of magnetite, pyrrhotite and hematite at high temperature. Geophysical Journal International, 225(1), 1-14. https://doi.org/10.1093/gji/ggaa569
- Dunlop, D. J., & Özdemir, Ö. (1997). Rock magnetism: Fundamentals and frontiers. Cambridge University Press. https://doi.org/10.1017/CBO9780511612794
- Egli, R. (2004). Characterization of individual rock magnetic components by analysis of remanence curves, 1. Unmixing natural sediments. Studia Geophysica et Geodaetica, 48, 391-446. https://doi.org/10.1023/B:SGEG.0000020839.45304.6d
- Egli, R. (2009). Magnetic susceptibility measurements as a function of temperature and frequency I: Inversion theory. Geophysical Journal International, 177(2), 395-420. https://doi.org/10.1111/j.1365-246X.2009.04081.x
- Fabian, K., & von Dobeneck, T. (1997). Isothermal magnetization of samples with stable Preisach function: A survey of hysteresis, remanence, and rock magnetic parameters. Journal of Geophysical Research, 102(B8), 17659-17677. https://doi.org/10.1029/97JB01051
- Ferré, E. C. (2002). Theoretical models of intermediate and inverse AMS fabrics. Geophysical Research Letters, 29(7), 1127. https://doi.org/10.1029/2001GL014367
- Hrouda, F., Chlupáčová, M., & Mrázová, S. (2006). Low-field variation of magnetic susceptibility as a tool for magnetic mineralogy of rocks. Physics of the Earth and Planetary Interiors, 154(3-4), 323-336. https://doi.org/10.1016/j.pepi.2005.09.013
- Jackson, M., & Bowles, J. (2018). Malleable Curie temperatures of natural titanomagnetites: Occurrences, modes, and mechanisms. Journal of Geophysical Research: Solid Earth, 123(2), 921-940. https://doi.org/10.1002/2017JB015193
- Jackson, M., Moskowitz, B., Rosenbaum, J., & Kissel, C. (1998). Field-dependence of AC susceptibility in titanomagnetites. Earth and Planetary Science Letters, 157(3-4), 129-139. https://doi.org/10.1016/S0012-821X(98)00032-6
- Jiang, Z., Liu, Q., Dekkers, M. J., Colombo, C., Yu, Y., Barrón, V., & Torrent, J. (2014). Ferro and antiferromagnetism of ultrafine-grained hematite. Geochemistry, Geophysics, Geosystems, 15(6), 2699-2712. https://doi.org/10.1002/2014GC005377
- Jiang, Z., Song, H., Roberts, A. P., Barrón, V., Torrent, J., Dekkers, M. J., Li, S., Zhang, Y., Zhang, J., Zhou, L., Chen, Y., & Liu, Q. (2026). Minimum grain size limit for paleomagnetically stable goethite. Journal of Geophysical Research: Solid Earth, 131(5), e2025JB033286. https://doi.org/10.1029/2025JB033286
- Kent, D. V., & Miller, J. D. (1987). Redbeds and thermoviscous magnetization theory. Geophysical Research Letters, 14(4), 327-330. https://doi.org/10.1029/GL014i004p00327
- Kruiver, P. P., Dekkers, M. J., & Heslop, D. (2001). Quantification of magnetic coercivity components by the analysis of acquisition curves of isothermal remanent magnetisation. Earth and Planetary Science Letters, 189(3-4), 269-276. https://doi.org/10.1016/S0012-821X(01)00367-3
- Lattard, D., Engelmann, R., Kontny, A., & Sauerzapf, U. (2006). Curie temperatures of synthetic titanomagnetites in the Fe-Ti-O system: Effects of composition, crystal chemistry, and thermomagnetic methods. Journal of Geophysical Research, 111, B12S28. https://doi.org/10.1029/2006JB004591
- Lowrie, W. (1990). Identification of ferromagnetic minerals in a rock by coercivity and unblocking temperature properties. Geophysical Research Letters, 17(2), 159-162. https://doi.org/10.1029/GL017i002p00159
- Martín-Hernández, F., & Hirt, A. M. (2003). The anisotropy of magnetic susceptibility in biotite, muscovite and chlorite single crystals. Tectonophysics, 367(1-2), 13-28. https://doi.org/10.1016/S0040-1951(03)00127-6
- Néel, L. (1949). Theorie du trainage magnetique des ferromagnetiques en grains fins avec applications aux terres cuites. Annales de Geophysique, 5, 99-136.
- Özdemir, Ö. (2000). Coercive force of single crystals of magnetite at low temperatures. Geophysical Journal International, 141(2), 351-356. https://doi.org/10.1046/j.1365-246x.2000.00081.x
- Özdemir, O., & Dunlop, D. J. (1996). Thermoremanence and Néel temperature of goethite. Geophysical Research Letters, 23(9), 921-924. https://doi.org/10.1029/96GL00904
- Özdemir, O., & Dunlop, D. J. (2014). Hysteresis and coercivity of hematite. Journal of Geophysical Research: Solid Earth, 119, 2582-2594. https://doi.org/10.1002/2013JB010739
- Pullaiah, G., Irving, E., Buchan, K. L., & Dunlop, D. J. (1975). Magnetization changes caused by burial and uplift. Earth and Planetary Science Letters, 28(2), 133-143. https://doi.org/10.1016/0012-821X(75)90221-6
- Roberts, A. P., Chang, L., Rowan, C. J., Horng, C.-S., & Florindo, F. (2011). Magnetic properties of sedimentary greigite (Fe₃S₄): An update. Reviews of Geophysics, 49, RG1002. https://doi.org/10.1029/2010RG000336
- Roberts, A. P., Tauxe, L., Heslop, D., Zhao, X., & Jiang, Z. (2018). A critical appraisal of the "Day" diagram. Journal of Geophysical Research: Solid Earth, 123(4), 2618-2644. https://doi.org/10.1002/2017JB015247
- Roberts, A. P., Zhao, X., Heslop, D., Abrajevitch, A., Chen, Y.-H., Hu, P., Jiang, Z., Liu, Q., & Pillans, B. J. (2020). Hematite (alpha-Fe2O3) quantification in sedimentary magnetism: Limitations of existing proxies and ways forward. Geoscience Letters, 7, 8. https://doi.org/10.1186/s40562-020-00157-5
- Robertson, D. J., & France, D. E. (1994). Discrimination of remanence-carrying minerals in mixtures, using isothermal remanent magnetisation acquisition curves. Physics of the Earth and Planetary Interiors, 82, 223-234. https://doi.org/10.1016/0031-9201(94)90074-4
- Rochette, P., Mathe, P.-E., Esteban, L., Rakoto, H., Bouchez, J.-L., Liu, Q., & Torrent, J. (2005). Non-saturation of the defect moment of goethite and fine-grained hematite up to 57 Teslas. Geophysical Research Letters, 32, L22309. https://doi.org/10.1029/2005GL024196
- Stoner, E. C., & Wohlfarth, E. P. (1948). A mechanism of magnetic hysteresis in heterogeneous alloys. Philosophical Transactions of the Royal Society A, 240(826), 599-642. https://doi.org/10.1098/rsta.1948.0007
- Zhang, Q., Roberts, A. P., Ge, S., Liu, Y., Liu, J., Liu, S., Tang, X., Wang, H., Wang, D., Li, J., & Liu, Q. (2022). Interpretation of anhysteretic remanent magnetization carriers in magnetofossil-rich marine sediments. Journal of Geophysical Research: Solid Earth, 127(11), e2022JB024432. https://doi.org/10.1029/2022JB024432

## Authorship

Rodrigo A. Fernández conceived, designed and directed the project, manually wrote the initial code, and tested every version. The final version of the code, GUI implementation, and documentation were written and cross-checked with assistance from ChatGPT and Claude.

Universidad de Chile\
<https://orcid.org/0000-0003-4226-6010>
