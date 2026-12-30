# Getting started

## Purpose

LAMP_M3E is a forward teaching and experiment-planning tool for sediment and rock magnetic characterization. It helps users explore how mineral mixtures, grain size, magnetic components, shape and experiment settings affect LAMP-style magnetic measurements.

LAMP_M3E does not fit measured data. A model response is a working hypothesis that must be checked with real experiments.

**Under development.** Modules to import and use laboratory data are under development. This version imports only Bartington MS2B dual-frequency files.

## Start the app

1. Install it as described in [INSTALL.txt](../INSTALL.txt). You need MATLAB R2023a or later; no toolboxes.
2. In MATLAB, open the folder that contains `LAMP_M3E.m`.
3. Type `LAMP_M3E` in the Command Window. The window opens with an example mixture.

## First try

1. Choose a preset, for example **Marine volcanic**, in the menu on the left. The table and the plots change.
2. Look at **Tab 0**: which mineral has the largest share of the mass, and which one has the largest share of the SIRM?
3. Open **Tab 4** (hysteresis and Day plot) and **Tab 5** (IRM).
4. Change one number in the table, press ENTER, then **Normalize table** and **Apply mixture**. See which curves changed.

If Ms, Mrs, Hc and Hcr are new to you, read the [hysteresis primer](HYSTERESIS_PRIMER.md) first.

## Basic GUI workflow

1. Choose an abundance basis. The default is **Magnetic fraction %**:
   - Rows 1–7 (magnetite to pyrrhotite): relative **mass %** of the magnetic minerals, summing to 100. This is what most experiments constrain.
   - Rows 8–9 (paramagnetic silicate, quartz/calcite): mass split of the non-magnetic matrix, summing to 100.
   - **Conc. (mass %)**: magnetic minerals as a percentage of the whole sample, or tick **Unknown**. With Unknown the model holds only the magnetic minerals: ratios, coercivities and temperatures are unchanged, and absolute values are per kg of magnetic minerals.
   - **Measured chi**: type a mass susceptibility (m³/kg, MS2 LF) or press **Use MS2B chi** (active MS2B dataset; needs basis and unit set in Data > MS2B options), then **Estimate conc.** The app solves χ = c·χ(magnetic fraction) + (1 − c)·χ(matrix) for c.
   - Relative model %, Volume % and Mass % (whole sample) are also available; switching basis converts the table.
2. Edit the Mineral Mixture Table. After changing a number, press ENTER so the value is registered and kept fixed during normalization.
   - If the mixture has titanomagnetite, choose its composition (TM10–TM60, default TM35) next to the abundance basis. Match it to your measured Curie temperature.
3. Press Normalize table. Edited values are treated as fixed percentages and the remaining values are scaled to complete 100%.
4. Press Apply mixture. Only then are the plots, results boxes and exports updated.
5. Use Tab 0 to inspect the grain-size distribution and soft domain-boundary assumptions. Its table compares each magnetic mineral's share of the magnetic **mass** with its share of **χ, Ms and SIRM**. Remanence experiments measure the signal shares: in the model, magnetite at 14 % of the magnetic mass carries about 95 % of the SIRM when the rest is hematite.
6. Move from non-destructive screening tabs toward remanence-altering and destructive/sacrificial tabs only as needed.
7. Use Save mixture for table-only mixtures, Save scenario file for complete sessions, and Export all for reproducible output packages.

## Reading the hysteresis and backfield tabs

- **Tab 4 (Hyst/Day)**: the loop gives Ms (saturation), Mrs (remanence at zero field) and Hc (field at M = 0 with the field on). The results box also shows absolute Ms and Mrs in Am²/kg. The Day point is Mrs/Ms against Hcr/Hc.
- **Tab 5 (IRM)**: the backfield curve gives Hcr (reverse field that leaves zero remanence), S-ratio and HIRM.
- Ms, Mrs, Hc and the Day point are read after removing the paramagnetic/diamagnetic slope, as you would do with a VFTB loop. The gray loop shows the uncorrected data; for dilute sediments the slope can dominate it. The Day-plot limits can be switched between Day et al. (1977) and Dunlop (2002).
- The "model vs measured" table on Tab 4 lists Ms, Mrs, Hc, Hcr and the two ratios. Type your measured Ms, Mrs (Am²/kg), Hc and Hcr (mT) into the Measured column to place your sample on the Day plot (blue diamond).
- Quick check: 100 % SD magnetite (80 nm) plots near Hcr/Hc 1.2, Mrs/Ms 0.5; MD magnetite (5 µm) near 4.4, 0.02; a 30 % SD + 70 % MD mix lands in the "PSD" field without any PSD grains.
- Full explanation for students: [HYSTERESIS_PRIMER.md](HYSTERESIS_PRIMER.md).

## Thermal demagnetization (Tab 8)

Enter the "Plateau hold (min)" value and press ENTER; the curves update immediately. The plateau is counted from when the target temperature is reached. The default (50 min) follows the LAMP TD-48 profile (15–25 min ramp, 45–60 min plateau, 10–15 min cooling). Curves are normalized to the modeled NRM at 20 °C, so they start at 1.

## Low-temperature M(T) (Tab 10)

The curve starts at −180 °C, the lower limit of the VFTB with liquid nitrogen, and shows the whole Verwey transition of magnetite (−153 °C). The step depends on the field: about 7 % at 0.4 T and larger in weaker fields. In real samples with much clay, paramagnetic minerals can hide it.

## Interpretation cautions

- Many y axes are relative or normalized; Tab 4 and the mixture summary also give absolute Ms, Mrs and χ from literature-calibrated mineral properties.
- Reference markers and Day-plot zones are guides, not automatic mineral or domain identifications.
- Derivative curves are visualization aids and do not add information beyond the modeled or measured points.
- Interpret magnetic mineralogy through convergent evidence from multiple experiments.

## Authorship

Rodrigo A. Fernández conceived, designed and directed the project, manually wrote the initial code, and tested every version. The final version of the code, GUI implementation, and documentation were written and cross-checked with assistance from ChatGPT and Claude.

Universidad de Chile\
<https://orcid.org/0000-0003-4226-6010>
