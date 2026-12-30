# Sediment presets

## Purpose

The presets provide starting hypotheses for forward modeling and experiment planning. They are not universal sediment-facies definitions and are not intended to replace measured mineralogical, granulometric, petrographic, or magnetic data.

The **Mx %** column is the simplified model abundance across the nine represented phases. The **size nm** column refers to the modeled mineral or magnetic-carrier particle size; it does not necessarily equal the bulk sediment grain-size class because fine magnetic inclusions can occur in much coarser silt or sand grains.

## Built-in presets

| Preset | Main intent | Expected model emphasis |
|---|---|---|
| Marine clay + biogenic | Clay/biogenic-rich marine sediment | Strong para/dia dilution with a fine SD-rich magnetite carrier |
| Marine silt-VF sand | Silt to very-fine-sand marine sediment | Coarser detrital ferrimagnets and broader PSD-MD behavior |
| Marine volcanic | Volcanic siliciclastic provenance | Magnetite/titanomagnetite-rich, stronger ferrimagnetic response |
| Marine granitoid | Granitoid siliciclastic provenance | Quartz and paramagnetic silicate rich, relatively dilute ferrimagnetic fraction |
| Fine glacial | Fine fresh glacial flour | Fine detrital magnetite/titanomagnetite with PSD-dominant character |
| Glacimarine | Glacial detritus mixed with marine material | Mixed SD-PSD carriers and stronger clay/biogenic dilution than the fine-glacial endmember |
| Hemipelagic | Mixed terrigenous and biogenic settling | Fine detrital/biogenic magnetite, moderate clay and diamagnetic dilution |
| Pelagic + biogenic | Open-marine carbonate/silica-rich sediment | Very dilute terrigenous input with an SD-rich biogenic magnetite hypothesis |

## Hysteresis, backfield and ARM signature of each preset (model)

Values LAMP_M3E shows with the presets as shipped and default settings (titanomagnetite TM35, size spread 35 %, boundary spread 20 %, "Ellipsoid ΔN" shape model). They show how the presets order along the grain-size axis; they are not measured reference values.

| Preset | Hc (mT) | Hcr (mT) | Hcr/Hc | Mrs/Ms | S-ratio | HIRM (rel.) | χARM/SIRM (10⁻³ m/A) |
|---|---|---|---|---|---|---|---|
| Pelagic + biogenic | 47.3 | 62.4 | 1.32 | 0.45 | 0.985 | 0.007 | 1.87 |
| Marine clay + biogenic | 46.1 | 61.9 | 1.34 | 0.43 | 0.985 | 0.008 | 1.83 |
| Hemipelagic | 42.7 | 62.0 | 1.45 | 0.36 | 0.973 | 0.013 | 1.64 |
| Glacimarine | 35.4 | 57.2 | 1.61 | 0.28 | 0.972 | 0.014 | 1.41 |
| Fine glacial | 33.7 | 58.8 | 1.74 | 0.26 | 0.960 | 0.020 | 1.24 |
| Marine granitoid | 31.3 | 58.2 | 1.86 | 0.23 | 0.972 | 0.014 | 1.23 |
| Marine volcanic | 27.9 | 59.3 | 2.12 | 0.20 | 0.971 | 0.015 | 1.07 |
| Marine silt-VF sand | 24.1 | 56.8 | 2.36 | 0.17 | 0.969 | 0.015 | 0.95 |

Reading the table: the biogenic/pelagic presets plot highest on the Day plot (SD-rich magnetofossil hypothesis); the coarser detrital presets move down and to the right, and χARM/SIRM falls in the same order. With the Day et al. (1977) limits (SD/PSD at Mrs/Ms 0.5 and Hcr/Hc 1.5), the five glacial and detrital presets fall in the PSD field, and the three biogenic/pelagic presets plot left of it (Hcr/Hc < 1.5) but below the SD limit (Mrs/Ms < 0.5), outside every named field. None of these positions identifies true PSD grains: every preset is a mixture of SD, PSD and MD carriers, the classic Day-plot ambiguity (Roberts et al., 2018). Hcr varies little (57–62 mT) because magnetite dominates the remanence in every preset. The model has no magnetostatic interactions, so its χARM/SIRM values are upper estimates; natural samples are often lower.

## Concentration

A preset sets only the relative composition of the magnetic minerals and the split of the non-magnetic matrix. The concentration (mass % of magnetic minerals) is set separately: type it, or estimate it from a measured mass susceptibility. The values in the table above do not depend on it. Magnetite has an Ms about 200 times that of hematite, so S-ratios are close to 1 and HIRM is small in every preset.

## Interpretation cautions

- Provenance, redox state, diagenesis, weathering, sorting, and biological production can strongly modify any of these assemblages.
- Greigite is included only as a small optional component in selected marine endmembers; it should be increased only where independent evidence supports iron-sulfide formation.
- The pelagic and biogenic presets emphasize low concentration and fine SD carriers, but real pelagic records can undergo dissolution, oxidation, authigenesis, and remagnetization.
- Use the presets to decide which experiments may discriminate hypotheses, then revise them using susceptibility, ARM/IRM, hysteresis/backfield, Lowrie, thermal, low-temperature, microscopy, XRD, or other available evidence.
- A preset's Day-plot position is a property of the whole mixture; see [HYSTERESIS_PRIMER.md](HYSTERESIS_PRIMER.md) before reading it as a grain size.

## Literature basis for the qualitative tendencies

The preset logic follows broad environmental-magnetic observations (Liu et al., 2012): marine sediments can contain detrital, biogenic, and authigenic magnetic carriers; biogenic magnetite commonly contributes stable SD behavior in marine and hemipelagic sediments; pelagic carbonates can be strongly diluted by carbonate/silica while preserving magnetofossils; and fine glacial flour can be enriched in fresh fine magnetite/titanomagnetite relative to weathered or coarser detritus. The numerical abundances remain teaching defaults rather than literature-derived universal percentages.

## References
- Liu, Q., Roberts, A. P., Larrasoaña, J. C., Banerjee, S. K., Guyodo, Y., Tauxe, L., & Oldfield, F. (2012). Environmental magnetism: Principles and applications. *Reviews of Geophysics, 50*, RG4002. https://doi.org/10.1029/2012RG000393
- Roberts, A. P., Tauxe, L., Heslop, D., Zhao, X., & Jiang, Z. (2018). A critical appraisal of the "Day" diagram. *Journal of Geophysical Research: Solid Earth, 123*, 2618–2644. https://doi.org/10.1002/2017JB015247

## Choosing the titanomagnetite composition

The Titanomagnetite selector in the Model panel sets the composition (TM10–TM60). Tc and Ms change together: TM35 has Tc 357 °C and Ms 286 kA/m; TM60 has 176 °C and 146 kA/m. The default, TM35, is close to several subduction-zone volcanoes (Lascar 0.31, Soufrière Hills 0.29, Novarupta 0.35, Mt St Helens 0.37; Jackson & Bowles, 2018, doi:10.1002/2017JB015193). For your own samples, measure Tc and choose the closest value. Presets do not change the selector.

## Authorship

Rodrigo A. Fernández conceived, designed and directed the project, manually wrote the initial code, and tested every version. The final version of the code, GUI implementation, and documentation were written and cross-checked with assistance from ChatGPT and Claude.

Universidad de Chile\
<https://orcid.org/0000-0003-4226-6010>
