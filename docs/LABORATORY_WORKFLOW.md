# Laboratory workflow: which question does each experiment answer?

Limits of each instrument: [LAMP_EQUIPMENT.md](LAMP_EQUIPMENT.md). Modules to import and use laboratory data are under development. This version imports only Bartington MS2B dual-frequency files.

## Goal

Characterize the magnetic mineralogy and magnetic properties of sediments, sedimentary facies and rock types efficiently, starting with non-destructive screening and moving toward remanence-altering or destructive experiments only when they answer a specific question.

## A. Non-destructive screening

1. **Sample metadata**: core/sample code, depth in cm, lithology/facies, wet/dry state, mass, volume and orientation.
2. **Bulk susceptibility** using Bartington MS2 or KLY-5: rapid concentration/facies screening.
3. **Frequency-dependent susceptibility** using MS2B LF/HF and KLY-5 1220 Hz: screen for SP/near-SP relaxing grains.
4. **Field-dependent susceptibility chi(H)** using KLY-5: test low-field linearity and nonlinear SP/ferrimagnetic behavior.
5. **AMS** using KLY-5: characterize magnetic fabric, anisotropy, compaction/depositional fabric and orientation effects.

## B. Remanence and coercivity experiments

1. **NRM** using JR-6 before remanence-altering treatment.
2. **ARM/pARM proxy** using LDA5/PAM1 and JR-6 (LAMP plans to acquire the PAM1): fine stable SD/small PSD ferrimagnetic carriers.
3. **IRM/backfield** using IM-10-30 and JR-6 or VFTB: coercivity components, S-ratio, HIRM and **Hcr** (the reverse field at which the saturation remanence crosses zero).
4. **Hysteresis** using VFTB: **Ms**, **Mrs**, **Hc**, high-field slope and Day-style proxy behavior (Mrs/Ms against Hcr/Hc).
5. **AF demagnetization** using LDA5 and JR-6: remanence stability and coercivity removal intervals.

### What B.3–B.4 answer

| Question | Parameters | Typical reading |
|---|---|---|
| How much magnetic mineral? | Ms, Mrs (Am²/kg) | Concentration; magnetite (~92 Am²/kg) dominates Ms even at low mass fractions |
| Which mineral? | Hcr, loop shape, saturation at 1 T | Tens of mT = magnetite-like; hundreds of mT = hematite; >1 T = goethite |
| What grain size? | Mrs/Ms, Hcr/Hc | High Mrs/Ms and low Hcr/Hc = fine (SD); the reverse = coarse (MD) |
| Good recorder? | Mrs/Ms, Hcr | SD and small PSD carriers hold stable remanence |

The Day plot is non-unique: SD + MD mixtures, SP grains, interactions, oxidation and non-magnetite minerals all move points (Roberts et al., 2018). Interpret trends together with ARM, IRM unmixing, S-ratio/HIRM and FORC. See [HYSTERESIS_PRIMER.md](HYSTERESIS_PRIMER.md).

## C. Thermal and mineral-identification experiments

1. **Thermal demagnetization** using TD-48SC and JR-6: unblocking-temperature intervals and remanence stability. LAMP step profile: 15–25 min ramp, 45–60 min plateau, 10–15 min cooling (app default plateau 50 min). Longer holds lower the effective blocking temperature slightly.
2. **Lowrie three-axis IRM** using IM-10-30, TD-48SC and JR-6: coercivity class plus unblocking-temperature behavior.
3. **High-temperature chi(T)** using KLY-5 + CS4: Curie/Néel-style transitions, Hopkinson behavior and alteration.
4. **VFTB M(T)** using the LAMP VFTB electromagnet configuration: thermomagnetic magnetization behavior in a finite DC field.
5. **Low-temperature chi(T)/M(T)** using the CS-L or the VFTB with liquid nitrogen: Verwey/Morin-like anomalies and oxidation/substitution clues.

## D. Advanced experiments and core data

- **FORC**: the LAMP VFTB can measure FORCs. The FORC tab of LAMP_M3E is conceptual and does not read measured data. FORC distinguishes SD + MD mixtures from true PSD/vortex behavior, which the Day plot cannot.
- **Sediment-core workflow**: use CoreID, Depth_cm, SampleID, SubsampleID, AliquotID, ExperimentType and Instrument metadata.

## References
- Day, R., Fuller, M., & Schmidt, V. A. (1977). *Physics of the Earth and Planetary Interiors, 13*(4), 260–267. https://doi.org/10.1016/0031-9201(77)90108-X
- Liu, Q., Roberts, A. P., Larrasoaña, J. C., Banerjee, S. K., Guyodo, Y., Tauxe, L., & Oldfield, F. (2012). Environmental magnetism: Principles and applications. *Reviews of Geophysics, 50*, RG4002. https://doi.org/10.1029/2012RG000393
- Roberts, A. P., Tauxe, L., Heslop, D., Zhao, X., & Jiang, Z. (2018). A critical appraisal of the "Day" diagram. *Journal of Geophysical Research: Solid Earth, 123*, 2618–2644. https://doi.org/10.1002/2017JB015247

## Authorship

Rodrigo A. Fernández conceived, designed and directed the project, manually wrote the initial code, and tested every version. The final version of the code, GUI implementation, and documentation were written and cross-checked with assistance from ChatGPT and Claude.

Universidad de Chile\
<https://orcid.org/0000-0003-4226-6010>
