# Suggested sequence of experiments

A recommended laboratory strategy is to move from non-destructive and general screening methods toward more specific, remanence-altering and destructive experiments. The meaning of the hysteresis and backfield parameters is explained in [HYSTERESIS_PRIMER.md](HYSTERESIS_PRIMER.md). The limits of each instrument are in [LAMP_EQUIPMENT.md](LAMP_EQUIPMENT.md).

## Suggested priority sequence
1. **Bulk and frequency-dependent susceptibility**: MS2 with MS2B, KLY-5. Non-destructive screening for concentration and SP/near-blocking behavior.
2. **Field-dependent susceptibility chi(H)**: KLY-5. Helps detect nonlinearity and ferrimagnetic/SP contributions.
3. **AMS**: KLY-5. Characterizes magnetic fabric and anisotropy.
4. **IRM/backfield and hysteresis**: IM-10-30 and/or VFTB. Coercivity and remanence efficiency.
   - Hysteresis loop (VFTB, ±1 T): **Ms** (how much magnetic mineral, after high-field slope correction), **Mrs** (remanence at zero field), **Hc** (field at M = 0 with the field on).
   - Backfield curve (IM-10-30 + JR-6, or VFTB): **Hcr** (reverse field that leaves zero remanence), S-ratio and HIRM.
   - Ratios **Mrs/Ms** and **Hcr/Hc** (Day plot) are independent of concentration and give a first-pass domain-state proxy for magnetite. Use them as trends down-core, not as single-point classifications (Roberts et al., 2018).
5. **ARM/pARM**: LDA5/PAM1 + JR-6 (LAMP plans to acquire the PAM1). Sensitive to stable fine ferrimagnetic grains.
6. **AF demagnetization**: LDA5 + JR-6. Remanence stability and coercivity removal.
7. **Thermal demagnetization / Lowrie IRM**: TD-48 + JR-6 + IM-10-30. Coercivity/unblocking behavior, but remanence-altering and thermal-alteration prone. LAMP TD-48 steps: 15–25 min ramp, 45–60 min plateau, 10–15 min cooling; the app uses a 50 min plateau by default (hold time entered in minutes, Tab 8).
8. **chi(T) / M(T)**: KLY-5 with CS4 (to 700 °C) and CS-L (from −192 °C), or VFTB (−180 to 800 °C). Mineral transition and alteration screening.
9. **FORC**: VFTB in FORC mode; use processing metadata and interpret carefully. FORC resolves the SD/MD-mixture ambiguity of the Day plot.

## Sample preservation note
Measure NRM and non-destructive proxies before deliberately applying IRM/ARM/AF/thermal treatments to specimens needed for natural-remanence studies.

## Reporting hysteresis and backfield data
Report the maximum field, whether and how the high-field slope was subtracted, the sample mass (for Am²/kg), and the instrument used for Hcr. Hematite and goethite are not saturated at 1 T, so Ms, Mrs and Hc are lower bounds for samples rich in these minerals.

## References
- Day, R., Fuller, M., & Schmidt, V. A. (1977). Hysteresis properties of titanomagnetites: Grain-size and compositional dependence. *Physics of the Earth and Planetary Interiors, 13*(4), 260–267. https://doi.org/10.1016/0031-9201(77)90108-X
- Roberts, A. P., Tauxe, L., Heslop, D., Zhao, X., & Jiang, Z. (2018). A critical appraisal of the "Day" diagram. *Journal of Geophysical Research: Solid Earth, 123*, 2618–2644. https://doi.org/10.1002/2017JB015247

## Authorship

Rodrigo A. Fernández conceived, designed and directed the project, manually wrote the initial code, and tested every version. The final version of the code, GUI implementation, and documentation were written and cross-checked with assistance from ChatGPT and Claude.

Universidad de Chile\
<https://orcid.org/0000-0003-4226-6010>
