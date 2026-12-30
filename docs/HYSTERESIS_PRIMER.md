# Hysteresis primer: Ms, Mrs, Hc, Hcr and the Day plot

For students who are new to rock magnetism. Numbers marked "model" come from LAMP_M3E; they are not measurements.

## 1. Two curves, four numbers

| Parameter | Read from | What it is | Usual units | What it tells you |
|---|---|---|---|---|
| **Ms** | Hysteresis loop | Magnetization when all grains are aligned (saturation) | Am²/kg | How much magnetic mineral, and which one (magnetite ~92 Am²/kg, hematite ~0.5) |
| **Mrs** | Hysteresis loop | Magnetization left at zero field after saturation | Am²/kg | How much magnetization can be "remembered" |
| **Hc** | Hysteresis loop | Reverse field at which M = 0 *while the field is on* | mT | How hard the grains are to flip, mixed with reversible effects |
| **Hcr** | Backfield curve | Reverse field that leaves zero remanence *after it is switched off* | mT | The true remanence-flipping field; close to the median switching field |

- **Hysteresis loop** (VFTB, up to 1 T): field swept +1 T → −1 T → +1 T with the field on.
- **Backfield curve** (IM-10-30 + JR-6, or VFTB): saturate with a positive field, then apply growing reverse fields and measure the remanence after each one; Hcr is where the remanence crosses zero.
- Hcr ≥ Hc always, because at Hc part of the "demagnetization" is a temporary (reversible) tilt of the moments that springs back when the field is removed.

## 2. The two ratios

The amount of magnetic mineral cancels in a ratio, so the ratios describe the *kind* of grains.

- **Mrs/Ms (squareness)**: 0.5 for randomly oriented uniaxial SD grains (Stoner & Wohlfarth, 1948); a few percent for MD grains.
- **Hcr/Hc**: ≈1.09 for identical randomly oriented SD grains (Wohlfarth, 1958); ≥4 for MD grains.
- "Mrs–Ms" or "Hcr–Hc" usually means the pairs plotted against each other, not a subtraction.

## 3. The Day plot and its limits

Mrs/Ms (y) against Hcr/Hc (x), both usually on log axes (Day et al., 1977).

| Boundary | Day et al. (1977), as reported by Roberts et al. (2018) | Dunlop (2002), magnetite |
|---|---|---|
| SD / PSD | Mrs/Ms = 0.5; Hcr/Hc = 1.5 | Mrs/Ms = 0.5; Hcr/Hc = 2 |
| PSD / MD | Mrs/Ms = 0.1; Hcr/Hc = 4 | Mrs/Ms = 0.02; Hcr/Hc = 5 |

Model values for pure magnetite (LAMP_M3E): SD 80 nm (Hcr/Hc 1.20, Mrs/Ms 0.50); PSD 0.4 µm (1.73, 0.18); MD 5 µm (4.35, 0.02). Fine hematite: (1.55, 0.56).

**Cautions** (Roberts et al., 2018): a single point has no unique meaning. Mineralogy, stress, oxidation, interactions, grain shape, thermal relaxation and mixtures all move points. SD + MD mixtures plot in the "PSD" zone without PSD grains; SP grains lower Mrs/Ms and raise Hcr/Hc; the zones were defined for magnetite, so hematite looking "SD-like" means something different.

## 4. What controls the values

- **Amount**: changes Ms and Mrs only; Hc, Hcr and both ratios are unchanged.
- **Mineral**: magnetite is ~200× more magnetic than hematite, so a little magnetite can dominate Ms even when hematite is more abundant by mass. Hcr: tens of mT (magnetite), hundreds of mT (hematite), above 1 T (goethite).
- **Grain size**: magnetite coercivity is highest near the SD size and falls through PSD to MD (Dunlop, 2021).

| Mineral | Ms (Am²/kg) | Typical Hcr | Loop shape |
|---|---|---|---|
| Magnetite, SD | ~92 | ~50 mT | Wide and square; Mrs/Ms ~0.5 |
| Magnetite, PSD | ~92 | ~20–40 mT | Narrower; Mrs/Ms ~0.1–0.3 |
| Magnetite, MD | ~92 | ~5–20 mT | Very narrow, nearly a single S-curve |
| Hematite | ~0.5 | hundreds of mT | Wide; does not saturate at 1 T |
| Goethite | ~0.01–1 | above 1 T | Almost a straight line at 1 T |

Representative literature values (Dunlop, 2021; Egli, 2004; Özdemir & Dunlop, 2014); natural grains vary with composition, oxidation and stress.

## 5. Applications to rocks and sediments (Liu et al., 2012)

| Question | Parameters | What a change means |
|---|---|---|
| How much magnetic mineral? | Ms, Mrs, susceptibility | Sediment source, ash or ice-rafted layers, soil erosion, pollution |
| Which mineral carries the signal? | Hcr, loop shape, saturation at 1 T | Soft (magnetite) vs hard (hematite, goethite): oxidation, weathering, dust |
| How big are the grains? | Mrs/Ms, Hcr/Hc, Hc | Coarser = more energetic transport; finer = soil formation or magnetofossils; loss of fines = reductive dissolution |
| Good paleomagnetic recorder? | Mrs/Ms, Hcr/Hc, Hcr | SD and small PSD grains hold stable remanence; MD grains are easily overprinted |

Interpret trends down-core rather than single points, and combine with IRM unmixing, S-ratio/HIRM, FORC and thermomagnetic data.

## 6. Common pitfalls

- Hematite and goethite do not saturate at 1 T: Ms, Mrs and Hc are underestimated.
- Subtract the paramagnetic/diamagnetic high-field slope before reading Ms.
- Superparamagnetic grains make fine samples look coarse on the Day plot.
- Hc from a 1 T loop and Hcr from a 2.7 T backfield are not strictly comparable for hard minerals.
- 1 mT ≈ 796 A/m; do not mix per-volume (A/m) and per-mass (Am²/kg) values. Always report maximum field, slope correction and sample mass.

## 7. Practicing in the app

Tab 4 (Hyst/Day) shows the loop, the Day point and absolute Ms and Mrs in Am²/kg. Tab 5 (IRM) shows the backfield curve, Hcr, S-ratio and HIRM.

1. 100 % magnetite, 80 nm, all SD → Day point near (1.2, 0.5).
2. Move the row to MD, size 5000 nm → loop closes, point moves to the bottom right.
3. 80 nm, split 30 % SD / 70 % MD → point (~1.9, 0.18) lands in the "PSD" zone with no PSD grains. (A 50/50 split stays just left of it, Hcr/Hc ~1.45.)
4. Mass % basis: 0.05 % magnetite, 0.3 % hematite, rest silicate and quartz → removing hematite barely changes Ms but changes HIRM.

## References

- Day, R., Fuller, M., & Schmidt, V. A. (1977). Hysteresis properties of titanomagnetites: Grain-size and compositional dependence. *Physics of the Earth and Planetary Interiors, 13*(4), 260–267. https://doi.org/10.1016/0031-9201(77)90108-X
- Dunlop, D. J. (2002). Theory and application of the Day plot (Mrs/Ms versus Hcr/Hc) 1. Theoretical curves and tests using titanomagnetite data. *Journal of Geophysical Research, 107*(B3), 2056. https://doi.org/10.1029/2001JB000486
- Dunlop, D. J. (2021). Magnetic hysteresis of magnetite, pyrrhotite and hematite at high temperature. *Geophysical Journal International, 225*(1), 1–14. https://doi.org/10.1093/gji/ggaa569
- Egli, R. (2004). Characterization of individual rock magnetic components by analysis of remanence curves, 1. Unmixing natural sediments. *Studia Geophysica et Geodaetica, 48*, 391–446. https://doi.org/10.1023/B:SGEG.0000020839.45304.6d
- Fabian, K., & von Dobeneck, T. (1997). Isothermal magnetization of samples with stable Preisach function: A survey of hysteresis, remanence, and rock magnetic parameters. *Journal of Geophysical Research, 102*(B8), 17659–17677. https://doi.org/10.1029/97JB01051
- Liu, Q., Roberts, A. P., Larrasoaña, J. C., Banerjee, S. K., Guyodo, Y., Tauxe, L., & Oldfield, F. (2012). Environmental magnetism: Principles and applications. *Reviews of Geophysics, 50*, RG4002. https://doi.org/10.1029/2012RG000393
- Özdemir, Ö., & Dunlop, D. J. (2014). Hysteresis and coercivity of hematite. *Journal of Geophysical Research: Solid Earth, 119*, 2582–2594. https://doi.org/10.1002/2013JB010739
- Roberts, A. P., Tauxe, L., Heslop, D., Zhao, X., & Jiang, Z. (2018). A critical appraisal of the "Day" diagram. *Journal of Geophysical Research: Solid Earth, 123*, 2618–2644. https://doi.org/10.1002/2017JB015247
- Stoner, E. C., & Wohlfarth, E. P. (1948). A mechanism of magnetic hysteresis in heterogeneous alloys. *Philosophical Transactions of the Royal Society A, 240*(826), 599–642. https://doi.org/10.1098/rsta.1948.0007
- Wohlfarth, E. P. (1958). Relations between different modes of acquisition of the remanent magnetization of ferromagnetic particles. *Journal of Applied Physics, 29*(3), 595–596. https://doi.org/10.1063/1.1723232

## Authorship

Rodrigo A. Fernández conceived, designed and directed the project, manually wrote the initial code, and tested every version. The final version of the code, GUI implementation, and documentation were written and cross-checked with assistance from ChatGPT and Claude.

Universidad de Chile\
<https://orcid.org/0000-0003-4226-6010>
