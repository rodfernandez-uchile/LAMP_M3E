# LAMP equipment: limits and sources

The app uses these limits for its fields, warnings and default steps. They were checked on 30 December 2026.

**Order of the sources.** (1) Manual of the instrument. (2) Website or brochure of the manufacturer. (3) Published articles that used the same instrument. No limit in this table needed an article. The LAMP calibration is a measurement made with the instrument itself.

Check the current manual before a measurement.

| Instrument | Property | Value | Source |
|---|---|---|---|
| **AGICO KLY5-A** Kappabridge | Frequency | 1220 Hz | 1: KLY5 manual v1.0.1, sec. 1.3 |
| | Field (peak) | 5–750 A/m | 1 |
| | Sensitivity | 2 × 10⁻⁸ SI at 400 A/m | 1 |
| | Measuring range | 0.5 SI at 750 A/m; 1 SI at 400 A/m | 1 |
| | Calibration | ±0.1 % within a range; ±3 % absolute | 1 |
| | AMS specimens | cylinder 25.4 × 22 mm; cube 20 mm | 1: sec. 1.4 |
| CS4 furnace | Temperature | room temperature to 700 °C, ±2 °C; air or argon | 1: sec. 2.4 |
| CS-L cryostat | Temperature | −192 to 0 °C, ±2 °C; needs the CS4, liquid nitrogen and argon | 1: sec. 2.5 |
| CS4 and CS-L | Sample | 0.25 cm³ of powder or fragments | 1 |
| **Bartington MS2 + MS2B** | Frequencies | 465 and 4650 Hz, ±1 % | 2: brochure DS0020 (the manual refers to it) |
| | Field (peak) | 250 µT ±10 %, about 200 A/m | 2 |
| | Sample | 10 cm³ pot (1 %); volume corrections for others | 1: OM0408/49, sec. 6 |
| **AGICO LDA5** | AF peak | 0–200 mT with fast (3 mT/s) or extra fast (9 mT/s) decay | 1: LDA5/PAM1 manual v1.2.2, sec. 5.3 |
| | | 0–150 mT with medium decay (1.5 mT/s) | 1 |
| | | 0–100 mT with slow decay (1 mT/s) | 1 |
| | Specimen | cylinder 25.4 mm, up to 23.5 mm high; cube 23.5 mm, or 20 mm with an adapter | 1: sec. 7.1 |
| PAM1 (optional unit of the LDA5; **planned at LAMP**) | ARM bias field | 0–500 µT | 1: sec. 5.4 |
| | Pulses | 1–20 mT; 0.01–10 s | 1: sec. 7.1 |
| **MAG Instruments VFTB**, electromagnet version | Field | up to 1 T | 1: VFTB manual v3, sec. 1.3 |
| | | 983 mT at 30 A | LAMP calibration, October 2025 |
| | Temperature | −180 °C (liquid nitrogen) to 800 °C | 1: sec. 1.3 and 4.5.9 |
| | Heating or cooling rate | up to 60 °C/min advisable | 1: sec. 4.5.6 |
| | Magnetic moment | 10⁻⁸ to 0.1 Am² | 1 |
| | Sample | up to 5 mm diameter × 9 mm | 1 |
| | FORC | yes; files for FORCinel | 1: sec. 4.5.7 |
| **AGICO JR-6** | Speeds | 87.7 and 16.7 revolutions per second | 1: JR-6 manual v3.2 and v3.1 |
| | Sensitivity | 2.4 × 10⁻⁶ A/m (high speed); 1.2 × 10⁻⁵ A/m (low speed) | 1 |
| | Range | up to 12 500 A/m | 1 |
| | Accuracy | 1 %, ±2.4 × 10⁻⁶ A/m | 1 |
| | Positions | 2, 4 or 6, turned by hand (the JR-6A is automatic) | 1 |
| | Specimen | cylinder 25.4 × 22 mm; cube 20 mm | 1 |
| **ASC Scientific TD-48SC** | Temperature | 25–800 °C; LAMP uses up to 700 °C | 2: product page |
| | Accuracy; repeatability | ±10 °C; ±1 °C | 2 |
| | Capacity | 48 specimens | 2 |
| | Residual field | below 10 nT, oven oriented east–west ᵃ | 2 |
| | Options at LAMP | field coil; controlled atmosphere chamber | LAMP |
| | Step | 15–25 min ramp, 45–60 min plateau, counted from when the target temperature is reached, 10–15 min cooling | LAMP protocol |
| **ASC Scientific IM-10-30** | Coil #1 (cavity 2.00 in) | 3–60 mT | 2: product page |
| | Coil #2 (2.00 in) | 30 mT–1.1 T | 2 |
| | Coil #3 (1.25 in) | 0.15–2.7 T; one-inch cores or 7 cc boxes | 2 |
| | Coil #4 (0.50 in) | 0.3–5 T; vials of 11 mm (7/16 in) | 2 |

ᵃ A table on the same page, common to the TD-48 and the TD-48SC, gives below 50 nT.

## What this means for the app

- **IRM and backfield (Tab 5):** steps from 3 to 2700 mT. Steps of 1–2 mT need the VFTB or the PAM1; the app shows a warning.
- **ARM and AF (Tabs 6, 7):** ARM and pARM need the PAM1, which LAMP plans to acquire; AF demagnetization needs only the LDA5. AF up to 200 mT and bias field up to 500 µT. ARM is proportional to the bias field up to about 100 µT; this is rock-magnetic practice, not a limit of the instrument.
- **Thermal steps (Tabs 8, 11):** up to 700 °C.
- **χ(T) (Tab 9):** −192 to 700 °C, the CS-L and CS4 together. The CS-L stops at 0 °C.
- **M(T) (Tab 10):** −180 to 800 °C, up to 1 T.

## Documents

- AGICO. (2018). *JR-6A / JR-6 spinner magnetometer: User manual* (Version 3.1). https://www.ascscientific.com/wp-content/uploads/2018/07/jr6-man.pdf
- AGICO. (2022). *JR-6A / JR-6 spinner magnetometer: User manual* (Version 3.2). https://agico.cz/downloads/documents/manuals/jr6-man.pdf
- AGICO. (n.d.). *KLY5 user manual* (Version 1.0.1).
- AGICO. (n.d.). *LDA5/PAM1 user manual* (Version 1.2.2).
- ASC Scientific. (n.d.). *ASC impulse magnetizers*. https://ascscientific.com/products/asc-impulse-magnetizers
- ASC Scientific. (n.d.). *ASC model TD-48 thermal demagnetizer*. https://www.ascscientific.com/products/asc-model-td48-thermal-demagnetizer
- Bartington Instruments. (n.d.). *MS2/MS3 magnetic susceptibility system* (Brochure DS0020). https://gmw.com/wp-content/uploads/2023/04/MS2_MS3_DS0020.pdf
- Bartington Instruments. (n.d.). *Operation manual for MS2 magnetic susceptibility system* (OM0408/49). https://gmw.com/wp-content/uploads/2019/03/MS2-OM0408.pdf
- MAG Instruments. (n.d.). *VFTB user manual* (Version 3).

## Authorship

Rodrigo A. Fernández conceived, designed and directed the project, manually wrote the initial code, and tested every version. The final version of the code, GUI implementation, and documentation were written and cross-checked with assistance from ChatGPT and Claude.

Universidad de Chile\
<https://orcid.org/0000-0003-4226-6010>
