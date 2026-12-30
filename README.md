# LAMP_M3E — Magnetic Minerals Mixtures Explorer

**Version 6.6.0 (30 December 2026).** A MATLAB app that predicts the results of
rock-magnetic experiments for a mixture of minerals, grain sizes and grain
shapes. It answers one question: *if my sediment contains these minerals, what
should my measurements look like?* It was written for teaching and for planning
experiments at LAMP (Laboratory for Applied Magnetism and Paleomagnetism),
Departamento de Geología, Universidad de Chile. No programming is needed to use
it.

M3E stands for M³E: Magnetic Minerals Mixtures Explorer.

## What it models

Nine components, each with its own grain size, domain states and shape:
magnetite, titanomagnetite (TM10–TM60), maghemite, hematite, goethite, greigite,
pyrrhotite, paramagnetic silicate, and quartz/calcite.

| Tab | Experiment | Main results |
|---|---|---|
| 0 | Grain size and domain states | Distributions; share of each mineral in mass, χ, Ms and SIRM |
| 1 | Susceptibility against frequency | χ, χfd% |
| 2 | Susceptibility against field | χ(H), kHd |
| 3 | Anisotropy of magnetic susceptibility | L, F, Pj, T, type of fabric |
| 4 | Hysteresis and Day plot | Ms, Mrs, Hc, Hcr |
| 5 | IRM and backfield | SIRM, B½, Hcr, S-ratio, HIRM |
| 6 | ARM | ARM, χARM, χARM/SIRM |
| 7 | AF demagnetization | Median destructive field |
| 8 | Thermal demagnetization | Unblocking temperatures, T50 |
| 9 | χ(T) | Curie, Verwey and Morin temperatures |
| 10 | M(T), −180 to 800 °C | Curie and Verwey temperatures |
| 11 | Three-axis Lowrie test | Unblocking of soft, medium and hard fractions |
| 12 | FORC | Schematic drawing only |

**Under development:** modules to import and use laboratory data. This version
imports only Bartington MS2B dual-frequency files, with replicate statistics,
and overlays them on the model.

## How far to trust it

LAMP_M3E is a forward model, not a fit to data, and **it has not been calibrated
with measured samples**. Use it for trends and for choosing experiments. Some
values come from the literature; others are interpolated, extrapolated or
assumed. [`docs/MODEL_IMPLEMENTATION.md`](docs/MODEL_IMPLEMENTATION.md) labels
every one and says what each tab is good for.

## Folder layout

```
LAMP_M3E/
  LAMP_M3E.m          the app (start this)
  INSTALL.txt         installation and common problems
  CHANGELOG.txt  CITATION.cff  LICENSE  AUTHORS.md
  docs/               manual, guides, model description, list of export files
  references/         reference list (APA 7, DOIs)
  presets/            mineral tables of the built-in presets
  mixtures/           example mixtures; your saved mixtures go here
  scenarios/          example scenarios (.mat): mixture, fields and steps
  examples/           index of the examples
  data_templates/     table templates for measured data (for the modules under development)
  import_profiles/    column mappings for data import
  schemas/            columns of the registry files
  tests/              numerical checks (GNU Octave)
  assets/             LAMP logo, shown in the result tabs
```

## Install and run

You need MATLAB R2023a or later. No toolboxes are needed. Details are in
[`INSTALL.txt`](INSTALL.txt).

1. Download the repository (**Code > Download ZIP**) and extract it.
2. Open that folder in MATLAB.
3. Run `LAMP_M3E`.

Then follow the [getting started guide](docs/QUICK_START.md).

## Documentation

* [Getting started](docs/QUICK_START.md)
* [Manual: Magnetic Minerals and Their Properties](docs/MANUAL_Magnetic_Minerals_LAMP_M3E.docx) (Word; also as [PDF](docs/MANUAL_Magnetic_Minerals_LAMP_M3E.pdf)): theory, LAMP instruments, measurement protocols and how the model works
* [Hysteresis primer](docs/HYSTERESIS_PRIMER.md), for students who are new to Ms, Mrs, Hc and Hcr
* [How the model works](docs/MODEL_IMPLEMENTATION.md): equations, sources and assumptions
* [Sediment presets](docs/PRESETS.md)
* [Suggested sequence of experiments](docs/EXPERIMENT_SEQUENCE.md) and [which question each one answers](docs/LABORATORY_WORKFLOW.md)
* [LAMP equipment: limits and sources](docs/LAMP_EQUIPMENT.md)
* [Importing MS2B data](docs/MS2B_IMPORT.md)

The Help tab of the app has the same information in shorter form.

## Tested with

The calculation functions pass 33 numerical checks in GNU Octave (see
[`tests/README.md`](tests/README.md)). The checks compare them with theory and
published values. They do not cover the interface.

## Known limits

* Grains do not interact. Clusters and chains can have lower ARM and different
  coercivities.
* Vortex-state physics, oxidation, stress and cation substitution other than Ti
  are not included.
* Only MS2B data can be imported; the modules for the other instruments are under
  development.
* The shapes of the χ(T) and M(T) curves are simplified; the transition
  temperatures are not.

## License and citation

MIT License (see [LICENSE](LICENSE)), copyright (c) 2026 Rodrigo A. Fernández.
**To cite LAMP_M3E** (details in [`CITATION.cff`](CITATION.cff)):

> Fernández, R. A. (2026). *LAMP_M3E: Magnetic Minerals Mixtures Explorer* (Version 6.6.0) [Computer software]. Zenodo. <https://doi.org/10.5281/zenodo.25811860>

This DOI covers all versions and leads to the newest one. To cite version 6.6.0
exactly, use <https://doi.org/10.5281/zenodo.25811861>. Source code:
<https://github.com/rodfernandez-uchile/LAMP_M3E>

Cite also the scientific sources of the values you use:
[`references/REFERENCES_APA7.md`](references/REFERENCES_APA7.md).

## Authorship

Rodrigo A. Fernández conceived, designed and directed the project, manually wrote the initial code, and tested every version. The final version of the code, GUI implementation, and documentation were written and cross-checked with assistance from ChatGPT and Claude.

Universidad de Chile\
<https://orcid.org/0000-0003-4226-6010>

The LAMP logo was designed by Rodrigo A. Fernández. The logo image (`assets/LAMP_logo.png`) also shows the emblem of the Facultad de Ciencias Físicas y Matemáticas (FCFM), which belongs to the Universidad de Chile and is not covered by the MIT License.
