# Importing Bartington MS2B dual-frequency susceptibility

Modules to import and use laboratory data are under development. This version imports only Bartington MS2B dual-frequency files.

## Columns

Required mappings:

- Sample code
- LF replicate group
- HF replicate group

Optional mappings:

- Location code
- Subsample code
- Aliquot code
- Volume (cc)
- Weight (g)
- Depth (cm)
- Notes

Replicate groups accept any number of columns. Automatic detection recognizes common LF/HF aliases and numerical suffixes; users can correct the proposal using the mapping dropdown or multi-column selector.

## Preservation levels

1. **Raw:** unchanged source copy.
2. **Standardized:** one row per LF/HF replicate, with identifiers, frequency, source row/column, units and metadata.
3. **Derived:** one row per sample, with replicate statistics, chi_fd metrics, propagated uncertainty and QC.

## Calculations

For each frequency:

- `mean`
- sample standard deviation (`SD`, n-1 denominator)
- standard error (`SE = SD/sqrt(n)`)

Frequency dependence:

- `chi_fd_absolute = LF_mean - HF_mean`
- `chi_fd_percent = 100*(LF_mean-HF_mean)/LF_mean`

When numerical LF/HF suffixes can be paired, covariance and correlation are stored. Propagated SD uses replicate variance/covariance. Propagated SE uses covariance of the means only when all valid LF/HF replicates are paired.

## Tab 1 overlay

Tab 1 compares the shape of the curves, not absolute values. The measured LF mean is scaled to the modeled LF value; the same scale is applied to measured HF, SD and raw replicates. The overlay therefore compares frequency-dependent shape and chi_fd, not absolute susceptibility concentration.

## QC examples

- missing/invalid volume or weight
- missing depth
- one LF or HF replicate
- unequal LF/HF replicate counts
- unavailable paired covariance
- nonnumeric/missing replicate cells
- sample absent from SampleRegistry
- source/registry location mismatch
- HF mean greater than LF mean
- zero LF mean
- unspecified measurement basis or unit

## Authorship

Rodrigo A. Fernández conceived, designed and directed the project, manually wrote the initial code, and tested every version. The final version of the code, GUI implementation, and documentation were written and cross-checked with assistance from ChatGPT and Claude.

Universidad de Chile\
<https://orcid.org/0000-0003-4226-6010>
