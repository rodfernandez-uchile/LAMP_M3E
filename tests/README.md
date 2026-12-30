# Numerical checks

These tests copy the calculation functions out of the app and run them in GNU Octave, without the interface. They compare the results with theory, published limits and published values.

**You need** Python 3 and GNU Octave. In a terminal, from this folder:

```
bash run_tests.sh
```

Each line shows a check, the calculated value and the accepted range. The last line should be `0 check(s) failed`.

**What the tests show:** the equations give the expected limits, for example Mrs/Ms close to 0.5 for single-domain magnetite.

**What they do not show:** that the interface works in MATLAB, or that the model reproduces measured samples. The accepted ranges were set by the author.

| File | Purpose |
|---|---|
| `extract_functions.py` | Copies the functions from the app |
| `setup_model.m` | Loads the default settings |
| `mk.m` | Builds a mixture |
| `test_model.m` | The checks |
| `octave_shims/` | MATLAB functions that Octave may lack |
