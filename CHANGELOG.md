# Changelog

## Unreleased

- Reject invalid differential-evolution population and generation counts before
  reading data. Mutating populations need at least four members; an
  initial-population-only search still supports smaller populations.

## 0.1.0 (2026-12-08)

First public version: C implementation, with OpenMP, of the original MATLAB/MEX
CO-CRS code.

- Single-offset and multi-offset pipelines driven by a configuration file.
- Outputs: CO-CRS stack, coherence, emergence angles (SU) and all parameters
  (MATLAB v5 file).
- Reproducible random streams per time sample, independent of the number of
  threads.
- Tests: kernel test on synthetic data and regression test against the original
  implementation on a subset of the 2022 dataset; continuous integration.
