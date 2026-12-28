# hpcrs-co

[![CI](https://github.com/ttlbarros/hpcrs-co/actions/workflows/ci.yml/badge.svg)](https://github.com/ttlbarros/hpcrs-co/actions/workflows/ci.yml) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24980307.svg)](https://doi.org/10.5281/zenodo.24980307)

**High-performance common-offset common-reflection-surface (CO-CRS) attribute estimation and stacking, in C with OpenMP.**

`hpcrs-co` estimates, for every sample of a common-offset (CO) section of 2D prestack seismic data, the five parameters of the CO-CRS traveltime approximation by maximising the semblance over a midpoint and offset aperture. It returns the CO-CRS stacked section, the coherence, the parameters and the emergence angles at the source and at the receiver. The method and its differential-evolution search are described in Barros et al. (2016, 2019). These attributes can be used to enhance noisy CO sections and to pick locally coherent events for slope tomography ([stereotomography](https://github.com/ttlbarros/hpstomo)), as in Barros et al. (2022), and the CO-CRS operator with globally estimated attributes has also been used for prestack data regularization (Souza et al., 2019, 2025).

## Method

For a CO section with central half-offset $h_0$, the traveltime of a reflection at midpoint displacement $\Delta x_m$ and half-offset displacement $\Delta h$ from the central trace is approximated by

$$
t^2(\Delta x_m, \Delta h) = \left(t_0 + K_1 \Delta x_m + K_2 \Delta h\right)^2 + 2 t_0 K_3 \Delta x_m \Delta h + t_0 K_4 \Delta x_m^2 + t_0 K_5 \Delta h^2 ,
$$

where $t_0$ is the traveltime of the central trace. For every CMP and every $t_0$:

1. the samples of the traces within the apertures (`ap_xm`, `ap_h`) are taken along this traveltime in a window of $2L+1$ samples (linear interpolation);
2. the semblance of the window measures the coherence of the event;
3. a differential-evolution search (DE/rand/1/bin) over $(K_1,\dots,K_5)$ maximises the semblance.

The stacked sample is the sum of the central samples for the best parameters. The emergence angles at the source and at the receiver follow from the horizontal slownesses,

$$
\beta_s = \arcsin\!\left[\tfrac{v_s}{2}(K_2 - K_1)\right], \qquad
\beta_g = \arcsin\!\left[\tfrac{v_g}{2}(K_2 + K_1)\right],
$$

with the near-surface velocities $v_s$ and $v_g$.

The time samples are independent and are processed in parallel with OpenMP. Each sample has its own random stream, seeded from the configured seed and the sample index, so the results do not depend on the number of threads.

## Building

Requirements: a C11 compiler (GCC or Clang) and, for parallel runs, OpenMP. The tests also need Python 3 (standard library only).

```sh
make              # builds ./hpcrs_co with OpenMP
make OPENMP=0     # serial build
make test         # builds and runs the tests (about 15 s)
```

On Windows, use WSL (Ubuntu): `sudo apt install build-essential python3`.

## Running

```sh
OMP_NUM_THREADS=4 ./hpcrs_co config.cfg
```

All parameters are read from a plain-text configuration file (`key = value`, `#` starts a comment). See [`examples/geom2022_offset270.cfg`](examples/geom2022_offset270.cfg).

| Key | Meaning | Units |
|---|---|---|
| `filename` | input SU file (little- or big-endian, 32-bit IEEE float samples) | |
| `input_endian` | optional: `auto` (default), `little` or `big` | |
| `append` | prefix of the output files | |
| `offset_0` | central offset; several comma-separated values run the multi-offset pipeline | m |
| `ap_xm` | midpoint aperture | m |
| `ap_h` | half-offset aperture (traces with offsets in `offset_0` ± 2 `ap_h` are read) | m |
| `fCMP`, `lCMP` | range of CMPs (`cdp` header) to process; `fCMP = -1` processes all | |
| `L` | half length of the coherence window | samples |
| `vs`, `vg` | near-surface velocities at source and receiver | m/s |
| `K1Lim` … `K5Lim` | search ranges `min, max` of $K_1$, $K_2$ (s/m) and $K_3$, $K_4$, $K_5$ (s/m²) | |
| `Np`, `CR`, `F`, `iter_max` | population size, crossover rate, mutation factor and number of generations of the differential evolution | |
| `seed` | random seed; `0` takes it from the clock, any other value gives reproducible results | |

The reader checks the first trace's sample count against the file size. If both byte orders fit (for example, 257 samples, stored as `01 01`), set `input_endian` explicitly. Traces must have the same sample count throughout. SU outputs retain the input byte order, including in multi-offset runs.

The header words used are `sx`, `gx`, `sy`, `gy`, `scalco`, `offset`, `cdp`, `ns` and `dt`.

### Outputs

For a single offset, with prefix `<append>` (multi-offset runs use `<append>_off_<offset>`):

| File | Content |
|---|---|
| `<append>.data.co.su` | CO-CRS stacked section |
| `<append>.coher.co.su` | coherence (semblance) |
| `<append>.betas.co.su`, `<append>.betag.co.su` | emergence angles at the source and at the receiver (degrees) |
| `<append>.mat` | MATLAB v5 file with `dataCO`, `coherCO`, `K1_CO` … `K5_CO`, `betas`, `betag` (samples × CMPs) |

## Example dataset

The synthetic dataset of the last example of Barros et al. (2022) (2D model with a curved reflector, S/N = 20, 179 shots, 90 offsets) and its velocity model are available on Mendeley Data:

- Barros, Tiago (2026), “Dataset for running hpcrs-co: synthetic common-offset CRS example”, Mendeley Data, V1, [doi: 10.17632/x4v37wvbtf.1](https://doi.org/10.17632/x4v37wvbtf.1)

The dataset also contains reference results for five CMPs, obtained with `hpcrs-co` and with the original MATLAB/MEX implementation. [`examples/geom2022_offset270.cfg`](examples/geom2022_offset270.cfg) processes the offset of 270 m.

## Tests and validation

`make test` runs:

1. `tests/test_kernel.c`, on a synthetic CO gather: the semblance against an independent reference implementation (difference below 1e-12), the semblance at the true parameters (> 0.98), the recovery of the event by the search (emergence angles within 0.5°), and identical results with different numbers of threads;
2. a regression test on a subset of the 2022 dataset (`tests/data`, created by `tools/make_test_subset.py`), offset 270 m, CMP 74, compared with the original MATLAB/MEX implementation (`tests/compare_reference.py`);
3. a byte-order regression that converts the input gather to big-endian and compares all four SU output files, headers and samples, with the little-endian run.

This code is an evolution and continuation of the original MATLAB/MEX code developed during the author's PhD (Unicamp, 2014; Barros, 2018). On the 2022 dataset (offset 270 m, five CMPs), the coherence function is identical to the original one to round-off (maximum difference 2e-16 over 20 000 random parameter sets), and the differences between the two searches (mean coherence difference 0.0008; median angle difference 0.01°) are of the same size as between two runs of the same code with different seeds. The two implementations differ only in the random generator, in the choice of the mutation indices and in the update of the population (the original updates the whole population once per generation; this code replaces each member as soon as a better trial is found).

## Acknowledgements

We thank Rafael Krummenauer and Rafael Ferrari for their contributions to the original MATLAB/MEX implementation developed at Unicamp, from which this code evolved.

## Citation

If you use `hpcrs-co`, please cite the archived software:

```bibtex
@software{barros_hpcrs_co,
  author    = {Barros, Tiago},
  title     = {hpcrs-co: high-performance common-offset common-reflection-surface attribute estimation and stacking},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24980307},
  url       = {https://doi.org/10.5281/zenodo.24980307}
}
```

This DOI always resolves to the latest version; each release also has its own DOI on Zenodo (v0.1.0: [10.5281/zenodo.24980308](https://doi.org/10.5281/zenodo.24980308)).

Please also cite the article that describes the method implemented here:

- T. Barros, R. Lopes, R. Krummenauer, H. Chauris (2019). Common-offset common-reflection-surface attributes estimation with differential evolution. *Geophysical Prospecting* 67(8). https://doi.org/10.1111/1365-2478.12827

If you use the example dataset, please cite:

- T. Barros (2026). Dataset for running hpcrs-co: synthetic common-offset CRS example. Mendeley Data, V1. https://doi.org/10.17632/x4v37wvbtf.1

### Related publications

- T. Barros, R. Krummenauer, R. Lopes, H. Chauris (2016). Pre-stack Data Recovery through Common Offset CRS Stack with Differential Evolution. *78th EAGE Conference and Exhibition 2016*. https://doi.org/10.3997/2214-4609.201601322
- T. Barros (2018). *Contributions to the initialization of seismic slope tomography*. PhD thesis, Unicamp. https://doi.org/10.47749/T/UNICAMP.2018.993689
- T. Souza, T. Barros, R. Lopes (2019). Application of the CO-CRS method for seismic data regularization. *16th International Congress of the Brazilian Geophysical Society*, Rio de Janeiro.
- T. Barros, R. Lopes, H. Chauris (2022). Towards a more robust input for stereotomography. *Geophysical Prospecting* 70(3), 502–524. https://doi.org/10.1111/1365-2478.13181
- T. Souza, T. Barros, R. Lopes (2025). Regularization with differential evolution-based common-offset common-reflection surface: a case study for field onshore seismic data. *Geophysical Prospecting* 73(5), 1411–1430. https://doi.org/10.1111/1365-2478.70007

## Contributing

Bug reports and contributions are welcome; see [`CONTRIBUTING.md`](CONTRIBUTING.md).

## License

MIT; see [`LICENSE`](LICENSE).
