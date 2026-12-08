# Contributing to hpcrs-co

Bug reports, questions, suggestions and code contributions are welcome.

## Reporting bugs and asking questions

Please open an [issue](https://github.com/ttlbarros/hpcrs-co/issues) and include:

- what you were trying to do and what happened instead;
- the configuration file and, if possible, a small SU file that reproduces the
  problem;
- the compiler version, the operating system and the number of OpenMP threads;
- the relevant part of the output.

## Proposing changes

1. Open an issue describing the change, unless it is a small fix.
2. Fork the repository and create a branch from `main`.
3. Make your changes, following the guidelines below.
4. Run `make test`; every check must report `PASS`.
5. Open a pull request that references the issue and describes what was changed
   and how it was tested. The continuous-integration workflow builds the code
   and runs the tests on every pull request.

## Guidelines

- **Language and style.** C11, compiled without warnings with
  `-Wall -Wextra`. Follow the naming and formatting of the surrounding code.
- **Results.** Keep the results independent of the number of OpenMP threads:
  every time sample must use its own random stream (see `kernel.c`).
  `tests/test_kernel.c` checks this.
- **Validation.** Changes to the traveltime, the window or the semblance must
  keep `tests/test_kernel.c` and the regression test against the original
  implementation (`tests/compare_reference.py`) passing. If a change is meant to
  alter the results, explain why in the pull request and update the reference.
- **Tests.** New features and bug fixes should come with a test, or with an
  extension of an existing one, that exits with a non-zero status on failure.
- **Documentation.** Document new configuration keys in `README.md` and the
  example configuration, and describe user-visible changes in `CHANGELOG.md`.
- **Data.** Do not commit large datasets or outputs. Test inputs must stay small
  (the current subset has 120 kB).

## License

By contributing, you agree that your contributions will be distributed under
the MIT license of the project (see [LICENSE](./LICENSE)).
