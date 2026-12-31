"""Regression checks for DE configurations, through the program's CLI."""
from pathlib import Path
import os
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = (ROOT / 'tests/data/test_cmp74.cfg').read_text()
DATA = ROOT / 'tests/data/geom2022_cmp74_subset.su'


def invoke(folder, population, generations, filename):
    values = {'filename': filename, 'append': folder / 'output',
              'Np': population, 'iter_max': generations}
    config = TEMPLATE
    for key, value in values.items():
        config = re.sub(r'^' + key + r'\s*=.*$', lambda _: f'{key} = {value}',
                        config, flags=re.MULTILINE)
    path = folder / 'case.cfg'
    path.write_text(config)
    return subprocess.run([str(ROOT / 'hpcrs_co'), str(path)], capture_output=True,
                          text=True, env={**os.environ, 'OMP_NUM_THREADS': '1'},
                          timeout=15)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for population, generations, key in [('3', '1', 'Np'), ('0', '0', 'Np'),
                                             ('-1', '0', 'Np'), ('4abc', '1', 'Np'),
                                             ('4.5', '1', 'Np'), ('9' * 30, '1', 'Np'),
                                             ('4', '-1', 'iter_max'), ('4', '1.5', 'iter_max')]:
            # A missing data file makes a parser regression fail immediately,
            # instead of letting a too-small population enter the donor loop.
            run = invoke(folder, population, generations, folder / 'missing.su')
            assert run.returncode != 0 and f"config: '{key}'" in run.stderr, run
            assert 'Reading data' not in run.stdout, run
        # Four members suffice for mutation. Drawing only the initial
        # population still works with one member when there are no generations.
        for population, generations in [('4', '1'), ('1', '0')]:
            run = invoke(folder, population, generations, DATA)
            assert run.returncode == 0, run
            output = folder / 'output.data.co.su'
            assert output.stat().st_size > 240
            output.unlink()
    print('DE configuration and boundary searches: PASS')


if __name__ == '__main__':
    main()
