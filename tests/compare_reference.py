#!/usr/bin/env python3
"""Compare a hpcrs_co result with the reference of the original MATLAB/MEX
implementation (tests/data/reference_cmp74_mex.txt).

The differential-evolution search is stochastic and the two implementations
use different random generators, so the comparison uses tolerances based on
the run-to-run variability measured with the full dataset (see README):

  - mean |coherence difference| over the reference samples   < 0.01
  - samples where both coherences exceed 0.5:
        median |beta difference|                              < 0.2 deg
        maximum |beta difference|                             < 2 deg

Usage: compare_reference.py <output prefix> <reference file>
Only the Python standard library is used.
"""
import struct
import sys


def read_su(path):
    """Return the samples of the first trace of a little-endian SU file."""
    with open(path, 'rb') as f:
        raw = f.read()
    ns = struct.unpack_from('<h', raw, 114)[0]
    return list(struct.unpack_from('<%df' % ns, raw, 240))


def main():
    prefix, ref_path = sys.argv[1], sys.argv[2]
    ref = []
    with open(ref_path) as f:
        for line in f:
            if line.strip() and not line.startswith('#'):
                ref.append([float(v) for v in line.split()])
    coh = read_su(prefix + '.coher.co.su')
    bs = read_su(prefix + '.betas.co.su')
    bg = read_su(prefix + '.betag.co.su')

    n = len(ref)
    dcoh = [abs(coh[i] - ref[i][1]) for i in range(n)]
    strong = [i for i in range(n) if coh[i] > 0.5 and ref[i][1] > 0.5]
    dbeta = sorted(max(abs(bs[i] - ref[i][2]), abs(bg[i] - ref[i][3])) for i in strong)

    mean_dcoh = sum(dcoh) / n
    med_dbeta = dbeta[len(dbeta) // 2] if dbeta else float('nan')
    max_dbeta = dbeta[-1] if dbeta else float('nan')

    checks = [
        ('mean |coherence - reference|', mean_dcoh, mean_dcoh < 0.01),
        ('samples with coherence > 0.5 (both)', len(strong), len(strong) >= 10),
        ('median |beta - reference| (deg), coherence > 0.5', med_dbeta, med_dbeta < 0.2),
        ('max |beta - reference| (deg), coherence > 0.5', max_dbeta, max_dbeta < 2.0),
    ]
    print('hpcrs-co regression test against the original MEX implementation')
    ok = True
    for name, value, passed in checks:
        print('  %-52s %10.4g  %s' % (name, value, 'PASS' if passed else 'FAIL'))
        ok = ok and passed
    print('RESULT: PASS' if ok else 'RESULT: FAIL')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
