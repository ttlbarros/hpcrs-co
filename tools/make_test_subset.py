#!/usr/bin/env python3
"""Create tests/data/geom2022_cmp74_subset.su from the full dataset.

Keeps the traces of data_synthetic_sn20.su with offsets 170-370 m and
midpoints within 60 m of CMP 74 (x = 745 m), and the first 151 samples
(0.6 s). For t0 < 0.5 s the CO-CRS result at offset 270 m, CMP 74, is
identical to the one obtained with the full dataset (same seed).

Usage: make_test_subset.py data_synthetic_sn20.su tests/data/geom2022_cmp74_subset.su
"""
import struct
import sys

NS_OUT = 151
src, dst = sys.argv[1], sys.argv[2]
raw = open(src, 'rb').read()
ns = struct.unpack_from('<h', raw, 114)[0]
tr = 240 + 4 * ns
out = bytearray()
for k in range(len(raw) // tr):
    h = raw[k * tr:k * tr + 240]
    cdp, = struct.unpack_from('<i', h, 20)
    off, = struct.unpack_from('<i', h, 36)
    sx, = struct.unpack_from('<i', h, 72)
    gx, = struct.unpack_from('<i', h, 80)
    if 170 <= off <= 370 and abs((sx + gx) / 2 - 745.0) <= 60.0:
        h = bytearray(h)
        struct.pack_into('<h', h, 114, NS_OUT)
        out += h + raw[k * tr + 240:k * tr + 240 + 4 * NS_OUT]
open(dst, 'wb').write(out)
print('%d traces written to %s' % (len(out) // (240 + 4 * NS_OUT), dst))
