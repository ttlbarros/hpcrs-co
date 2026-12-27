"""Compare the SU output of the checked-in regression gather in both byte orders."""
from pathlib import Path
import struct
import subprocess
import tempfile

# SU trace header: 240 bytes; the ns and dt words are unsigned.
HEADER = "7i4h8i2h4i13h2H31h6fi16h"
assert struct.calcsize("<" + HEADER) == 240


def convert_traces(raw, src, dst):
    """Convert a fixed-length CWP/SU trace file without using the C reader."""
    header_from = struct.Struct(src + HEADER)
    header_to = struct.Struct(dst + HEADER)
    ns = struct.unpack_from(src + "H", raw, 114)[0]
    floats_from, floats_to = (struct.Struct(e + f"{ns}f") for e in (src, dst))
    size = header_from.size + floats_from.size
    assert len(raw) % size == 0
    converted = bytearray()
    for offset in range(0, len(raw), size):
        converted += header_to.pack(*header_from.unpack_from(raw, offset))
        converted += floats_to.pack(*floats_from.unpack_from(raw, offset + 240))
    return bytes(converted)


def main():
    data = Path("tests/data")
    template = (data / "test_cmp74.cfg").read_text()
    src = data / "geom2022_cmp74_subset.su"
    reference = Path("tests/out/test_cmp74")
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        big_input = root / "big.su"
        big_input.write_bytes(convert_traces(src.read_bytes(), "<", ">"))
        cfg, out = root / "test.cfg", root / "result"
        cfg.write_text(template.replace(str(src), str(big_input))
                       .replace(str(reference), str(out)))
        subprocess.run(["./hpcrs_co", cfg], check=True, stdout=subprocess.DEVNULL)
        for result in ("data", "coher", "betas", "betag"):
            suffix = f".{result}.co.su"
            expected = Path(str(reference) + suffix).read_bytes()
            actual = Path(str(out) + suffix).read_bytes()
            assert actual == convert_traces(expected, "<", ">"), result

        # Multi-offset processing takes a different path to the SU writer.
        quick = cfg.read_text().replace("iter_max = 400", "iter_max = 2")
        multi = quick.replace("offset_0 = 270.0", "offset_0 = 270, 250")
        cfg.write_text(multi)
        subprocess.run(["./hpcrs_co", cfg], check=True, stdout=subprocess.DEVNULL)
        little_out = root / "little"
        cfg.write_text(multi.replace(str(big_input), str(src))
                       .replace(str(out), str(little_out)))
        subprocess.run(["./hpcrs_co", cfg], check=True, stdout=subprocess.DEVNULL)
        for offset in (270, 250):
            suffix = f"_off_{offset}.data.co.su"
            expected = Path(str(little_out) + suffix).read_bytes()
            actual = Path(str(out) + suffix).read_bytes()
            assert actual == convert_traces(expected, "<", ">"), offset

        # 0x0101 samples give the same trace length in either byte order.
        # Retain the first 151 real samples and extend each trace with zeros.
        little = src.read_bytes()
        ns = struct.unpack_from("<H", little, 114)[0]
        stride = 240 + 4 * ns
        ambiguous = bytearray()
        for pos in range(0, len(little), stride):
            trace = bytearray(little[pos:pos + stride])
            struct.pack_into("<H", trace, 114, 257)
            ambiguous.extend(trace + bytes((257 - ns) * 4))
        big_input.write_bytes(convert_traces(ambiguous, "<", ">"))
        cfg.write_text(quick)
        invalid = subprocess.run(["./hpcrs_co", cfg], capture_output=True, text=True)
        assert invalid.returncode and "input_endian" in invalid.stderr, invalid.stderr
        cfg.write_text(quick + "\ninput_endian = big\n")
        subprocess.run(["./hpcrs_co", cfg], check=True, stdout=subprocess.DEVNULL)
        actual = Path(str(out) + ".data.co.su").read_bytes()
        big_input.write_bytes(ambiguous)
        cfg.write_text(quick + "\ninput_endian = little\n")
        subprocess.run(["./hpcrs_co", cfg], check=True, stdout=subprocess.DEVNULL)
        expected = Path(str(out) + ".data.co.su").read_bytes()
        assert actual == convert_traces(expected, "<", ">")

        # A partial last trace cannot describe a fixed-length SU volume.
        big_input.write_bytes(big_input.read_bytes()[:-1])
        invalid = subprocess.run(["./hpcrs_co", cfg], capture_output=True, text=True)
        assert invalid.returncode and "trace length" in invalid.stderr, invalid.stderr
    print("SU input/output in both byte orders: PASS")


if __name__ == "__main__":
    main()
