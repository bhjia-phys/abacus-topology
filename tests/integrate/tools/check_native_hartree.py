#!/usr/bin/env python3
"""Check a small full-mesh SCF Hartree export in Ry against its native CSR blocks."""
import argparse
from pathlib import Path
import re

import numpy as np

from compare_hsr_binary import read_text_reference


def read_blocks(path, spin, nspin):
    lines = path.read_text().splitlines()
    header = [int(line.split()[0]) for line in lines[2:6]]
    n, records = read_text_reference(path, "real")
    if header != [nspin, spin, n, len(records)] or not records:
        raise ValueError(f"invalid VH dimensions or spin in {path}")
    blocks = {}
    for r, values, cols, ptr in records:
        if r in blocks or ptr[0] != 0 or ptr[-1] != len(values) or min(np.diff(ptr)) < 0:
            raise ValueError(f"invalid CSR block {r}")
        rows = np.repeat(np.arange(n), np.diff(ptr))
        if any(c < 0 or c >= n for c in cols) or len(set(zip(rows, cols))) != len(cols):
            raise ValueError(f"invalid CSR columns {r}")
        matrix = np.zeros((n, n))
        matrix[rows, cols] = values
        blocks[r] = matrix
    for r, matrix in blocks.items():
        reverse = tuple(-x for x in r)
        np.testing.assert_allclose(matrix, blocks[reverse].T, rtol=0, atol=2e-8)
    return blocks


def check(native, sampling, nspin):
    lines = sampling.read_text().splitlines()
    points = [np.array(line.split()[2:5], float) for line in lines[2:]]
    if not points or len(points) != int(lines[1].split()[0]):
        raise ValueError("missing k points")
    first = None
    largest = 0.0
    for spin in range(1, nspin + 1):
        blocks = read_blocks(native / f"vh{spin}_nao.csr", spin, nspin)
        if first is None:
            first = blocks
        if first.keys() != blocks.keys():
            raise ValueError("inconsistent spin translations")
        for r in blocks:
            np.testing.assert_array_equal(first[r], blocks[r])
        suffix = f"s{spin}" if nspin == 2 else ""
        for ik, k in enumerate(points, 1):
            path = native / f"vhkk{ik}{suffix}_nao.txt"
            pairs = re.findall(r"\(([^,]+),([^)]+)\)", path.read_text())
            folded = sum(np.exp(2j * np.pi * np.dot(k, r)) * m for r, m in blocks.items())
            dense = np.array([complex(float(a), float(b)) for a, b in pairs]).reshape(folded.shape)
            if not np.isfinite(dense).all() or not np.isfinite(folded).all() or not dense.any():
                raise ValueError(f"invalid Hartree matrix {path}")
            # Both files are printed with eight digits after the decimal.
            np.testing.assert_allclose(dense, folded, rtol=0, atol=2e-8, err_msg=str(path))
            largest = max(largest, np.max(abs(dense - folded)))
    print(f"{nspin} spin(s), {len(points)} k points, max absolute error {largest:.4g} Ry")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path, help="SCF output directory with vh* files")
    parser.add_argument("sampling", type=Path, help="corresponding OUT.librpa/bz_sampling_out")
    parser.add_argument("--nspin", type=int, choices=(1, 2), default=1)
    args = parser.parse_args()
    check(args.native, args.sampling, args.nspin)
