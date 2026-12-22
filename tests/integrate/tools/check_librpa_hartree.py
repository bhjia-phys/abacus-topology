#!/usr/bin/env python3
"""Compare small full-grid, same-layout LibRPA exports with Hartree off/on."""
import argparse
import hashlib
from pathlib import Path

import numpy as np

from check_librpa_producer import _check_v1_binary, _lri_layout, _upper_pair, _v1_layout


def require(condition, message):
    if not condition:
        raise ValueError(message)


def basis(path, species):
    rows = path.read_text().splitlines()
    types, total, _ = rows[0].split()
    sizes = dict(map(int, line.split()) for line in rows[1:1 + int(types)])
    counts = tuple(sizes[t] for t in species)
    require(min(counts) > 0 and sum(counts) == int(total), f"bad basis {path}")
    return counts


def read_c(root, prefix, nao, aux):
    blocks = {}
    for path in sorted(root.glob(prefix + "*.txt")):
        data, header, records, pos = _lri_layout(path, "lri_coeff_v1")
        require(header[1] == len(nao) and header[3] == header[4], f"bad header {path}")
        for i, j, x, y, z, peak, offset in records:
            key = i, j, x, y, z
            require(1 <= i <= len(nao) and 1 <= j <= len(nao), f"bad atoms {key}")
            require(key not in blocks and offset == pos, f"duplicate key or bad offset {key}")
            size = nao[i-1] * nao[j-1] * aux[i-1]
            values = np.frombuffer(data, "<f8", size, offset)
            require(np.isfinite(values).all() and abs(values).max() == peak, f"bad values {key}")
            blocks[key] = values
            pos += 8 * size
        require(pos == len(data), f"unexpected payload size {path}")
    require(blocks, f"no blocks for {prefix}")
    return blocks


def read_metric(root, aux, gamma):
    path = root / f"v1_coulomb_hartree_iq_{gamma}_rank0.dat"
    require(list(root.glob("v1_coulomb_hartree*")) == [path], "expected one Gamma metric")
    _check_v1_binary(path, "coulomb_v1")
    data, header, _, sizes, table, pos = _v1_layout(path, "coulomb_v1")
    require(header[1] == gamma and sizes == aux, "wrong Gamma index or active basis")
    n = len(aux)
    require(len(table) == n * (n+1) // 2, "missing Hartree atom pairs")
    start = np.cumsum((0,) + aux)
    v = np.zeros((sum(aux), sum(aux)))
    for index, (pair, offset) in enumerate(table):
        require(index == pair and pos == offset, "wrong pair order or offset")
        i, j = _upper_pair(pair, n)
        block = np.frombuffer(data, "<c16", aux[i] * aux[j], offset).reshape(aux[i], aux[j])
        require(np.isfinite(block).all() and abs(block.imag).max() < 1e-13, "invalid metric")
        a, b = slice(start[i], start[i+1]), slice(start[j], start[j+1])
        v[a, b] = block.real
        if i != j:
            v[b, a] = block.real.T
        pos += block.nbytes
    require(pos == len(data) and np.max(abs(v)) > 0, "empty or trailing metric")
    np.testing.assert_allclose(v, v.T, atol=1e-11, rtol=0)
    require(np.linalg.eigvalsh(v)[0] >= -1e-10 * np.linalg.norm(v), "indefinite metric")
    return v


def fold(blocks, mesh):
    result = {}
    for (i, j, *r), block in blocks.items():
        key = (i, j) + tuple(x % p for x, p in zip(r, mesh))
        result[key] = result.get(key, 0) + block
    return result


def check_hartree(root):
    stru = root / "stru_out.txt"
    lines = (stru if stru.exists() else root / "stru_out").read_text().splitlines()
    species = [int(line.split()[3]) for line in lines[7:7 + int(lines[6])]]
    nao = basis(root / "basis_wfc_out", species)
    rows = (root / "bz_sampling_out").read_text().splitlines()
    mesh = tuple(map(int, rows[0].split()))
    require(len(mesh) == 3 and min(mesh) > 0 and np.prod(mesh) == len(rows)-2, "expected full grid")
    gamma, = [int(row.split()[0]) for row in rows[2:]
              if np.linalg.norm(np.array(row.split()[2:5], float)) < 1e-10]
    families = [("", "basis_aux_out")]
    if (root / "basis_aux_shrink_out").exists():
        families.append(("shrinked_", "basis_aux_shrink_out"))
    raw = {}
    for name, filename in families:
        aux = basis(root / filename, species)
        suffix = name + "data_"
        raw[name] = read_c(root, "v1_Cs_hartree_" + suffix, nao, aux)
        regular = read_c(root, "v1_Cs_" + suffix, nao, aux)
        folded = fold(raw[name], mesh)
        result = fold(regular, mesh)
        require(len(result) == len(regular) and result.keys() == folded.keys(), "wrong folded keys")
        for key in result:
            np.testing.assert_allclose(folded[key], result[key], rtol=1e-10, atol=1e-11)
        print(filename, "physical/folded blocks", len(raw[name]), len(regular))
    return raw, read_metric(root, aux, gamma)


def ordinary_files(root):
    files = {}
    for path in root.iterdir():
        if path.is_file() and not path.name.startswith(("v1_Cs_hartree_", "v1_coulomb_hartree_")):
            files[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    for prefix in ("v1_Cs_data_", "v1_coulomb_cut_iq_", "v1_coulomb_full_iq_",
                   "basis_wfc_out", "basis_aux_out", "bz_sampling_out"):
        require(any(s.startswith(prefix) for s in files), f"missing {prefix}")
    return files


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("candidate", type=Path)
    p.add_argument("--baseline", type=Path, help="unmodified producer directory, identical runtime")
    p.add_argument("--off", action="store_true", help="require no Hartree files")
    p.add_argument("--reference", type=Path, help="matched independent Hartree export")
    args = p.parse_args()
    current = ordinary_files(args.candidate)
    if args.baseline:
        ref = ordinary_files(args.baseline)
        changed = [s for s in ref.keys() | current.keys() if ref.get(s) != current.get(s)]
        require(not changed, f"ordinary export changed: {changed}")
        print("byte-identical ordinary files", len(ref))
    if args.off:
        require(not args.reference and len(current) == sum(f.is_file() for f in args.candidate.iterdir()),
                "unexpected Hartree data in disabled mode")
        return
    raw, v = check_hartree(args.candidate)
    if args.reference:
        ref_raw, ref_v = check_hartree(args.reference)
        require(raw.keys() == ref_raw.keys(), "different basis families")
        for name, blocks in raw.items():
            require(blocks.keys() == ref_raw[name].keys(), "different physical translations")
            for key, block in blocks.items():
                np.testing.assert_allclose(block, ref_raw[name][key], atol=1e-10, rtol=1e-9)
        np.testing.assert_allclose(v, ref_v, atol=1e-10, rtol=1e-9)
        print("reference metric max absolute difference", abs(v - ref_v).max())


if __name__ == "__main__":
    main()
