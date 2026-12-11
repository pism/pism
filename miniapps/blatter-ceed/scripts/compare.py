#!/usr/bin/env python3
"""Compare a solution saved by the mini-app (-o file) to a reference.

Usage: compare.py <solution> <reference> [tolerance]

<solution> is a PETSc binary Vec in the natural ordering, i.e. an array with the shape
(My, Mx, Mz, 2). <reference> is either a .npz file created by make_reference.py (with
arrays u and v of the shape (My, Mx, Mz)) or another solution saved by the mini-app.

Prints the maximum difference relative to the maximum magnitude of the reference and
exits with a non-zero status if it exceeds the tolerance (default: 1e-6).

Needs NumPy only.
"""
import sys

import numpy as np


def read_petsc_vec(filename):
    "Read a PETSc binary Vec (big-endian: class id, size, values)."
    with open(filename, "rb") as f:
        header = np.fromfile(f, dtype=">i4", count=2)
        if header[0] != 1211214:
            raise ValueError("{} is not a PETSc binary Vec".format(filename))
        return np.fromfile(f, dtype=">f8", count=header[1]).astype(float)


def load(filename, shape=None):
    "Return an array with the shape (My, Mx, Mz, 2)"
    if filename.endswith(".npz"):
        data = np.load(filename)
        return np.stack([data["u"], data["v"]], axis=-1)
    data = read_petsc_vec(filename)
    if shape is not None:
        return data.reshape(shape)
    return data


if __name__ == "__main__":
    solution, reference = sys.argv[1], sys.argv[2]
    tolerance = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-6

    ref = load(reference)
    sol = load(solution, ref.shape if ref.ndim > 1 else None)

    if sol.shape != ref.shape:
        print("shape mismatch: {} vs {}".format(sol.shape, ref.shape))
        sys.exit(1)

    scale = np.abs(ref).max()
    difference = np.abs(sol - ref).max() / scale

    ok = difference <= tolerance
    print("max |solution - reference| / max |reference| = {:.3e} (tolerance {:.1e}): {}".format(
        difference, tolerance, "ok" if ok else "FAILED"))
    sys.exit(0 if ok else 1)
