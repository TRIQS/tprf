"""DLR Eliashberg products on a three-orbital model: eliashberg_g_delta_g_product and
eliashberg_product_fft against the per-element DLR convolution they replaced (reference
data in dlr_product_multiorbital.ref.h5), and construct_phi_wk on a DLR mesh against
Phi = U chi U."""

import numpy as np
from h5 import HDFArchive
from triqs.gfs import Gf
from triqs.mesh import MeshDLRImFreq, MeshBrZone
from triqs.lattice import BravaisLattice, BrillouinZone
from triqs_tprf.lattice import (lattice_dyson_g0_wk, eliashberg_g_delta_g_product,
                                eliashberg_product_fft, construct_phi_wk)
from triqs_tprf.lattice_utils import imtime_bubble_chi0_wk
from triqs_tprf.eliashberg import preprocess_gamma_for_fft

nc, nk, beta = 3, 4, 10.0


def inputs():
    kmesh = MeshBrZone(BrillouinZone(BravaisLattice(np.eye(3))), [nk] * 3)
    h = np.array([[0.3, 0.2, 0.1j], [0.2, -0.2, 0.15], [-0.1j, 0.15, 0.0]])
    e_k = Gf(mesh=kmesh, target_shape=[nc, nc])
    for k in kmesh:
        c = np.cos(k.value)
        e_k[k] = h - np.diag([2 * c.sum(), 1.5 * c[0] + c[1], c[2] - c[0]])
    xi = np.linalg.eigvalsh(e_k.data)
    wmesh = MeshDLRImFreq(beta, "Fermion", 3 * np.abs(xi).max(), 1e-10, True)
    g_wk = lattice_dyson_g0_wk(mu=0.1, e_k=e_k, mesh=wmesh)
    M = np.array([[1.0, 0.3, 0.2j], [0.1, 0.5, 0.0], [0.4, -0.2j, 0.7]])
    delta_wk = g_wk.copy()
    for i, w in enumerate(wmesh):
        for j, k in enumerate(kmesh):
            delta_wk.data[i, j] = M * (np.cos(k.value[0]) - np.cos(k.value[1]) + 0.5) * (
                1 / (w.value - 0.7) + 1 / (w.value + 0.4))
    chi0_wk = imtime_bubble_chi0_wk(g_wk, nw=-1, verbose=False)
    U = np.zeros((nc,) * 4, dtype=complex)
    for a in range(nc):
        for b in range(nc):
            U[a, a, b, b] = 1.0 if a == b else 0.6
            if a != b:
                U[a, b, b, a] = U[a, b, a, b] = 0.2
    return g_wk, delta_wk, chi0_wk, U


def phi_numpy(chi0_wk, U):
    V = U.reshape(nc * nc, nc * nc)
    X = np.asarray(chi0_wk.data).reshape(-1, nc * nc, nc * nc)
    return (V @ X @ V).reshape(chi0_wk.data.shape)


def products(g_wk, delta_wk, chi0_wk, U):
    gamma = chi0_wk.copy()
    gamma.data[:] = phi_numpy(chi0_wk, U) + 0.5 * U
    const = Gf(mesh=gamma.mesh.components[1], target_shape=gamma.target_shape)
    const.data[:] = 0.5 * U
    gamma_tr, const_r = preprocess_gamma_for_fft(gamma, const)
    F_wk = eliashberg_g_delta_g_product(g_wk, delta_wk)
    D_wk = eliashberg_product_fft(gamma_tr, const_r, g_wk, delta_wk)
    return np.asarray(F_wk.data), np.asarray(D_wk.data)


def rel(a, b):
    return np.abs(a - b).max() / np.abs(b).max()


if __name__ == "__main__":
    g_wk, delta_wk, chi0_wk, U = inputs()
    F, D = products(g_wk, delta_wk, chi0_wk, U)
    with HDFArchive("dlr_product_multiorbital.ref.h5", "r") as ar:
        F_ref, D_ref = ar["F_wk"], ar["delta_out_wk"]
    print("g_delta_g_product rel. diff", rel(F, F_ref))
    print("eliashberg_product_fft rel. diff", rel(D, D_ref))
    assert rel(F, F_ref) < 1e-11
    assert rel(D, D_ref) < 1e-11

    phi = np.asarray(construct_phi_wk(chi0_wk, U).data)
    print("construct_phi_wk (DLR) rel. diff", rel(phi, phi_numpy(chi0_wk, U)))
    assert rel(phi, phi_numpy(chi0_wk, U)) < 1e-13
