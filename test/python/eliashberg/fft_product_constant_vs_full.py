# ----------------------------------------------------------------------

""" Compare the implementations of the eliashberg products that use FFT.

The function `eliashberg_product_fft_constant` can only handle Gammas that are
constant in frequecny space, while `eliashberg_product_fft` can treat dynamic Gammas.
Here we test if both implementations give the same result for a Gamma that
is constant in momentum space.
This also tests the function 'split_into_dynamic_wk_and_constant_k', to
see if the split is done correctly.

Author: Stefan Käser (2020) stefan.kaeser7@gmail.com """

# ----------------------------------------------------------------------

import numpy as np

# ----------------------------------------------------------------------

from triqs.gfs import Gf
from triqs.mesh import MeshImFreq, MeshProduct
from triqs_tprf.lattice import dynamic_and_constant_to_tr, eliashberg_product_fft, eliashberg_product_fft_constant
from triqs_tprf.eliashberg import semi_random_initial_delta, preprocess_gamma_for_fft
from triqs_tprf.utilities import create_eliashberg_ingredients, create_g0_wk_for_test_model
from triqs_tprf.ParameterCollection import ParameterCollection

# ----------------------------------------------------------------------

def test_finite_window_product():
    # This even trial gap grows across the sampled window. Extrapolating
    # G Delta G from its last few points used to reverse the contact sign.
    beta, n, energy = 116., 64, 7.
    p = ParameterCollection(dim=1, norb=1, t=0., mu=0., beta=beta, nk=1, nw=n)
    g = create_g0_wk_for_test_model(p)
    kmesh = g.mesh.components[1]
    w = (2 * np.arange(-n, n) + 1) * np.pi / beta
    gap = g.copy()
    gap.data[:, 0, 0, 0] = (w**2 / (w**2 + energy**2))**2
    f = w**2 / (w**2 + energy**2)**2

    # Gamma = 2 + 2 delta_{nu,0}: the dynamic piece acts pointwise in frequency.
    dynamic = Gf(mesh=MeshProduct(MeshImFreq(beta, "Boson", n), kmesh), target_shape=[1]*4)
    dynamic.data[:] = 0.
    dynamic.data[n-1] = 2.
    constant = Gf(mesh=kmesh, target_shape=[1]*4)
    constant.data[:] = 2.
    dyn_tr, const_r = dynamic_and_constant_to_tr(dynamic, constant)
    contact = eliashberg_product_fft_constant(const_r, g, gap)
    full = eliashberg_product_fft(dyn_tr, const_r, g, gap)
    np.testing.assert_allclose(contact.data, -f.sum()/beta, atol=1e-8, rtol=0)
    np.testing.assert_allclose(full.data[:, 0, 0, 0], -(f.sum() + f)/beta, atol=1e-8, rtol=0)


def test_eliashberg_product_fft_constant(g0_wk, gamma):
    gamma.data[:] = np.random.rand(*gamma.data.shape[1:])
    gamma_dyn_tr, gamma_const_r = preprocess_gamma_for_fft(gamma)

    initial_delta = semi_random_initial_delta(g0_wk)

    delta_1 = eliashberg_product_fft_constant(gamma_const_r, g0_wk, initial_delta)
    delta_2 = eliashberg_product_fft(gamma_dyn_tr, gamma_const_r, g0_wk, initial_delta)

    np.testing.assert_allclose(delta_1.data, delta_2.data)

    print('The functions eliashberg_product_fft and eliashberg_product_fft_constant'
          ' yield the same result for a Gamma that is only constant in momentum space.'
          '\nThe function split_into_dynamic_wk_and_constant_k therefore also worked correcty.')

if __name__ == '__main__':
    test_finite_window_product()

    p = ParameterCollection(
                            dim = 2,
                            norb = 1,
                            t = 2.0,
                            mu = 0.0,
                            beta = 5,
                            U = 1.0,
                            Up = 0.0,
                            J = 0.0,
                            Jp = 0.0,
                            nk = 4,
                            nw = 200,
                                )
    eliashberg_ingredients = create_eliashberg_ingredients(p)
    g0_wk = eliashberg_ingredients.g0_wk
    gamma = eliashberg_ingredients.gamma

    test_eliashberg_product_fft_constant(g0_wk, gamma)
