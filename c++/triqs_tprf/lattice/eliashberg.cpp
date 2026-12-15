/*******************************************************************************
 *
 * TRIQS: a Toolbox for Research in Interacting Quantum Systems
 *
 * Copyright (C) 2019, The Simons Foundation and S. Käser
 * Authors: S. Käser, H. U.R. Strand
 *
 * TRIQS is free software: you can redistribute it and/or modify it under the
 * terms of the GNU General Public License as published by the Free Software
 * Foundation, either version 3 of the License, or (at your option) any later
 * version.
 *
 * TRIQS is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
 * details.
 *
 * You should have received a copy of the GNU General Public License along with
 * TRIQS. If not, see <http://www.gnu.org/licenses/>.
 *
 ******************************************************************************/

#include "common.hpp"

#include "eliashberg.hpp"
#include <omp.h>
#include "../mpi.hpp"

#include "gf.hpp"
#include "fourier.hpp"

namespace triqs_tprf {

// Helper function computing F = GG \Delta

template<typename F_out_t, typename g_t>  
F_out_t eliashberg_g_delta_g_product_template(g_t g_wk, g_t delta_wk) {

  auto wmesh = std::get<0>(delta_wk.mesh());
  auto kmesh = std::get<1>(delta_wk.mesh());

  auto wmesh_gf = std::get<0>(g_wk.mesh());

  if (wmesh.size() > wmesh_gf.size())
      TRIQS_RUNTIME_ERROR << "The size of the Matsubara frequency mesh of the Green's function"
          " (" << wmesh_gf.size() << ") must be atleast the size of the mesh of Delta (" <<
          wmesh.size() << ").";

  auto F_wk = make_gf(delta_wk);
  F_wk *= 0.;

  auto meshes_mpi = mpi_view(delta_wk.mesh());
#pragma omp parallel for
  for (unsigned int idx = 0; idx < meshes_mpi.size(); idx++){
    auto &[w, k] = meshes_mpi[idx];

    for (auto [d, c] : F_wk.target_indices()) {
      for (auto [e, f] : delta_wk.target_indices()) {
        F_wk[w, k](d, c) += g_wk[w, k](c, f) * nda::conj(g_wk[w, -k](e, d)) * delta_wk[w, k](e, f);
      }
    }
  }

  F_wk = mpi::all_reduce(F_wk);

  return F_wk;
}

g_wk_t eliashberg_g_delta_g_product(g_wk_vt g_wk, g_wk_vt delta_wk) {
  return eliashberg_g_delta_g_product_template<g_wk_t, g_wk_vt>(g_wk, delta_wk);
}

g_Dwk_t eliashberg_g_delta_g_product(g_Dwk_vt g_wk, g_Dwk_vt delta_wk) {

  // Performing the product of (G*G) * delta in DLR coefficient space
  // removes spurious eigenvectors in the linearized Eliashberg equation.
  // (H. U.R. Strand July 2023)

  auto wmesh = std::get<0>(delta_wk.mesh());
  auto kmesh = std::get<1>(delta_wk.mesh());

  auto wmesh_gf = std::get<0>(g_wk.mesh());

  if (wmesh.size() > wmesh_gf.size())
      TRIQS_RUNTIME_ERROR << "The size of the Matsubara frequency mesh of the Green's function"
          " (" << wmesh_gf.size() << ") must be atleast the size of the mesh of Delta (" <<
          wmesh.size() << ").";

  auto F_wk = make_gf(delta_wk);
  F_wk *= 0.;

  auto const &ifops = wmesh.dlr_if();
  auto const &itops = wmesh.dlr_it();
  itops.convolve_init(); // NB! Initialization not thread-safe, trigger it manually here.

  int nb = delta_wk.target_shape()[0], r = wmesh.size();
  double beta = wmesh.beta();

  auto mesh_mpi = mpi_view(kmesh);
#pragma omp parallel for
  for (unsigned int idx = 0; idx < mesh_mpi.size(); idx++){
    auto & k = mesh_mpi[idx];

    // F_dc = sum_ef G_cf(k) G*_ed(-k) * delta_ef(k), every orbital term in one
    // matrix-valued convolution: gg[(d, c), (e, f)] * dv[(e, f)]
    nda::array<std::complex<double>, 3> gg(r, nb * nb, nb * nb), dv(r, nb * nb, 1);
    int i = 0;
    for (auto w : wmesh) {
      auto g = g_wk[w, k];
      auto gm = g_wk[w, -k];
      auto dl = delta_wk[w, k];
      for (int d = 0; d < nb; ++d)
        for (int c = 0; c < nb; ++c)
          for (int e = 0; e < nb; ++e)
            for (int f = 0; f < nb; ++f) gg(i, d * nb + c, e * nb + f) = g(c, f) * nda::conj(gm(e, d));
      for (int e = 0; e < nb; ++e)
        for (int f = 0; f < nb; ++f) dv(i, e * nb + f, 0) = dl(e, f);
      ++i;
    }

    auto f_t = itops.convolve(beta, ifops.vals2coefs(beta, gg), ifops.vals2coefs(beta, dv));
    auto f_w = ifops.coefs2vals(beta, itops.vals2coefs(f_t));

    i = 0;
    for (auto w : wmesh) {
      for (int d = 0; d < nb; ++d)
        for (int c = 0; c < nb; ++c) F_wk[w, k](d, c) = f_w(i, d * nb + c, 0);
      ++i;
    }
  }

  F_wk = mpi::all_reduce(F_wk);

  return F_wk;  
}

g_wk_t eliashberg_product(chi_wk_vt Gamma_pp, g_wk_vt g_wk,
                       g_wk_vt delta_wk) {

  //auto [wmesh, kmesh] = delta_wk.mesh();
  auto wmesh = std::get<0>(delta_wk.mesh());
  auto kmesh = std::get<1>(delta_wk.mesh());

  auto gamma_wmesh = std::get<0>(Gamma_pp.mesh());

  if (2*wmesh.size() > gamma_wmesh.size())
      TRIQS_RUNTIME_ERROR << "The size of the Matsubara frequency mesh of Gamma"
          " (" << gamma_wmesh.size() << ") must be atleast TWICE the size of the mesh of Delta (" <<
          wmesh.size() << ").";

  auto F_wk = eliashberg_g_delta_g_product(g_wk, delta_wk);

  auto delta_wk_out = make_gf(delta_wk);
  delta_wk_out *= 0.;

  auto arr = mpi_view(kmesh);
#pragma omp parallel for
  for (int kidx = 0; kidx < arr.size(); kidx++) {
      auto &k = arr[kidx];
      for (auto w : wmesh) {
        for (auto [n, q] : delta_wk.mesh())
          for (auto [c, a, d, b] : Gamma_pp.target_indices())
            delta_wk_out[w, k](a, b) += -0.5 * Gamma_pp(w - n, k - q)(c, a, d, b) * F_wk[n, q](d, c);
      }
  }

  delta_wk_out /= (wmesh.beta() * kmesh.size());

  delta_wk_out = mpi::all_reduce(delta_wk_out);

  return delta_wk_out;
}

std::tuple<chi_tr_t, chi_r_t> dynamic_and_constant_to_tr(chi_wk_vt Gamma_pp_dyn_wk, chi_k_vt Gamma_pp_const_k) {

    auto Gamma_pp_dyn_wr = fourier_wk_to_wr_general_target(Gamma_pp_dyn_wk);
    auto Gamma_pp_dyn_tr = fourier_wr_to_tr_general_target(Gamma_pp_dyn_wr);

    auto Gamma_pp_const_r = make_gf_from_fourier<0>(Gamma_pp_const_k);

    return {Gamma_pp_dyn_tr, Gamma_pp_const_r}; 
}

std::tuple<chi_Dtr_t, chi_r_t> dynamic_and_constant_to_tr(chi_Dwk_vt Gamma_pp_dyn_wk, chi_k_vt Gamma_pp_const_k) {

    auto Gamma_pp_dyn_wr = fourier_wk_to_wr_general_target(Gamma_pp_dyn_wk);
    auto Gamma_pp_dyn_tr = fourier_Dwr_to_Dtr_general_target(Gamma_pp_dyn_wr);

    auto Gamma_pp_const_r = make_gf_from_fourier<0>(Gamma_pp_const_k);

    return {Gamma_pp_dyn_tr, Gamma_pp_const_r}; 
}

e_r_t eliashberg_constant_gamma_f_product(chi_r_vt Gamma_pp_const_r, g_tr_t F_tr) {

  auto _ = all_t{};

  auto delta_r_out = make_gf(std::get<1>(F_tr.mesh()), F_tr.target());
  delta_r_out *= 0.;

  for (auto r : std::get<1>(F_tr.mesh())) {
      auto F_t = F_tr[_, r];
      for (auto [c, a, d, b] : Gamma_pp_const_r.target_indices()) delta_r_out[r](a, b) += -0.5 * Gamma_pp_const_r[r](c, a, d, b) * F_t(0)(d, c);
  }

  return delta_r_out;
}

e_r_t eliashberg_constant_gamma_f_product(chi_r_vt Gamma_pp_const_r, g_Dtr_t F_tr) {

  auto _ = all_t{};
  auto tmesh = std::get<0>(F_tr.mesh());

  auto delta_r_out = make_gf(std::get<1>(F_tr.mesh()), F_tr.target());
  delta_r_out *= 0.;

  for (auto r : std::get<1>(F_tr.mesh())) {
    g_Dt_t F_t({tmesh}, F_tr.target_shape());
    F_t() = F_tr[_, r];
    auto F_Dc = make_gf_dlr(F_t);
    for (auto [c, a, d, b] : Gamma_pp_const_r.target_indices())
        delta_r_out[r](a, b) += -0.5 * Gamma_pp_const_r[r](c, a, d, b) * F_Dc(0)(d, c);
  }

  return delta_r_out;
}

template<typename delta_t, typename chi_t, typename F_t>  
delta_t eliashberg_dynamic_gamma_f_product_template(chi_t Gamma_pp_dyn_tr, F_t F_tr) {

  //auto [tmesh, rmesh] = F_tr.mesh();
  auto tmesh = std::get<0>(F_tr.mesh());
  auto rmesh = std::get<1>(F_tr.mesh());

  auto delta_tr_out = make_gf(F_tr);
  delta_tr_out *= 0.;

  auto tmesh_gamma = std::get<0>(Gamma_pp_dyn_tr.mesh());

  // Test if the tau meshs of delta and gamma are compatible. If not raise an error, because
  // it would lead to wrong results.
  if (tmesh.size() != tmesh_gamma.size()) 
      TRIQS_RUNTIME_ERROR << "The size of the imaginary time mesh of Gamma"
          " (" << tmesh_gamma.size() << ") must be the size of the mesh of Delta (" <<
          tmesh.size() << ").";

  auto meshes_mpi = mpi_view(F_tr.mesh());
#pragma omp parallel for
  for (unsigned int idx = 0; idx < meshes_mpi.size(); idx++){
      auto &[t, r] = meshes_mpi[idx];
      auto gam = Gamma_pp_dyn_tr[t, r];
      auto F = F_tr[t, r];
      auto delta = delta_tr_out[t, r];

      for (auto [c, a, d, b] : Gamma_pp_dyn_tr.target_indices())
        delta(a, b) += -0.5 * gam(c, a, d, b) * F(d, c);
  }

  delta_tr_out = mpi::all_reduce(delta_tr_out);

  return delta_tr_out;
}

g_tr_t eliashberg_dynamic_gamma_f_product(chi_tr_vt Gamma_pp_dyn_tr, g_tr_vt F_tr) {
  return eliashberg_dynamic_gamma_f_product_template<g_tr_t, chi_tr_vt, g_tr_vt>(Gamma_pp_dyn_tr, F_tr);
}

g_Dtr_t eliashberg_dynamic_gamma_f_product(chi_Dtr_vt Gamma_pp_dyn_tr, g_Dtr_vt F_tr) {
  return eliashberg_dynamic_gamma_f_product_template<g_Dtr_t, chi_Dtr_vt, g_Dtr_vt>(Gamma_pp_dyn_tr, F_tr);
}


template<typename delta_out_t, typename chi_t, typename g_t>  
delta_out_t eliashberg_product_fft_template(chi_t Gamma_pp_dyn_tr, chi_r_vt Gamma_pp_const_r,
                                   g_t g_wk, g_t delta_wk) {

  auto F_wk = eliashberg_g_delta_g_product(g_wk, delta_wk);
  auto F_wr = fourier_wk_to_wr(F_wk);
  auto F_tr = fourier_wr_to_tr(F_wr);

  auto delta_tr_out = eliashberg_dynamic_gamma_f_product(Gamma_pp_dyn_tr, F_tr);
  auto delta_r_out = eliashberg_constant_gamma_f_product(Gamma_pp_const_r, F_tr);

  // FIXME
  // This raises warnings when used with random delta input, e.g. eigenvalue finder
  auto delta_wr_out = fourier_tr_to_wr(delta_tr_out);
  // Combine dynamic and constant part
  auto _ = all_t{};
  for (auto w : std::get<0>(delta_wr_out.mesh())) delta_wr_out[w, _] += delta_r_out;

  auto delta_wk_out = fourier_wr_to_wk(delta_wr_out);
  return delta_wk_out;
}

g_wk_t eliashberg_product_fft(chi_tr_vt Gamma_pp_dyn_tr, chi_r_vt Gamma_pp_const_r, g_wk_vt g_wk, g_wk_vt delta_wk) {
  return eliashberg_product_fft_template<g_wk_t, chi_tr_vt, g_wk_vt>(Gamma_pp_dyn_tr, Gamma_pp_const_r, g_wk, delta_wk);
}

g_Dwk_t eliashberg_product_fft(chi_Dtr_vt Gamma_pp_dyn_tr, chi_r_vt Gamma_pp_const_r, g_Dwk_vt g_wk, g_Dwk_vt delta_wk) {
  return eliashberg_product_fft_template<g_Dwk_t, chi_Dtr_vt, g_Dwk_vt>(Gamma_pp_dyn_tr, Gamma_pp_const_r, g_wk, delta_wk);
}

// optimized version if there is only a constant term

template<typename delta_out_t, typename g_t>  
delta_out_t eliashberg_product_fft_constant_template(chi_r_vt Gamma_pp_const_r,
                                        g_t g_wk, g_t delta_wk) {

  auto F_wk = eliashberg_g_delta_g_product(g_wk, delta_wk);
  auto F_wr = fourier_wk_to_wr(F_wk);
  auto F_tr = fourier_wr_to_tr(F_wr);

  auto delta_r_out = eliashberg_constant_gamma_f_product(Gamma_pp_const_r, F_tr);
  auto delta_k_out = make_gf_from_fourier<0>(delta_r_out);

  auto delta_wk_out = make_gf(F_wk);
  delta_wk_out *= 0.;

  auto _ = all_t{};
  for (auto w : std::get<0>(delta_wk_out.mesh())) delta_wk_out[w, _] += delta_k_out;

  return delta_wk_out;
}

g_wk_t eliashberg_product_fft_constant(chi_r_vt Gamma_pp_const_r, g_wk_vt g_wk, g_wk_vt delta_wk) {
  return eliashberg_product_fft_constant_template<g_wk_t, g_wk_vt>(Gamma_pp_const_r, g_wk, delta_wk);
}

g_Dwk_t eliashberg_product_fft_constant(chi_r_vt Gamma_pp_const_r, g_Dwk_vt g_wk, g_Dwk_vt delta_wk) {
  return eliashberg_product_fft_constant_template<g_Dwk_t, g_Dwk_vt>(Gamma_pp_const_r, g_wk, delta_wk);
}


template <typename chi_t, typename chi_vt>
chi_t construct_phi_wk_template(chi_vt chi, array_contiguous_view<std::complex<double>, 4> U) {

  using scalar_t = typename chi_t::scalar_t;

  size_t nb = chi.target_shape()[0];

  auto phi_wk = make_gf(chi);
  phi_wk *= 0;

  // PH grouping of the vertex, from cc+cc+, permuting the last two indices.
  auto U_matrix = make_matrix_view(group_indices_view(U, idx_group<0, 1>, idx_group<3, 2>));

  auto meshes_mpi = mpi_view(phi_wk.mesh());

#pragma omp parallel for
  for (unsigned int idx = 0; idx < meshes_mpi.size(); idx++){
      auto &[w, k] = meshes_mpi[idx];

      array<scalar_t, 4> phi_arr{nb, nb, nb, nb};
      array<scalar_t, 4> chi_arr{chi[w, k]};

      // PH grouping of the vertex, from cc+cc+, permuting the last two indices.
      auto phi_matrix = make_matrix_view(group_indices_view(phi_arr, idx_group<0, 1>, idx_group<3, 2>));
      // PH grouping of the susceptibilites, from c+cc+c, permuting the last two indices.
      auto chi_matrix = make_matrix_view(group_indices_view(chi_arr, idx_group<0, 1>, idx_group<3, 2>));

      phi_matrix = U_matrix * chi_matrix * U_matrix;

      phi_wk[w, k] = phi_arr;
  }
  phi_wk = mpi::all_reduce(phi_wk);

  return phi_wk;
}

chi_wk_t construct_phi_wk(chi_wk_vt chi, array_contiguous_view<std::complex<double>, 4> U) {
  return construct_phi_wk_template<chi_wk_t>(chi, U);
}

chi_Dwk_t construct_phi_wk(chi_Dwk_vt chi, array_contiguous_view<std::complex<double>, 4> U) {
  return construct_phi_wk_template<chi_Dwk_t>(chi, U);
}

} // namespace triqs_tprf
