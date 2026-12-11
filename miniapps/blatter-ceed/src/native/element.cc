/* Copyright (C) 2020, 2021, 2022, 2023, 2026 PISM Authors
 *
 * This file is part of PISM.
 *
 * PISM is free software; you can redistribute it and/or modify it under the
 * terms of the GNU General Public License as published by the Free Software
 * Foundation; either version 3 of the License, or (at your option) any later
 * version.
 *
 * PISM is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
 * details.
 *
 * You should have received a copy of the GNU General Public License
 * along with PISM; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA
 */

#include <cmath>

#include "element.hh"

namespace fem {

static void tensor_product_quadrature(unsigned int n, const double *points1, const double *weights1,
                                      std::vector<QuadPoint> &points, std::vector<double> &weights) {
  points.resize(n * n);
  weights.resize(n * n);

  unsigned int q = 0;
  for (unsigned int j = 0; j < n; ++j) {
    for (unsigned int i = 0; i < n; ++i) {
      points[q]  = { points1[i], points1[j], 0.0 };
      weights[q] = weights1[i] * weights1[j];
      ++q;
    }
  }
}

Q1Quadrature4::Q1Quadrature4() {
  const double A = 1.0 / sqrt(3.0), points2[2] = { -A, A }, weights2[2] = { 1.0, 1.0 };

  tensor_product_quadrature(2, points2, weights2, m_points, m_weights);
}

Q1QuadratureN::Q1QuadratureN(unsigned int N) {
  std::vector<double> xi(N), w(N);
  const double        dxi = 2.0 / N;
  for (unsigned int k = 0; k < N; ++k) {
    xi[k] = -1.0 + dxi * (k + 0.5);
    w[k]  = 2.0 / N;
  }

  tensor_product_quadrature(N, xi.data(), w.data(), m_points, m_weights);
}

Q13DQuadrature8::Q13DQuadrature8() {
  double xis[8]   = { -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0 };
  double etas[8]  = { -1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0 };
  double zetas[8] = { -1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0 };

  m_points.resize(8);
  m_weights.resize(8);

  double C = 1.0 / sqrt(3.0);

  for (int k = 0; k < 8; ++k) {
    m_points[k]  = { C * xis[k], C * etas[k], C * zetas[k] };
    m_weights[k] = 1.0;
  }
}

namespace q13d {

Germ chi(unsigned int k, const QuadPoint &p) {
  /* Coordinates of the nodes of the reference element: */
  double xis[8]   = { -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0 };
  double etas[8]  = { -1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0 };
  double zetas[8] = { -1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0 };

  return { 0.125 * (1.0 + xis[k] * p.xi) * (1.0 + etas[k] * p.eta) * (1.0 + zetas[k] * p.zeta),
           0.125 * xis[k] * (1.0 + etas[k] * p.eta) * (1.0 + zetas[k] * p.zeta),
           0.125 * etas[k] * (1.0 + xis[k] * p.xi) * (1.0 + zetas[k] * p.zeta),
           0.125 * zetas[k] * (1.0 + xis[k] * p.xi) * (1.0 + etas[k] * p.eta) };
}

} // end of namespace q13d

Q1Element3::Q1Element3(const DMDALocalInfo &grid_info, const Quadrature &quadrature, double dx, double dy,
                       double x_min, double y_min)
    : m_grid(grid_info),
      m_Nq(quadrature.weights().size()),
      m_i(0),
      m_j(0),
      m_k(0),
      m_dx(dx),
      m_dy(dy),
      m_x_min(x_min),
      m_y_min(y_min),
      m_points(quadrature.points()),
      m_w(quadrature.weights()) {

  m_grid.da = NULL;

  m_weights.resize(m_Nq);
  m_row.resize(q13d::n_chi);
  m_col.resize(q13d::n_chi);

  const int i_offset[] = { 0, 1, 1, 0, 0, 1, 1, 0 };
  const int j_offset[] = { 0, 0, 1, 1, 0, 0, 1, 1 };
  const int k_offset[] = { 0, 0, 0, 0, 1, 1, 1, 1 };
  for (int n = 0; n < q13d::n_chi; ++n) {
    m_i_offset[n] = i_offset[n];
    m_j_offset[n] = j_offset[n];
    m_k_offset[n] = k_offset[n];
    m_z_nodal[n]  = 0.0;
  }

  m_chi.resize(m_Nq * q13d::n_chi);
  for (unsigned int q = 0; q < m_Nq; q++) {
    for (unsigned int n = 0; n < q13d::n_chi; n++) {
      m_chi[q * q13d::n_chi + n] = q13d::chi(n, m_points[q]);
    }
  }
  m_germs = m_chi;
}

void Q1Element3::mark_row_invalid(unsigned int k) {
  m_row[k].i = m_row[k].j = m_row[k].k = m_invalid_dof;
}

void Q1Element3::mark_col_invalid(unsigned int k) {
  m_col[k].i = m_col[k].j = m_col[k].k = m_invalid_dof;
}

/* Note that MatSetValuesBlockedStencil ignores negative indexes, so values in K
 * corresponding to locations marked using mark_row_invalid() and mark_col_invalid() are
 * ignored.
 */
PetscErrorCode Q1Element3::add_contribution(const double *K, Mat J) const {
  return MatSetValuesBlockedStencil(J, q13d::n_chi, m_row.data(), q13d::n_chi, m_col.data(), K, ADD_VALUES);
}

/*! Initialize the element `i,j,k`.
 *
 * @param[in] i i-index of the lower left node
 * @param[in] j j-index of the lower left node
 * @param[in] k k-index of the lower left node
 * @param[in] z z-coordinates of the nodes of this element
 */
void Q1Element3::reset(int i, int j, int k, const double *z) {
  m_i = i;
  m_j = j;
  m_k = k;

  for (unsigned int n = 0; n < q13d::n_chi; ++n) {
    m_z_nodal[n] = z[n];
  }

  // Set row and column info used to add contributions:
  for (unsigned int n = 0; n < q13d::n_chi; ++n) {
    m_col[n].i = k + m_k_offset[n]; // x -- z (STORAGE_ORDER)
    m_col[n].j = i + m_i_offset[n]; // y -- x (STORAGE_ORDER)
    m_col[n].k = j + m_j_offset[n]; // z -- y (STORAGE_ORDER)
    m_col[n].c = 0;
  }
  m_row = m_col;

  // We never sum into rows that are not owned by the local rank.
  for (unsigned int n = 0; n < q13d::n_chi; n++) {
    auto I = local_to_global(n);
    if (I.i < m_grid.xs or m_grid.xs + m_grid.xm - 1 < I.i or I.j < m_grid.ys or
        m_grid.ys + m_grid.ym - 1 < I.j) {
      mark_row_invalid(n);
    }
  }

  // compute J^{-1} and use it to compute m_germs and m_weights
  for (unsigned int q = 0; q < m_Nq; q++) {

    Vector3 dz{ 0.0, 0.0, 0.0 };
    for (unsigned int n = 0; n < q13d::n_chi; ++n) {
      auto &chi = m_chi[q * q13d::n_chi + n];
      dz.x += chi.dx * z[n];
      dz.y += chi.dy * z[n];
      dz.z += chi.dz * z[n];
    }

    // Columns of nodes are vertical, so the Jacobian is upper-triangular:
    //
    // J = [[dx/2,    0, dz.x],
    //      [   0, dy/2, dz.y],
    //      [   0,    0, dz.z]]
    const double J00 = m_dx / 2.0, J11 = m_dy / 2.0, J22 = dz.z;
    const double J_det = J00 * J11 * J22;

    assert(J_det != 0.0);

    m_weights[q] = J_det * m_w[q];

    for (unsigned int n = 0; n < q13d::n_chi; n++) {
      auto &chi = m_chi[q * q13d::n_chi + n];

      // multiply by J^{-1}
      m_germs[q * q13d::n_chi + n] = { chi.val, chi.dx / J00 - chi.dz * dz.x / (J00 * J22),
                                       chi.dy / J11 - chi.dz * dz.y / (J11 * J22), chi.dz / J22 };
    }
  }
}

Q1Element3Face::Q1Element3Face(double dx, double dy, const Quadrature &quadrature)
    : m_dx(dx),
      m_dy(dy),
      m_points(quadrature.points()),
      m_w(quadrature.weights()),
      m_Nq(quadrature.weights().size()) {

  m_chi.resize(m_Nq * q13d::n_chi);
  m_weights.resize(m_Nq);
  m_normals.resize(m_Nq);
}

void Q1Element3Face::reset(int face, const double *z) {

  for (unsigned int q = 0; q < m_Nq; q++) {
    auto pt = m_points[q];
    QuadPoint P{ 0.0, 0.0, 0.0 };

    // extend coordinates of a quadrature point on a face to the 3D reference element
    switch (face) {
    case q13d::FACE_LEFT:
      P = { -1.0, pt.xi, pt.eta };
      break;
    case q13d::FACE_RIGHT:
      P = { 1.0, pt.xi, pt.eta };
      break;
    case q13d::FACE_FRONT:
      P = { pt.xi, -1.0, pt.eta };
      break;
    case q13d::FACE_BACK:
      P = { pt.xi, 1.0, pt.eta };
      break;
    case q13d::FACE_BOTTOM:
      P = { pt.xi, pt.eta, -1.0 };
      break;
    case q13d::FACE_TOP:
      P = { pt.xi, pt.eta, 1.0 };
      break;
    }

    // Compute dz/dxi, dz/deta and dz/dzeta.
    Vector3 dz{ 0.0, 0.0, 0.0 };
    for (unsigned int n = 0; n < q13d::n_chi; ++n) {
      auto chi                  = q13d::chi(n, P);
      m_chi[q * q13d::n_chi + n] = chi.val;

      dz.x += chi.dx * z[n];
      dz.y += chi.dy * z[n];
      dz.z += chi.dz * z[n];
    }

    // Use the magnitude of the normal to a face to turn quadrature weights on [-1,1]^2
    // into weights on the face.
    m_weights[q] = m_w[q];

    // Sign (-1 or +1) used to set normals to "left" and "right" faces.
    double sign = 2 * (face % 2) - 1;

    switch (face) {
    case q13d::FACE_LEFT:
    case q13d::FACE_RIGHT:
      m_weights[q] *= 0.5 * m_dy * dz.z;
      m_normals[q] = { sign, 0.0, 0.0 };
      break;
    case q13d::FACE_FRONT:
    case q13d::FACE_BACK:
      m_weights[q] *= 0.5 * m_dx * dz.z;
      m_normals[q] = { 0.0, sign, 0.0 };
      break;
    case q13d::FACE_BOTTOM:
    case q13d::FACE_TOP: {
      double a = 0.5 * m_dy * dz.x, b = 0.5 * m_dx * dz.y, c = 0.25 * m_dx * m_dy,
             M = std::sqrt(a * a + b * b + c * c);
      m_weights[q] *= M;

      M *= sign;
      m_normals[q] = { -a / M, -b / M, c / M };
    } break;
    }
  } // end of the loop over quadrature points
}

} // end of namespace fem
