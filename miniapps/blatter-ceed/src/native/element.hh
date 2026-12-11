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

/* Q1 hexahedral elements and their faces: the parts of pism/util/fem/{FEM,Element,
 * Quadrature}.{hh,cc} used by the Blatter solver, with PISM dependencies removed.
 */

#ifndef BLATTER_NATIVE_ELEMENT_HH
#define BLATTER_NATIVE_ELEMENT_HH

#include <cassert>
#include <vector>

#include <petscdmda.h>
#include <petscmat.h>

namespace fem {

struct Vector3 {
  double x, y, z;
};

//! Struct for gathering the value and derivative of a function at a point.
struct Germ {
  double val, dx, dy, dz;
};

struct QuadPoint {
  double xi, eta, zeta;
};

//! Numerical integration of bounded functions on the square [-1,1]*[-1,1] or the cube [-1,1]^3.
class Quadrature {
public:
  const std::vector<QuadPoint> &points() const {
    return m_points;
  }
  const std::vector<double> &weights() const {
    return m_weights;
  }

protected:
  std::vector<QuadPoint> m_points;
  std::vector<double>    m_weights;
};

//! The 4-point Gaussian quadrature on the square [-1,1]*[-1,1]
class Q1Quadrature4 : public Quadrature {
public:
  Q1Quadrature4();
};

//! The N*N-point midpoint quadrature on the square [-1,1]*[-1,1] (used for discontinuous integrands)
class Q1QuadratureN : public Quadrature {
public:
  Q1QuadratureN(unsigned int N);
};

//! The 8-point Gaussian quadrature on the cube [-1,1]^3
class Q13DQuadrature8 : public Quadrature {
public:
  Q13DQuadrature8();
};

//! Q1 element information: 3D hexahedron
namespace q13d {

const int n_chi   = 8;
const int n_faces = 6;

Germ chi(unsigned int k, const QuadPoint &p);

//! Nodes incident to a side. The order of faces is used in Q1Element3Face::reset()
const unsigned int incident_nodes[n_faces][4] = { { 3, 0, 4, 7 }, { 1, 2, 6, 5 }, { 0, 1, 5, 4 },
                                                  { 2, 3, 7, 6 }, { 0, 1, 2, 3 }, { 4, 5, 6, 7 } };

enum ElementFace { FACE_LEFT = 0, FACE_RIGHT = 1, FACE_FRONT = 2, FACE_BACK = 3, FACE_BOTTOM = 4, FACE_TOP = 5 };

} // end of namespace q13d

//! 3D Q1 element on a grid with uniform horizontal spacing and columns of nodes
class Q1Element3 {
public:
  Q1Element3(const DMDALocalInfo &grid, const Quadrature &quadrature, double dx, double dy, double x_min,
             double y_min);

  int n_chi() const {
    return q13d::n_chi;
  }

  unsigned int n_pts() const {
    return m_Nq;
  }

  const Germ &chi(unsigned int q, unsigned int k) const {
    assert(q < m_Nq);
    return m_germs[q * q13d::n_chi + k];
  }

  double weight(unsigned int q) const {
    assert(q < m_Nq);
    return m_weights[q];
  }

  //! Given nodal values, compute the values at quadrature points.
  template <typename T>
  void evaluate(const T *x, T *result) const {
    for (unsigned int q = 0; q < m_Nq; q++) {
      result[q] = 0.0;
      for (unsigned int k = 0; k < q13d::n_chi; k++) {
        result[q] += m_germs[q * q13d::n_chi + k].val * x[k];
      }
    }
  }

  //! Given nodal values, compute the values and partial derivatives at the quadrature points.
  template <typename T>
  void evaluate(const T *x, T *vals, T *dx, T *dy, T *dz) const {
    for (unsigned int q = 0; q < m_Nq; q++) {
      vals[q] = 0.0;
      dx[q]   = 0.0;
      dy[q]   = 0.0;
      dz[q]   = 0.0;
      for (unsigned int k = 0; k < q13d::n_chi; k++) {
        const Germ &psi = m_germs[q * q13d::n_chi + k];
        vals[q] += psi.val * x[k];
        dx[q] += psi.dx * x[k];
        dy[q] += psi.dy * x[k];
        dz[q] += psi.dz * x[k];
      }
    }
  }

  struct GlobalIndex {
    int i, j, k;
  };

  GlobalIndex local_to_global(int i, int j, int k, unsigned int n) const {
    return { i + m_i_offset[n], j + m_j_offset[n], k + m_k_offset[n] };
  }

  GlobalIndex local_to_global(unsigned int n) const {
    return { m_i + m_i_offset[n], m_j + m_j_offset[n], m_k + m_k_offset[n] };
  }

  //! Extract nodal values for the element set up using reset()
  template <typename T>
  void nodal_values(T const *const *const *x_global, T *result) const {
    for (unsigned int n = 0; n < q13d::n_chi; ++n) {
      auto I    = local_to_global(n);
      result[n] = x_global[I.j][I.i][I.k]; // note the STORAGE_ORDER
    }
  }

  //! Add the element contribution to the global residual
  template <typename T>
  void add_contribution(const T *local, T ***y_global) const {
    for (unsigned int n = 0; n < q13d::n_chi; n++) {
      if (m_row[n].i == m_invalid_dof) {
        continue;
      }
      auto I = local_to_global(n);
      y_global[I.j][I.i][I.k] += local[n]; // note the STORAGE_ORDER
    }
  }

  //! Add the element contribution (a row-major (2*8)x(2*8) array) to the global Jacobian
  PetscErrorCode add_contribution(const double *K, Mat J) const;

  void mark_row_invalid(unsigned int k);
  void mark_col_invalid(unsigned int k);

  void reset(int i, int j, int k, const double *z);

  double x(int n) const {
    return m_x_min + m_dx * (m_i + m_i_offset[n]);
  }
  double y(int n) const {
    return m_y_min + m_dy * (m_j + m_j_offset[n]);
  }
  double z(int n) const {
    return m_z_nodal[n];
  }

private:
  DMDALocalInfo m_grid;
  unsigned int  m_Nq;
  int           m_i, m_j, m_k;
  int           m_i_offset[q13d::n_chi], m_j_offset[q13d::n_chi], m_k_offset[q13d::n_chi];
  double        m_dx, m_dy, m_x_min, m_y_min;
  double        m_z_nodal[q13d::n_chi];

  //! values of shape functions and their derivatives with respect to xi, eta, zeta
  std::vector<Germ> m_chi;
  //! values of shape functions and their derivatives with respect to x, y, z
  std::vector<Germ>       m_germs;
  std::vector<QuadPoint>  m_points;
  std::vector<double>     m_w, m_weights;
  std::vector<MatStencil> m_row, m_col;

  static const int m_invalid_dof = -1073741824;
};

//! A face of a Q1 hexahedron
class Q1Element3Face {
public:
  Q1Element3Face(double dx, double dy, const Quadrature &quadrature);

  unsigned int n_pts() const {
    return m_Nq;
  }
  double weight(unsigned int q) const {
    assert(q < m_Nq);
    return m_weights[q];
  }

  const double &chi(unsigned int q, unsigned int k) const {
    assert(q < m_Nq);
    return m_chi[q * q13d::n_chi + k];
  }

  //! outward-pointing unit normal
  const Vector3 &normal(unsigned int q) const {
    return m_normals[q];
  }

  void reset(int face, const double *z);

  //! Given nodal values (all 8 nodes of the element), compute values at quadrature points
  template <typename T>
  void evaluate(const T *x, T *result) const {
    for (unsigned int q = 0; q < m_Nq; q++) {
      result[q] = 0.0;
      for (unsigned int k = 0; k < q13d::n_chi; k++) {
        result[q] += m_chi[q * q13d::n_chi + k] * x[k];
      }
    }
  }

private:
  double                 m_dx, m_dy;
  std::vector<double>    m_chi;
  std::vector<QuadPoint> m_points;
  std::vector<Vector3>   m_normals;
  std::vector<double>    m_w, m_weights;
  unsigned int           m_Nq;
};

} // end of namespace fem

#endif /* BLATTER_NATIVE_ELEMENT_HH */
