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

/* Helpers shared by the native residual and Jacobian code (static methods of the Blatter
 * class in PISM) and by the libCEED setup code, which has to select the same elements and
 * faces.
 */

#ifndef BLATTER_NATIVE_INTERNAL_HH
#define BLATTER_NATIVE_INTERNAL_HH

#include "blatter.hh"
#include "native/element.hh"

namespace native {

const int Nk = fem::q13d::n_chi;

//! maximum number of quadrature points
const int Nq_max = 100;

//! temporary storage
struct Work {
  double   s[9][Nq_max];
  Vector2d v[4][Nq_max];
};

/*!
 * Return true if an element described by `node_type` is exterior (ice-free), false
 * otherwise.
 *
 * An element is exterior if one or more of its nodes are "exterior".
 */
inline bool exterior_element(const int *node_type) {
  // number of nodes per map-plane cell
  int N = 4;
  for (int n = 0; n < N; ++n) {
    if (node_type[n] == NODE_EXTERIOR) {
      return true;
    }
  }
  return false;
}

/*!
 * Return true if the current map-plane cell contains the grounding line, false otherwise.
 *
 * This is used to determine whether to use more quadrature points to estimate integrals
 * over the bottom face of the basal element.
 *
 * The code takes advantage of the ordering of element nodes: lower 4 first, then upper 4.
 * This means that we can loop over the first 4 nodes and ignore the other 4.
 */
inline bool grounding_line(const double *F) {

  // number of nodes per map-plane cell
  int  N        = 4;
  bool grounded = false, floating = false;
  for (int n = 0; n < N; ++n) {
    if (F[n] <= 0.0) {
      grounded = true;
    } else {
      floating = true;
    }
  }

  return grounded and floating;
}

/*!
 * Return true if the current face is partially submerged.
 */
inline bool partially_submerged_face(int face, const double *z, const double *sea_level) {
  const auto *nodes = fem::q13d::incident_nodes[face];

  // number of nodes per face
  int  N     = 4;
  bool above = false, below = false;
  for (int n = 0; n < N; ++n) {
    auto k = nodes[n];
    if (z[k] > sea_level[k]) {
      above = true;
    } else {
      below = true;
    }
  }

  return above and below;
}

/*!
 * Get values of 2D parameters at element nodes.
 *
 * This is where problem-specific geometry enters in PISM (ISMIP-HOM overrides this
 * method); here the Parameters array is already adjusted (see blatter_init_parameters()).
 */
inline void nodal_parameter_values(const fem::Q1Element3 &element, Parameters **P, int i, int j, int *node_type,
                                   double *bottom_elevation, double *ice_thickness, double *surface_elevation,
                                   double *sea_level) {

  for (int n = 0; n < Nk; ++n) {
    auto I = element.local_to_global(i, j, 0, n);

    auto p = P[I.j][I.i];

    node_type[n]        = static_cast<int>(p.node_type);
    bottom_elevation[n] = p.bed;
    ice_thickness[n]    = p.thickness;

    if (surface_elevation != nullptr) {
      surface_elevation[n] = p.bed + p.thickness;
    }

    if (sea_level != nullptr) {
      sea_level[n] = p.sea_level;
    }
  }
}

} // end of namespace native

#endif /* BLATTER_NATIVE_INTERNAL_HH */
