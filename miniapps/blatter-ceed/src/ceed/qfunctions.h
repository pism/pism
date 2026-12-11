/* Copyright (C) 2026 PISM Authors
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

/* QFunctions are C99 (they use variable-length array types to reshape their arguments),
 * so they are compiled as C (qfunctions.c) and made available to the C++ driver through
 * this table: a function pointer and the "file:name" string libCEED uses to find the
 * source code for just-in-time compilation on GPUs.
 */

#ifndef BLATTER_CEED_QFUNCTIONS_H
#define BLATTER_CEED_QFUNCTIONS_H

#include <ceed.h>

#include "qfunctions/common.h"

/* sizes of quadrature data (see qfunctions/setup.h) */
#ifndef BLATTER_QDATA_VOLUME_SIZE
#define BLATTER_QDATA_VOLUME_SIZE 11
#define BLATTER_QDATA_FACE_SIZE 4
#define BLATTER_QDATA_BASAL_SIZE 3
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  CeedQFunctionUser function;
  const char       *source;
} BlatterQFunction;

extern const BlatterQFunction blatter_qf_setup_volume, blatter_qf_setup_face, blatter_qf_setup_basal, blatter_qf_coordinates,
    blatter_qf_residual, blatter_qf_jacobian, blatter_qf_basal_residual, blatter_qf_basal_jacobian, blatter_qf_driving_stress,
    blatter_qf_ocean_pressure, blatter_qf_load;

#ifdef __cplusplus
}
#endif

#endif /* BLATTER_CEED_QFUNCTIONS_H */
