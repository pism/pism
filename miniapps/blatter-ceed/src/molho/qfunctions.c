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

/* QFunctions of the MOLHO stress balance, compiled as C (see ceed/qfunctions.h). */

#include "qfunctions/molho.h"

#include "qfunctions.h"

const BlatterQFunction molho_qf_setup          = {MolhoSetup, MolhoSetup_loc};
const BlatterQFunction molho_qf_coordinates    = {MolhoCoordinates, MolhoCoordinates_loc};
const BlatterQFunction molho_qf_residual       = {MolhoResidual, MolhoResidual_loc};
const BlatterQFunction molho_qf_jacobian       = {MolhoJacobian, MolhoJacobian_loc};
const BlatterQFunction molho_qf_driving_stress = {MolhoDrivingStress, MolhoDrivingStress_loc};
const BlatterQFunction molho_qf_rock_clip      = {MolhoRockClip, MolhoRockClip_loc};
const BlatterQFunction molho_qf_source         = {MolhoSource, MolhoSource_loc};
const BlatterQFunction molho_qf_invert_blocks  = {MolhoInvertBlocks, MolhoInvertBlocks_loc};
const BlatterQFunction molho_qf_apply_blocks   = {MolhoApplyBlocks, MolhoApplyBlocks_loc};
