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

#include "qfunctions/blatter.h"
#include "qfunctions/loads.h"
#include "qfunctions/setup.h"

#include "qfunctions.h"

const BlatterQFunction blatter_qf_setup_volume   = {SetupVolume, SetupVolume_loc};
const BlatterQFunction blatter_qf_setup_face     = {SetupFace, SetupFace_loc};
const BlatterQFunction blatter_qf_setup_basal    = {SetupBasal, SetupBasal_loc};
const BlatterQFunction blatter_qf_coordinates    = {Coordinates, Coordinates_loc};
const BlatterQFunction blatter_qf_residual       = {Residual, Residual_loc};
const BlatterQFunction blatter_qf_jacobian       = {Jacobian, Jacobian_loc};
const BlatterQFunction blatter_qf_basal_residual = {BasalResidual, BasalResidual_loc};
const BlatterQFunction blatter_qf_basal_jacobian = {BasalJacobian, BasalJacobian_loc};
const BlatterQFunction blatter_qf_driving_stress = {DrivingStress, DrivingStress_loc};
const BlatterQFunction blatter_qf_ocean_pressure = {OceanPressure, OceanPressure_loc};
const BlatterQFunction blatter_qf_load           = {Load, Load_loc};
