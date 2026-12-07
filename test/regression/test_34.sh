#!/bin/bash

echo "Test # 34: pism exact restartability (SIA only) with an experiment ID."
PISM_PATH=$1
MPIEXEC=$2

files="foo-34.nc bar-34.nc baz-34.nc joe-34.nc"
# output.experiment_id is not supported in NetCDF-3 files
OPTS="-max_dt 1 -o_size small -energy enthalpy -exp_id test34 -o_format netcdf4_serial"

set -e -x

# generate an interesting file
$PISM_PATH/pism -eisII A -energy enthalpy -Mx 6 -My 6 -Mz 5 -y 5000 -max_dt 500.0 \
  -exp_id test34 -o_format netcdf4_serial -o baz-34.nc

# run for ten years, fixed time step
$PISM_PATH/pism -i baz-34.nc $OPTS -ys 0 -y 10 -o foo-34.nc

# chain two five year runs, fixed time step
$PISM_PATH/pism -i baz-34.nc $OPTS -ys 0 -y 5 -o joe-34.nc
$PISM_PATH/pism -i joe-34.nc $OPTS -y 5 -o bar-34.nc

set +e

# Compare output files at year 10:
$PISM_PATH/pism_nccmp -v basal_melt_rate_grounded,enthalpy,thk,topg,tillwat foo-34.nc bar-34.nc
if [ $? != 0 ];
then
    exit 1
fi

rm -f $files; exit 0
