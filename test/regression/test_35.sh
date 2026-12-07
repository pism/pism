#!/bin/bash

echo "Test # 35: appending to scalar time series when re-starting."
PISM_PATH=$1
MPIEXEC=$2

files="in-35.nc o0-35.nc o1-35.nc o2-35.nc o3-35.nc ref-35.nc ts-35.nc ts_abs-35.nc ref_abs-35.nc"

rm -f $files

set -e -x

# generate an interesting file
$PISM_PATH/pism -eisII A -Mx 16 -My 16 -Mz 11 -y 100 -o in-35.nc

OPTS="-max_dt 1 -o_size small"

for times in 10 0:10:60; do
  if [ $times == 10 ]; then ts=ts-35.nc; ref=ref-35.nc; else ts=ts_abs-35.nc; ref=ref_abs-35.nc; fi

  # one run
  $PISM_PATH/pism -i in-35.nc $OPTS -ys 0 -ye 60 -scalar_times $times -scalar_file $ref -o o0-35.nc

  # three runs re-started at times that are not reporting times, appending to one file
  $PISM_PATH/pism -i in-35.nc $OPTS -ys 0 -ye 15 -scalar_times $times -scalar_file $ts -o o1-35.nc
  $PISM_PATH/pism -i o1-35.nc $OPTS -ye 37 -scalar_times $times -scalar_file $ts -scalar_append -o o2-35.nc
  $PISM_PATH/pism -i o2-35.nc $OPTS -ye 60 -scalar_times $times -scalar_file $ts -scalar_append -o o3-35.nc
done

set +x

/usr/bin/env python3 <<EOF
from sys import exit
import numpy as np
from netCDF4 import Dataset

status = 0
for ts, ref in [("ts-35.nc", "ref-35.nc"), ("ts_abs-35.nc", "ref_abs-35.nc")]:
    f, r = Dataset(ts), Dataset(ref)
    t, bounds = f.variables["time"][:], f.variables["time_bounds"][:]
    print(ts, "times (years):", t / (365 * 86400))

    # times have to increase and match upper time bounds
    if not (np.all(np.diff(t) > 0) and np.all(t == bounds[:, 1]) and
            np.all(bounds[:, 0] < bounds[:, 1])):
        print("FAIL: invalid times or time bounds in", ts)
        status = 1

    # values in reporting intervals present in both files have to match
    ref_bounds = [tuple(b) for b in r.variables["time_bounds"][:]]
    names = [v for v in f.variables if f.variables[v].dimensions == ("time",) and v != "time"]
    for i, b in enumerate(bounds):
        if tuple(b) not in ref_bounds:
            continue
        j = ref_bounds.index(tuple(b))
        for v in names:
            if f.variables[v][i] != r.variables[v][j]:
                print("FAIL: %s differs at time %s" % (v, t[i]))
                status = 1
exit(status)
EOF

if [ $? != 0 ];
then
    exit 1
fi

rm -f $files; exit 0
