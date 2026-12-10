"""Calls pyMLINC.core.run with the fields of a geosgcm_prog file, as driver.F90 does."""

import numpy as np
import xarray as xr

from pyMLINC.core import run

IM, JM, LM = 360, 181, 181
PATH = "/discover/nobackup/jli30/data/geos_prog/REPLAY_M2-100KM-L181-AMIP-GFDL.geosgcm_prog.20021230_1500z.nc4"


def read_inputs(path):
    names = ["U", "V", "T", "QV", "QL", "QI", "QR", "QS", "QG", "PS"]
    with xr.open_dataset(path) as ds:
        # The file is (lev, lat, lon); the transpose is the (lon, lat, lev) Fortran-order view run expects
        return [ds[name].to_numpy().squeeze().astype(np.float32).transpose() for name in names]


def main():
    u, v, t, qv, ql, qi, qr, qs, qg, ps = read_inputs(PATH)
    dtdt = np.zeros((IM, JM, LM), dtype=np.float32, order="F")

    run(u=u, v=v, t=t, qv=qv, ql=ql, qi=qi, qr=qr, qs=qs, qg=qg, ps=ps, dtdt=dtdt)

    print("[pyMLINC] driver - dtdt (sum, min, max):", np.sum(dtdt), np.min(dtdt), np.max(dtdt))


if __name__ == "__main__":
    main()
