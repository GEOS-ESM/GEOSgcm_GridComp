import numpy
import typing

from MAPL_PythonCall import arg, mapl_function

from pyMLINC.cuda_profiler import TimedCUDAProfiler
from geos_state_bias.processor import Processor


# Called from GEOS_mkiauGridComp (compute_ml_inc) through MAPL_PythonCall, on
# the root rank only. Arrays arrive as Fortran-ordered numpy views of shape
# (x, y, z) (ps: (x, y)) that share memory with Fortran; dtdt is written in
# place.
_IN3D = arg("f32", ("x", "y", "z"))


@mapl_function(
    u=_IN3D,
    v=_IN3D,
    t=_IN3D,
    qv=_IN3D,
    ql=_IN3D,
    qi=_IN3D,
    qr=_IN3D,
    qs=_IN3D,
    qg=_IN3D,
    ps=arg("f32", ("x", "y")),
    dtdt=arg("f32", ("x", "y", "z"), intent="out"),
)
def pyMLINC_run(u, v, t, qv, ql, qi, qr, qs, qg, ps, dtdt):
    # Processor expects (lev, lat, lon), and (lat, lon) for ps
    u, v, t = u.T, v.T, t.T
    qv, ql, qi, qr, qs, qg = qv.T, ql.T, qi.T, qr.T, qs.T, qg.T
    ps = ps.T
    print("[pyMLINC] Python - u:", u.shape)
    print("[pyMLINC] Python - u:", numpy.sum(u), numpy.min(u), numpy.max(u))
    print("[pyMLINC] Python - v:", numpy.sum(v), numpy.min(v), numpy.max(v))
    print("[pyMLINC] Python - t:", numpy.sum(t), numpy.min(t), numpy.max(t))
    print("[pyMLINC] Python - qv:", numpy.sum(qv), numpy.min(qv), numpy.max(qv))
    print("[pyMLINC] Python - ql:", numpy.sum(ql), numpy.min(ql), numpy.max(ql))
    print("[pyMLINC] Python - qi:", numpy.sum(qi), numpy.min(qi), numpy.max(qi))
    print("[pyMLINC] Python - qr:", numpy.sum(qr), numpy.min(qr), numpy.max(qr))
    print("[pyMLINC] Python - qs:", numpy.sum(qs), numpy.min(qs), numpy.max(qs))
    print("[pyMLINC] Python - qg:", numpy.sum(qg), numpy.min(qg), numpy.max(qg))
    print("[pyMLINC] Python - ps:", numpy.sum(ps), numpy.min(ps), numpy.max(ps))
    print("[pyMLINC] Python - flushing buffer.", flush=True)

    # Order of vvariables as defined in processor::__init__
    # U, V, T, QV, QI, QL, QG, QR, QS, PS
    arrays = [u, v, t, qv, qi, ql, qg, qr, qs, ps]
    ckpt_root_path = "/discover/nobackup/jli30/geos_state/SmaAt-UNet/geos_state_bias/checkpoints/batch_2"

    # Here goes math and dragons
    timings: typing.Dict[str, typing.List[float]] = {}
    with TimedCUDAProfiler("pyMLINC bogus math", timings):
        processor = Processor(ckpt_root_path, *arrays)
        result = processor.predict()

    print(f"[pyMLINC] run - dtdt:", numpy.sum(result), numpy.min(result), numpy.max(result))
    print(f"[pyMLINC] run - timers: {timings}", flush=True)

    # Output goes back to fortran
    dtdt[...] = numpy.asarray(result).T
