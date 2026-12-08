import numpy
import typing

from MAPL_PythonCall import arg, mapl_function
from pyMLINC.cuda_profiler import TimedCUDAProfiler
from geos_state_bias.processor import Processor


_F32_3D_IN = arg("f32", ("x", "y", "z"), intent="in")


@mapl_function(
    u=_F32_3D_IN,
    v=_F32_3D_IN,
    t=_F32_3D_IN,
    qv=_F32_3D_IN,
    ql=_F32_3D_IN,
    qi=_F32_3D_IN,
    qr=_F32_3D_IN,
    qs=_F32_3D_IN,
    qg=_F32_3D_IN,
    ps=arg("f32", ("x", "y"), intent="in"),
    dtdt=arg("f32", ("x", "y", "z"), intent="out"),
)
def run(u, v, t, qv, ql, qi, qr, qs, qg, ps, dtdt):
    # Fortran (x, y, z) arrays arrive as numpy (x, y, z) views; Processor expects (z, y, x)
    u = u.transpose()
    v = v.transpose()
    t = t.transpose()
    qv = qv.transpose()
    ql = ql.transpose()
    qi = qi.transpose()
    qr = qr.transpose()
    qs = qs.transpose()
    qg = qg.transpose()
    ps = ps.transpose()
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


    # Order of variables as defined in processor::__init__
    # U, V, T, QV, QI, QL, QG, QR, QS, PS
    arrays = [u, v, t, qv, qi, ql, qg, qr, qs, ps]
    ckpt_root_path = "/discover/nobackup/jli30/geos_state/SmaAt-UNet/geos_state_bias/checkpoints/batch_2"

    # Here goes math and dragons
    timings: typing.Dict[str, typing.List[float]] = {}
    with TimedCUDAProfiler("pyMLINC bogus math", timings):
        processor = Processor(ckpt_root_path, *arrays)
        dtdt_pred = processor.predict()

    print(f"[pyMLINC] Python - dtdt:", numpy.sum(dtdt_pred), numpy.min(dtdt_pred), numpy.max(dtdt_pred))

    dtdt[...] = dtdt_pred.transpose()
