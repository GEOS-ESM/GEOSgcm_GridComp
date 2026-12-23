from dataclasses import dataclass

from ndsl import Local, NDSLRuntime, QuantityFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM, K_INTERFACE_DIM
from ndsl.dsl.typing import Int


@dataclass
class SHOCMFLocals:
    zi: Local
    zl: Local
    tkh: Local
    prsl: Local
    u: Local
    v: Local
    omega: Local
    tabs: Local
    qwv: Local
    qcl: Local
    qci: Local
    cld_sgs: Local
    tke: Local
    wthv_sec: Local
    wthv_mf: Local
    qv: Local
    thv: Local
    qpl: Local
    qpi: Local
    total_water: Local
    prespot: Local
    hl: Local
    adzi: Local
    adzl: Local
    def2: Local
    ri: Local
    prnum: Local
    tkesbdiss: Local
    tkesbshear: Local
    tkesbbuoy: Local
    brunt2: Local
    smixt: Local
    smixt1: Local
    smixt2: Local
    smixt3: Local
    brunt: Local
    tscale1: Local
    brunt_edge: Local
    isotropy: Local
    bet: Local
    dtqw: Local
    dtqi: Local
    gamaz: Local
    zl0: Local
    ql: Local
    qi: Local
    qa: Local
    z: Local
    plo: Local

    @classmethod
    def make(cls, runtime: NDSLRuntime, quantity_factory: QuantityFactory):
        # K_INTERFACE Fields
        zi = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_INTERFACE_DIM])
        adzi = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_INTERFACE_DIM])
        ri = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_INTERFACE_DIM])
        prnum = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_INTERFACE_DIM])
        brunt_edge = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_INTERFACE_DIM])
        zl0 = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_INTERFACE_DIM])

        # FloatFields
        zl = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        tkh = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        prsl = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        u = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        v = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        omega = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        tabs = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        qwv = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        qcl = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        qci = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        cld_sgs = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        tke = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        wthv_sec = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        wthv_mf = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        qv = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        thv = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        qpl = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        qpi = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        total_water = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        prespot = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        hl = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        adzl = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        def2 = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        tkesbdiss = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        tkesbshear = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        tkesbbuoy = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        brunt2 = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        smixt = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        smixt1 = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        smixt2 = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        smixt3 = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        brunt = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        tscale1 = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        bet = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        dtqw = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        dtqi = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        gamaz = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        isotropy = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        ql = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        qi = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        qa = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        z = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])
        plo = runtime.make_local(quantity_factory, [I_DIM, J_DIM, K_DIM])

        return cls(
            zi=zi,
            zl=zl,
            tkh=tkh,
            prsl=prsl,
            u=u,
            v=v,
            tabs=tabs,
            qwv=qwv,
            qcl=qcl,
            qci=qci,
            cld_sgs=cld_sgs,
            tke=tke,
            wthv_sec=wthv_sec,
            wthv_mf=wthv_mf,
            qv=qv,
            thv=thv,
            qpl=qpl,
            qpi=qpi,
            total_water=total_water,
            prespot=prespot,
            hl=hl,
            adzi=adzi,
            adzl=adzl,
            def2=def2,
            ri=ri,
            prnum=prnum,
            tkesbdiss=tkesbdiss,
            tkesbshear=tkesbshear,
            tkesbbuoy=tkesbbuoy,
            brunt2=brunt2,
            smixt=smixt,
            smixt1=smixt1,
            smixt2=smixt2,
            smixt3=smixt3,
            brunt=brunt,
            tscale1=tscale1,
            brunt_edge=brunt_edge,
            isotropy=isotropy,
            bet=bet,
            dtqw=dtqw,
            dtqi=dtqi,
            omega=omega,
            gamaz=gamaz,
            zl0=zl0,
            ql=ql,
            qi=qi,
            qa=qa,
            z=z,
            plo=plo,
        )


@dataclass
class EDMFLocals:
    upw: Local
    upthl: Local
    upthv: Local
    upqt: Local
    upa: Local
    upu: Local
    upv: Local
    upqi: Local
    upql: Local
    ent: Local
    enti: Local
    entf: Local
    qr: Local
    qs: Local
    z: Local
    entx: Local
    pblh: Local
    tmp_solver: Local
    wqt: Local
    wthl: Local
    wthv: Local
    nup2: Local
    l0: Local
    pmid: Local
    ztop: Local
    the_seed: Local
    zlo: Local
    u: Local
    v: Local
    thl: Local
    thv: Local
    qv: Local
    ql: Local
    qi: Local
    qt: Local
    dp: Local
    ui: Local
    vi: Local
    thli: Local
    qvi: Local
    qli: Local
    qii: Local
    qti: Local
    rhoe: Local
    zw: Local
    p: Local
    wmin: Local
    wmax: Local
    exfh: Local
    exf: Local
    sigmaqt: Local
    sigmath: Local
    sigmaw: Local
    tmp2: Local
    wcfac: Local

    @classmethod
    def make(cls, runtime: NDSLRuntime, quantity_factory: QuantityFactory):
        interface_property_dims = [
            I_DIM,
            J_DIM,
            K_INTERFACE_DIM,
            "number_of_properties",
        ]
        level_property_dims = [
            I_DIM,
            J_DIM,
            K_DIM,
            "number_of_properties",
        ]
        interface_dims = [I_DIM, J_DIM, K_INTERFACE_DIM]
        level_dims = [I_DIM, J_DIM, K_DIM]
        column_dims = [I_DIM, J_DIM]

        return cls(
            upw=runtime.make_local(quantity_factory, interface_property_dims),
            upthl=runtime.make_local(quantity_factory, interface_property_dims),
            upthv=runtime.make_local(quantity_factory, interface_property_dims),
            upqt=runtime.make_local(quantity_factory, interface_property_dims),
            upa=runtime.make_local(quantity_factory, interface_property_dims),
            upu=runtime.make_local(quantity_factory, interface_property_dims),
            upv=runtime.make_local(quantity_factory, interface_property_dims),
            upqi=runtime.make_local(quantity_factory, interface_property_dims),
            upql=runtime.make_local(quantity_factory, interface_property_dims),
            ent=runtime.make_local(quantity_factory, level_property_dims),
            enti=runtime.make_local(
                quantity_factory,
                level_property_dims,
                dtype=Int,
            ),
            entf=runtime.make_local(quantity_factory, level_property_dims),
            qr=runtime.make_local(quantity_factory, level_dims),
            qs=runtime.make_local(quantity_factory, level_dims),
            z=runtime.make_local(quantity_factory, level_dims),
            entx=runtime.make_local(quantity_factory, level_dims),
            pblh=runtime.make_local(quantity_factory, column_dims),
            tmp_solver=runtime.make_local(quantity_factory, column_dims),
            wqt=runtime.make_local(quantity_factory, column_dims),
            wthl=runtime.make_local(quantity_factory, column_dims),
            wthv=runtime.make_local(quantity_factory, column_dims),
            nup2=runtime.make_local(quantity_factory, column_dims, dtype=Int),
            l0=runtime.make_local(quantity_factory, column_dims),
            pmid=runtime.make_local(quantity_factory, level_dims),
            ztop=runtime.make_local(quantity_factory, column_dims),
            the_seed=runtime.make_local(
                quantity_factory,
                [I_DIM, J_DIM, "the_seed_size"],
                dtype=Int,
            ),
            zlo=runtime.make_local(quantity_factory, level_dims),
            u=runtime.make_local(quantity_factory, level_dims),
            v=runtime.make_local(quantity_factory, level_dims),
            thl=runtime.make_local(quantity_factory, level_dims),
            thv=runtime.make_local(quantity_factory, level_dims),
            qv=runtime.make_local(quantity_factory, level_dims),
            ql=runtime.make_local(quantity_factory, level_dims),
            qi=runtime.make_local(quantity_factory, level_dims),
            qt=runtime.make_local(quantity_factory, level_dims),
            dp=runtime.make_local(quantity_factory, level_dims),
            ui=runtime.make_local(quantity_factory, interface_dims),
            vi=runtime.make_local(quantity_factory, interface_dims),
            thli=runtime.make_local(quantity_factory, interface_dims),
            qvi=runtime.make_local(quantity_factory, interface_dims),
            qli=runtime.make_local(quantity_factory, interface_dims),
            qii=runtime.make_local(quantity_factory, interface_dims),
            qti=runtime.make_local(quantity_factory, interface_dims),
            rhoe=runtime.make_local(quantity_factory, interface_dims),
            zw=runtime.make_local(quantity_factory, interface_dims),
            p=runtime.make_local(quantity_factory, interface_dims),
            wmin=runtime.make_local(quantity_factory, column_dims),
            wmax=runtime.make_local(quantity_factory, column_dims),
            exfh=runtime.make_local(quantity_factory, interface_dims),
            exf=runtime.make_local(quantity_factory, level_dims),
            sigmaqt=runtime.make_local(quantity_factory, column_dims),
            sigmath=runtime.make_local(quantity_factory, column_dims),
            sigmaw=runtime.make_local(quantity_factory, column_dims),
            tmp2=runtime.make_local(quantity_factory, column_dims),
            wcfac=runtime.make_local(quantity_factory, level_dims),
        )
