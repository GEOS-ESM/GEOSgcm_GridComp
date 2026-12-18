from ndsl import NDSLRuntime, Quantity, QuantityFactory, StencilFactory
from ndsl.constants import I_DIM, J_DIM, K_DIM
from ndsl.dsl.gt4py import FORWARD, computation, interval
from ndsl.dsl.typing import Float, FloatField, FloatFieldIJ, Int

from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.config import GFDLMPV3CloudMPConfig, GFDLMPV3NamelistConfig
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.mp_full.ice_cloud import IceCloud
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.mp_full.mp_full_locals import MPFullLocals
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.mp_full.sedimentation import Sedimentation
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.mp_full.subgrid_processes import SubgridProcesses
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.mp_full.warm_rain import WarmRain
from pyMoist.microphysics.gfdl_1m.gfdl_mp_v3.saturation_tables import GFDLMPV3Tables


def update_precip_fluxes(
    surface_precip_ice: FloatFieldIJ,
    surface_precip_liquid: FloatFieldIJ,
    surface_precip_graupel: FloatFieldIJ,
    surface_precip_rain: FloatFieldIJ,
    surface_precip_snow: FloatFieldIJ,
    internal_surface_precip_ice: FloatFieldIJ,
    internal_surface_precip_liquid: FloatFieldIJ,
    internal_surface_precip_graupel: FloatFieldIJ,
    internal_surface_precip_rain: FloatFieldIJ,
    internal_surface_precip_snow: FloatFieldIJ,
    internal_precip_ice: FloatField,
    internal_precip_liquid: FloatField,
    internal_precip_graupel: FloatField,
    internal_precip_rain: FloatField,
    internal_precip_snow: FloatField,
    # the following are k-interface fields
    non_anvil_large_scale_ice_precip_flux: FloatField,
    non_anvil_large_scale_liquid_precip_flux: FloatField,
    non_anvil_large_scale_graupel_precip_flux: FloatField,
    non_anvil_large_scale_rain_precip_flux: FloatField,
    non_anvil_large_scale_snow_precip_flux: FloatField,
):
    """Accumulate surface precipitation and map precipitation into interface fluxes.

    Args:
        surface_precip_ice (FloatFieldIJ)
        surface_precip_liquid (FloatFieldIJ)
        surface_precip_graupel (FloatFieldIJ)
        surface_precip_rain (FloatFieldIJ)
        surface_precip_snow (FloatFieldIJ)
        internal_surface_precip_ice (FloatFieldIJ)
        internal_surface_precip_liquid (FloatFieldIJ)
        internal_surface_precip_graupel (FloatFieldIJ)
        internal_surface_precip_rain (FloatFieldIJ)
        internal_surface_precip_snow (FloatFieldIJ)
        internal_precip_ice (FloatField)
        internal_precip_liquid (FloatField)
        internal_precip_graupel (FloatField)
        internal_precip_rain (FloatField)
        internal_precip_snow (FloatField)
        non_anvil_large_scale_ice_precip_flux (FloatField)
        non_anvil_large_scale_liquid_precip_flux (FloatField)
        non_anvil_large_scale_graupel_precip_flux (FloatField)
        non_anvil_large_scale_rain_precip_flux (FloatField)
        non_anvil_large_scale_snow_precip_flux (FloatField)
    """

    from __externals__ import CONV_FACTOR

    with computation(FORWARD), interval(0, 1):
        surface_precip_ice = surface_precip_ice + internal_surface_precip_ice * CONV_FACTOR
        surface_precip_liquid = surface_precip_liquid + internal_surface_precip_liquid * CONV_FACTOR
        surface_precip_graupel = surface_precip_graupel + internal_surface_precip_graupel * CONV_FACTOR
        surface_precip_rain = surface_precip_rain + internal_surface_precip_rain * CONV_FACTOR
        surface_precip_snow = surface_precip_snow + internal_surface_precip_snow * CONV_FACTOR

    with computation(FORWARD), interval(...):
        # map non-interface fields to interface at level k+1
        non_anvil_large_scale_ice_precip_flux[0, 0, 1] = non_anvil_large_scale_ice_precip_flux[0, 0, 1] + internal_precip_ice * CONV_FACTOR
        non_anvil_large_scale_liquid_precip_flux[0, 0, 1] = non_anvil_large_scale_liquid_precip_flux[0, 0, 1] + internal_precip_liquid * CONV_FACTOR
        non_anvil_large_scale_graupel_precip_flux[0, 0, 1] = non_anvil_large_scale_graupel_precip_flux[0, 0, 1] + internal_precip_graupel * CONV_FACTOR
        non_anvil_large_scale_rain_precip_flux[0, 0, 1] = non_anvil_large_scale_rain_precip_flux[0, 0, 1] + internal_precip_rain * CONV_FACTOR
        non_anvil_large_scale_snow_precip_flux[0, 0, 1] = non_anvil_large_scale_snow_precip_flux[0, 0, 1] + internal_precip_snow * CONV_FACTOR


class MPFull(NDSLRuntime):
    """Run one complete microphysics substep.

    Coordinates sedimentation and precipitation-flux updates, warm-rain and
    ice-cloud processes, and the optional subgrid-process calculations. Repeats
    the sequence according to the MP3 namelist's ``NTIMES`` value.
    """

    def __init__(
        self,
        stencil_factory: StencilFactory,
        quantity_factory: QuantityFactory,
        saturation_tables: GFDLMPV3Tables,
        mp_config: GFDLMPV3CloudMPConfig,
        mp_namelist: GFDLMPV3NamelistConfig,
        CONV_FACTOR: Float,
        DRIVER_DT: Float,
        ice_radii_param: Int,
    ):
        # initialize NDSLRuntime parent class
        super().__init__(stencil_factory)

        # initialize subcomponents
        self._sedimentation = Sedimentation(
            stencil_factory,
            quantity_factory,
            mp_config,
            mp_namelist,
            DRIVER_DT,
            ice_radii_param=ice_radii_param,
        )
        self._update_precip_fluxes = stencil_factory.from_dims_halo(
            func=update_precip_fluxes,
            compute_dims=[I_DIM, J_DIM, K_DIM],
            externals={"CONV_FACTOR": CONV_FACTOR},
        )
        self._warm_rain = WarmRain(stencil_factory, quantity_factory, saturation_tables, mp_config, mp_namelist, CONV_FACTOR, DRIVER_DT)
        self._ice_cloud = IceCloud(stencil_factory, quantity_factory, saturation_tables, mp_config, mp_namelist, CONV_FACTOR, DRIVER_DT)
        self._subgrid_processes = SubgridProcesses(stencil_factory, quantity_factory, saturation_tables, mp_config, mp_namelist, CONV_FACTOR, DRIVER_DT)

        # initialize MPFull locals
        self._locals = MPFullLocals.make_locals(quantity_factory)

        # make namelist visible at runtime
        self._mp_namelist = mp_namelist

    def __call__(
        self,
        non_anvil_large_scale_evaporation: Quantity,
        non_anvil_large_scale_graupel_precip_flux: Quantity,
        non_anvil_large_scale_ice_precip_flux: Quantity,
        non_anvil_large_scale_liquid_precip_flux: Quantity,
        non_anvil_large_scale_rain_precip_flux: Quantity,
        non_anvil_large_scale_snow_precip_flux: Quantity,
        non_anvil_large_scale_sublimation: Quantity,
        precipitation_at_surface_graupel: Quantity,
        precipitation_at_surface_ice: Quantity,
        precipitation_at_surface_rain: Quantity,
        precipitation_at_surface_snow: Quantity,
        precipitation_at_surface_water: Quantity,
        ccn: Quantity,
        cin: Quantity,
        cloud_fraction: Quantity,
        convection_fraction: Quantity,
        cpaut: Quantity,
        density: Quantity,
        density_factor: Quantity,
        dry_dp: Quantity,
        dz: Quantity,
        factor_rc: Quantity,
        h_var: Quantity,
        mixing_ratio_graupel: Quantity,
        mixing_ratio_ice: Quantity,
        mixing_ratio_liquid: Quantity,
        mixing_ratio_rain: Quantity,
        mixing_ratio_snow: Quantity,
        mixing_ratio_vapor: Quantity,
        mppag: Quantity,
        mppar: Quantity,
        mppas: Quantity,
        mppd1: Quantity,
        mppdg: Quantity,
        mppdi: Quantity,
        mppds: Quantity,
        mppe1: Quantity,
        mpper: Quantity,
        mppfr: Quantity,
        mppfw: Quantity,
        mppmg: Quantity,
        mppmi: Quantity,
        mppms: Quantity,
        mpprg: Quantity,
        mpprs: Quantity,
        mpps1: Quantity,
        mppsg: Quantity,
        mppsi: Quantity,
        mppss: Quantity,
        mppxg: Quantity,
        mppxr: Quantity,
        mppxs: Quantity,
        one_minus_sigma: Quantity,
        surface_type: Quantity,
        t: Quantity,
        total_energy_delta: Quantity,
        u: Quantity,
        v: Quantity,
        w: Quantity,
    ):
        for f in range(self._mp_namelist.NTIMES):
            # --------------------------------------------------
            # sedimentation of cloud ice, snow, graupel or hail, and rain
            # --------------------------------------------------
            self._sedimentation(
                convection_fraction=convection_fraction,
                density=density,
                density_factor=density_factor,
                dry_dp=dry_dp,
                dz=dz,
                mixing_ratio_graupel=mixing_ratio_graupel,
                mixing_ratio_ice=mixing_ratio_ice,
                mixing_ratio_liquid=mixing_ratio_liquid,
                mixing_ratio_rain=mixing_ratio_rain,
                mixing_ratio_snow=mixing_ratio_snow,
                mixing_ratio_vapor=mixing_ratio_vapor,
                t=t,
                total_energy_delta=total_energy_delta,
                u=u,
                v=v,
                w=w,
                precip_graupel=self._locals.precip.graupel,
                precip_ice=self._locals.precip.ice,
                precip_liquid=self._locals.precip.liquid,
                precip_rain=self._locals.precip.rain,
                precip_snow=self._locals.precip.snow,
                surface_precip_graupel=self._locals.surface_precip.graupel,
                surface_precip_ice=self._locals.surface_precip.ice,
                surface_precip_liquid=self._locals.surface_precip.liquid,
                surface_precip_rain=self._locals.surface_precip.rain,
                surface_precip_snow=self._locals.surface_precip.snow,
                terminal_velocity_graupel=self._locals.terminal_velocity.graupel,
                terminal_velocity_ice=self._locals.terminal_velocity.ice,
                terminal_velocity_liquid=self._locals.terminal_velocity.liquid,
                terminal_velocity_rain=self._locals.terminal_velocity.rain,
                terminal_velocity_snow=self._locals.terminal_velocity.snow,
            )

            self._update_precip_fluxes(
                surface_precip_ice=precipitation_at_surface_ice,
                surface_precip_liquid=precipitation_at_surface_water,
                surface_precip_graupel=precipitation_at_surface_graupel,
                surface_precip_rain=precipitation_at_surface_rain,
                surface_precip_snow=precipitation_at_surface_snow,
                internal_surface_precip_ice=self._locals.surface_precip.ice,
                internal_surface_precip_liquid=self._locals.surface_precip.liquid,
                internal_surface_precip_graupel=self._locals.surface_precip.graupel,
                internal_surface_precip_rain=self._locals.surface_precip.rain,
                internal_surface_precip_snow=self._locals.surface_precip.snow,
                internal_precip_ice=self._locals.precip.ice,
                internal_precip_liquid=self._locals.precip.liquid,
                internal_precip_graupel=self._locals.precip.graupel,
                internal_precip_rain=self._locals.precip.rain,
                internal_precip_snow=self._locals.precip.snow,
                non_anvil_large_scale_ice_precip_flux=non_anvil_large_scale_ice_precip_flux,
                non_anvil_large_scale_liquid_precip_flux=non_anvil_large_scale_liquid_precip_flux,
                non_anvil_large_scale_graupel_precip_flux=non_anvil_large_scale_graupel_precip_flux,
                non_anvil_large_scale_rain_precip_flux=non_anvil_large_scale_rain_precip_flux,
                non_anvil_large_scale_snow_precip_flux=non_anvil_large_scale_snow_precip_flux,
            )

            # --------------------------------------------------
            # warm rain cloud microphysics
            # --------------------------------------------------
            self._warm_rain(
                non_anvil_large_scale_evaporation=non_anvil_large_scale_evaporation,
                ccn=ccn,
                cloud_fraction=cloud_fraction,
                cpaut=cpaut,
                density=density,
                density_factor=density_factor,
                dry_dp=dry_dp,
                factor_rc=factor_rc,
                h_var=h_var,
                mixing_ratio_graupel=mixing_ratio_graupel,
                mixing_ratio_ice=mixing_ratio_ice,
                mixing_ratio_liquid=mixing_ratio_liquid,
                mixing_ratio_rain=mixing_ratio_rain,
                mixing_ratio_snow=mixing_ratio_snow,
                mixing_ratio_vapor=mixing_ratio_vapor,
                mppar=mppar,
                mpper=mpper,
                mppxr=mppxr,
                t=t,
                terminal_velocity_liquid=self._locals.terminal_velocity.liquid,
                terminal_velocity_rain=self._locals.terminal_velocity.rain,
            )

            # --------------------------------------------------
            # ice cloud microphysics
            # --------------------------------------------------
            self._ice_cloud(
                cloud_fraction=cloud_fraction,
                convection_fraction=convection_fraction,
                density=density,
                density_factor=density_factor,
                dry_dp=dry_dp,
                h_var=h_var,
                mixing_ratio_graupel=mixing_ratio_graupel,
                mixing_ratio_ice=mixing_ratio_ice,
                mixing_ratio_liquid=mixing_ratio_liquid,
                mixing_ratio_rain=mixing_ratio_rain,
                mixing_ratio_snow=mixing_ratio_snow,
                mixing_ratio_vapor=mixing_ratio_vapor,
                mppag=mppag,
                mppas=mppas,
                mppfr=mppfr,
                mppfw=mppfw,
                mppmg=mppmg,
                mppmi=mppmi,
                mppms=mppms,
                mpprg=mpprg,
                mpprs=mpprs,
                mppxg=mppxg,
                mppxs=mppxs,
                one_minus_sigma=one_minus_sigma,
                surface_type=surface_type,
                t=t,
                terminal_velocity_graupel=self._locals.terminal_velocity.graupel,
                terminal_velocity_ice=self._locals.terminal_velocity.ice,
                terminal_velocity_liquid=self._locals.terminal_velocity.liquid,
                terminal_velocity_rain=self._locals.terminal_velocity.rain,
                terminal_velocity_snow=self._locals.terminal_velocity.snow,
            )

            # --------------------------------------------------
            # temperature sensitive high vertical resolution processes
            # --------------------------------------------------
            if self._mp_namelist.DO_SUBGRID_PROC:
                self._subgrid_processes(
                    non_anvil_large_scale_sublimation=non_anvil_large_scale_sublimation,
                    ccn=ccn,
                    cin=cin,
                    cloud_fraction=cloud_fraction,
                    density=density,
                    density_factor=density_factor,
                    dry_dp=dry_dp,
                    h_var=h_var,
                    mixing_ratio_graupel=mixing_ratio_graupel,
                    mixing_ratio_ice=mixing_ratio_ice,
                    mixing_ratio_liquid=mixing_ratio_liquid,
                    mixing_ratio_rain=mixing_ratio_rain,
                    mixing_ratio_snow=mixing_ratio_snow,
                    mixing_ratio_vapor=mixing_ratio_vapor,
                    mppd1=mppd1,
                    mppdg=mppdg,
                    mppdi=mppdi,
                    mppds=mppds,
                    mppe1=mppe1,
                    mppfw=mppfw,
                    mpps1=mpps1,
                    mppsg=mppsg,
                    mppsi=mppsi,
                    mppss=mppss,
                    one_minus_sigma=one_minus_sigma,
                    t=t,
                )
