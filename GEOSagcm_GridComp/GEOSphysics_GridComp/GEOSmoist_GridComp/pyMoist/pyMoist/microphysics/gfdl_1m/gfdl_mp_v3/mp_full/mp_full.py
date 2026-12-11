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
        self._mp_full_locals = MPFullLocals.make_locals(quantity_factory)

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
        gfdl_mp_v3_ccn: Quantity,
        gfdl_mp_v3_cin: Quantity,
        gfdl_mp_v3_cloud_fraction: Quantity,
        gfdl_mp_v3_convection_fraction: Quantity,
        gfdl_mp_v3_cpaut: Quantity,
        gfdl_mp_v3_density: Quantity,
        gfdl_mp_v3_density_factor: Quantity,
        gfdl_mp_v3_dry_dp: Quantity,
        gfdl_mp_v3_dz: Quantity,
        gfdl_mp_v3_factor_rc: Quantity,
        gfdl_mp_v3_h_var: Quantity,
        gfdl_mp_v3_mixing_ratio_graupel: Quantity,
        gfdl_mp_v3_mixing_ratio_ice: Quantity,
        gfdl_mp_v3_mixing_ratio_liquid: Quantity,
        gfdl_mp_v3_mixing_ratio_rain: Quantity,
        gfdl_mp_v3_mixing_ratio_snow: Quantity,
        gfdl_mp_v3_mixing_ratio_vapor: Quantity,
        gfdl_mp_v3_mppag: Quantity,
        gfdl_mp_v3_mppar: Quantity,
        gfdl_mp_v3_mppas: Quantity,
        gfdl_mp_v3_mppd1: Quantity,
        gfdl_mp_v3_mppdg: Quantity,
        gfdl_mp_v3_mppdi: Quantity,
        gfdl_mp_v3_mppds: Quantity,
        gfdl_mp_v3_mppe1: Quantity,
        gfdl_mp_v3_mpper: Quantity,
        gfdl_mp_v3_mppfr: Quantity,
        gfdl_mp_v3_mppfw: Quantity,
        gfdl_mp_v3_mppmg: Quantity,
        gfdl_mp_v3_mppmi: Quantity,
        gfdl_mp_v3_mppms: Quantity,
        gfdl_mp_v3_mpprg: Quantity,
        gfdl_mp_v3_mpprs: Quantity,
        gfdl_mp_v3_mpps1: Quantity,
        gfdl_mp_v3_mppsg: Quantity,
        gfdl_mp_v3_mppsi: Quantity,
        gfdl_mp_v3_mppss: Quantity,
        gfdl_mp_v3_mppxg: Quantity,
        gfdl_mp_v3_mppxr: Quantity,
        gfdl_mp_v3_mppxs: Quantity,
        gfdl_mp_v3_one_minus_sigma: Quantity,
        gfdl_mp_v3_surface_type: Quantity,
        gfdl_mp_v3_t: Quantity,
        gfdl_mp_v3_total_energy_delta: Quantity,
        gfdl_mp_v3_u: Quantity,
        gfdl_mp_v3_v: Quantity,
        gfdl_mp_v3_w: Quantity,
    ):
        for f in range(self._mp_namelist.NTIMES):
            # --------------------------------------------------
            # sedimentation of cloud ice, snow, graupel or hail, and rain
            # --------------------------------------------------
            self._sedimentation(
                gfdl_mp_v3_convection_fraction=gfdl_mp_v3_convection_fraction,
                gfdl_mp_v3_density=gfdl_mp_v3_density,
                gfdl_mp_v3_density_factor=gfdl_mp_v3_density_factor,
                gfdl_mp_v3_dry_dp=gfdl_mp_v3_dry_dp,
                gfdl_mp_v3_dz=gfdl_mp_v3_dz,
                gfdl_mp_v3_mixing_ratio_graupel=gfdl_mp_v3_mixing_ratio_graupel,
                gfdl_mp_v3_mixing_ratio_ice=gfdl_mp_v3_mixing_ratio_ice,
                gfdl_mp_v3_mixing_ratio_liquid=gfdl_mp_v3_mixing_ratio_liquid,
                gfdl_mp_v3_mixing_ratio_rain=gfdl_mp_v3_mixing_ratio_rain,
                gfdl_mp_v3_mixing_ratio_snow=gfdl_mp_v3_mixing_ratio_snow,
                gfdl_mp_v3_mixing_ratio_vapor=gfdl_mp_v3_mixing_ratio_vapor,
                gfdl_mp_v3_t=gfdl_mp_v3_t,
                gfdl_mp_v3_total_energy_delta=gfdl_mp_v3_total_energy_delta,
                gfdl_mp_v3_u=gfdl_mp_v3_u,
                gfdl_mp_v3_v=gfdl_mp_v3_v,
                gfdl_mp_v3_w=gfdl_mp_v3_w,
                mp_full_precip_graupel=self._mp_full_locals.precip.graupel,
                mp_full_precip_ice=self._mp_full_locals.precip.ice,
                mp_full_precip_liquid=self._mp_full_locals.precip.liquid,
                mp_full_precip_rain=self._mp_full_locals.precip.rain,
                mp_full_precip_snow=self._mp_full_locals.precip.snow,
                mp_full_surface_precip_graupel=self._mp_full_locals.surface_precip.graupel,
                mp_full_surface_precip_ice=self._mp_full_locals.surface_precip.ice,
                mp_full_surface_precip_liquid=self._mp_full_locals.surface_precip.liquid,
                mp_full_surface_precip_rain=self._mp_full_locals.surface_precip.rain,
                mp_full_surface_precip_snow=self._mp_full_locals.surface_precip.snow,
                mp_full_terminal_velocity_graupel=self._mp_full_locals.terminal_velocity.graupel,
                mp_full_terminal_velocity_ice=self._mp_full_locals.terminal_velocity.ice,
                mp_full_terminal_velocity_liquid=self._mp_full_locals.terminal_velocity.liquid,
                mp_full_terminal_velocity_rain=self._mp_full_locals.terminal_velocity.rain,
                mp_full_terminal_velocity_snow=self._mp_full_locals.terminal_velocity.snow,
            )

            self._update_precip_fluxes(
                surface_precip_ice=precipitation_at_surface_ice,
                surface_precip_liquid=precipitation_at_surface_water,
                surface_precip_graupel=precipitation_at_surface_graupel,
                surface_precip_rain=precipitation_at_surface_rain,
                surface_precip_snow=precipitation_at_surface_snow,
                internal_surface_precip_ice=self._mp_full_locals.surface_precip.ice,
                internal_surface_precip_liquid=self._mp_full_locals.surface_precip.liquid,
                internal_surface_precip_graupel=self._mp_full_locals.surface_precip.graupel,
                internal_surface_precip_rain=self._mp_full_locals.surface_precip.rain,
                internal_surface_precip_snow=self._mp_full_locals.surface_precip.snow,
                internal_precip_ice=self._mp_full_locals.precip.ice,
                internal_precip_liquid=self._mp_full_locals.precip.liquid,
                internal_precip_graupel=self._mp_full_locals.precip.graupel,
                internal_precip_rain=self._mp_full_locals.precip.rain,
                internal_precip_snow=self._mp_full_locals.precip.snow,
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
                gfdl_mp_v3_ccn=gfdl_mp_v3_ccn,
                gfdl_mp_v3_cloud_fraction=gfdl_mp_v3_cloud_fraction,
                gfdl_mp_v3_cpaut=gfdl_mp_v3_cpaut,
                gfdl_mp_v3_density=gfdl_mp_v3_density,
                gfdl_mp_v3_density_factor=gfdl_mp_v3_density_factor,
                gfdl_mp_v3_dry_dp=gfdl_mp_v3_dry_dp,
                gfdl_mp_v3_factor_rc=gfdl_mp_v3_factor_rc,
                gfdl_mp_v3_h_var=gfdl_mp_v3_h_var,
                gfdl_mp_v3_mixing_ratio_graupel=gfdl_mp_v3_mixing_ratio_graupel,
                gfdl_mp_v3_mixing_ratio_ice=gfdl_mp_v3_mixing_ratio_ice,
                gfdl_mp_v3_mixing_ratio_liquid=gfdl_mp_v3_mixing_ratio_liquid,
                gfdl_mp_v3_mixing_ratio_rain=gfdl_mp_v3_mixing_ratio_rain,
                gfdl_mp_v3_mixing_ratio_snow=gfdl_mp_v3_mixing_ratio_snow,
                gfdl_mp_v3_mixing_ratio_vapor=gfdl_mp_v3_mixing_ratio_vapor,
                gfdl_mp_v3_mppar=gfdl_mp_v3_mppar,
                gfdl_mp_v3_mpper=gfdl_mp_v3_mpper,
                gfdl_mp_v3_mppxr=gfdl_mp_v3_mppxr,
                gfdl_mp_v3_t=gfdl_mp_v3_t,
                mp_full_terminal_velocity_liquid=self._mp_full_locals.terminal_velocity.liquid,
                mp_full_terminal_velocity_rain=self._mp_full_locals.terminal_velocity.rain,
            )

            # --------------------------------------------------
            # ice cloud microphysics
            # --------------------------------------------------
            self._ice_cloud(
                gfdl_mp_v3_cloud_fraction=gfdl_mp_v3_cloud_fraction,
                gfdl_mp_v3_convection_fraction=gfdl_mp_v3_convection_fraction,
                gfdl_mp_v3_density=gfdl_mp_v3_density,
                gfdl_mp_v3_density_factor=gfdl_mp_v3_density_factor,
                gfdl_mp_v3_dry_dp=gfdl_mp_v3_dry_dp,
                gfdl_mp_v3_h_var=gfdl_mp_v3_h_var,
                gfdl_mp_v3_mixing_ratio_graupel=gfdl_mp_v3_mixing_ratio_graupel,
                gfdl_mp_v3_mixing_ratio_ice=gfdl_mp_v3_mixing_ratio_ice,
                gfdl_mp_v3_mixing_ratio_liquid=gfdl_mp_v3_mixing_ratio_liquid,
                gfdl_mp_v3_mixing_ratio_rain=gfdl_mp_v3_mixing_ratio_rain,
                gfdl_mp_v3_mixing_ratio_snow=gfdl_mp_v3_mixing_ratio_snow,
                gfdl_mp_v3_mixing_ratio_vapor=gfdl_mp_v3_mixing_ratio_vapor,
                gfdl_mp_v3_mppag=gfdl_mp_v3_mppag,
                gfdl_mp_v3_mppas=gfdl_mp_v3_mppas,
                gfdl_mp_v3_mppfr=gfdl_mp_v3_mppfr,
                gfdl_mp_v3_mppfw=gfdl_mp_v3_mppfw,
                gfdl_mp_v3_mppmg=gfdl_mp_v3_mppmg,
                gfdl_mp_v3_mppmi=gfdl_mp_v3_mppmi,
                gfdl_mp_v3_mppms=gfdl_mp_v3_mppms,
                gfdl_mp_v3_mpprg=gfdl_mp_v3_mpprg,
                gfdl_mp_v3_mpprs=gfdl_mp_v3_mpprs,
                gfdl_mp_v3_mppxg=gfdl_mp_v3_mppxg,
                gfdl_mp_v3_mppxs=gfdl_mp_v3_mppxs,
                gfdl_mp_v3_one_minus_sigma=gfdl_mp_v3_one_minus_sigma,
                gfdl_mp_v3_surface_type=gfdl_mp_v3_surface_type,
                gfdl_mp_v3_t=gfdl_mp_v3_t,
                mp_full_terminal_velocity_graupel=self._mp_full_locals.terminal_velocity.graupel,
                mp_full_terminal_velocity_ice=self._mp_full_locals.terminal_velocity.ice,
                mp_full_terminal_velocity_liquid=self._mp_full_locals.terminal_velocity.liquid,
                mp_full_terminal_velocity_rain=self._mp_full_locals.terminal_velocity.rain,
                mp_full_terminal_velocity_snow=self._mp_full_locals.terminal_velocity.snow,
            )

            # --------------------------------------------------
            # temperature sensitive high vertical resolution processes
            # --------------------------------------------------
            if self._mp_namelist.DO_SUBGRID_PROC:
                self._subgrid_processes(
                    non_anvil_large_scale_sublimation=non_anvil_large_scale_sublimation,
                    gfdl_mp_v3_ccn=gfdl_mp_v3_ccn,
                    gfdl_mp_v3_cin=gfdl_mp_v3_cin,
                    gfdl_mp_v3_cloud_fraction=gfdl_mp_v3_cloud_fraction,
                    gfdl_mp_v3_density=gfdl_mp_v3_density,
                    gfdl_mp_v3_density_factor=gfdl_mp_v3_density_factor,
                    gfdl_mp_v3_dry_dp=gfdl_mp_v3_dry_dp,
                    gfdl_mp_v3_h_var=gfdl_mp_v3_h_var,
                    gfdl_mp_v3_mixing_ratio_graupel=gfdl_mp_v3_mixing_ratio_graupel,
                    gfdl_mp_v3_mixing_ratio_ice=gfdl_mp_v3_mixing_ratio_ice,
                    gfdl_mp_v3_mixing_ratio_liquid=gfdl_mp_v3_mixing_ratio_liquid,
                    gfdl_mp_v3_mixing_ratio_rain=gfdl_mp_v3_mixing_ratio_rain,
                    gfdl_mp_v3_mixing_ratio_snow=gfdl_mp_v3_mixing_ratio_snow,
                    gfdl_mp_v3_mixing_ratio_vapor=gfdl_mp_v3_mixing_ratio_vapor,
                    gfdl_mp_v3_mppd1=gfdl_mp_v3_mppd1,
                    gfdl_mp_v3_mppdg=gfdl_mp_v3_mppdg,
                    gfdl_mp_v3_mppdi=gfdl_mp_v3_mppdi,
                    gfdl_mp_v3_mppds=gfdl_mp_v3_mppds,
                    gfdl_mp_v3_mppe1=gfdl_mp_v3_mppe1,
                    gfdl_mp_v3_mppfw=gfdl_mp_v3_mppfw,
                    gfdl_mp_v3_mpps1=gfdl_mp_v3_mpps1,
                    gfdl_mp_v3_mppsg=gfdl_mp_v3_mppsg,
                    gfdl_mp_v3_mppsi=gfdl_mp_v3_mppsi,
                    gfdl_mp_v3_mppss=gfdl_mp_v3_mppss,
                    gfdl_mp_v3_one_minus_sigma=gfdl_mp_v3_one_minus_sigma,
                    gfdl_mp_v3_t=gfdl_mp_v3_t,
                )
