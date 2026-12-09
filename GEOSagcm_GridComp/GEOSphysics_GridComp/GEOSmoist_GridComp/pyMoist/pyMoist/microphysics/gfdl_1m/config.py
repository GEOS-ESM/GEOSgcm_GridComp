from dataclasses import dataclass

from ndsl.dsl.typing import Bool, Float, Int


@dataclass
class GFDL1MConfig:
    """Configuration values used by the GFDL 1M setup, macrophysics, and microphysics."""

    ANV_ICEFALL: Float
    """Linear multiplier on convective-anvil cloud-ice fall speed (legacy scheme)."""
    CCI_EVAP_EFF: Float
    """Grid-scale cloud-ice sublimation efficiency [s^-1] when RH is below RHCRIT."""
    CCW_EVAP_EFF: Float
    """Grid-scale cloud-liquid evaporation efficiency [s^-1] when RH is below RHCRIT."""
    CNV_FRACTION_MAX: Float
    """CAPE threshold [J kg^-1] at which diagnosed convective cloud fraction reaches 1."""
    CNV_FRACTION_MIN: Float
    """CAPE threshold [J kg^-1] below which diagnosed convective cloud fraction is 0."""
    CWD: str
    """Working directory supplied to GFDL1M; the current Fortran bridge passes its process cwd as a placeholder."""
    DO_GFDL_REFLECTIVITY: Bool
    """Whether the GFDL MP3 scheme computes its own radar reflectivity."""
    DT: Int
    """Moist-physics timestep, in seconds."""
    FAC_RI: Float
    """Multiplicative tuning factor applied to diagnosed effective ice radius."""
    FAC_RL: Float
    """Multiplicative tuning factor applied to diagnosed effective liquid radius."""
    GFDL_MP3: Bool
    """Select the GFDL MP3 implementation instead of the legacy cloud-microphysics implementation."""
    GFDL_MP_KLID: Float
    """Zero-based vertical level used for KLID; the bridge converts the positive MAPL level to zero-based indexing."""
    ICE_CNV_VFALL_PARAM: Int
    """Selects the empirical fall-speed relationship for convective cloud ice in the legacy scheme."""
    ICE_FRACTION_POLYNOMIAL: Int
    """Selects the temperature-dependent liquid/ice partitioning curve: 1=raw MODIS, 2=Jason, 3=V12."""
    ICE_LSC_VFALL_PARAM: Int
    """Selects the empirical fall-speed relationship for large-scale cloud ice in the legacy scheme."""
    ICE_RADII_PARAM: Int
    """Effective ice-radius method: 1=Wyser, 2=Sun hexagonal, 3=aerosol-activated number, 4+=MG power law."""
    LIQ_RADII_PARAM: Int
    """Effective liquid-radius method: 1=empirical power law, 2=Liu-Daum, 3=aerosol-activated number, 4+=MG gamma closure."""
    LS_ICEFALL: Float
    """Linear multiplier on large-scale (grid-scale) cloud-ice fall speed (legacy scheme)."""
    MAX_RH_CRIT: Float
    """Upper relative-humidity threshold [fraction] near the surface in the RHCRIT profile."""
    MAX_RI: Float
    """Upper bound [m] on diagnosed effective cloud-ice radius."""
    MAX_RL: Float
    """Upper bound [m] on diagnosed effective cloud-liquid radius."""
    MELTFRZ_CLDMACRO: Bool
    """Enable cloud macrophysics melting/freezing behavior."""
    MELTFRZ_CLDMICRO: Bool
    """Enable cloud microphysics melting/freezing behavior."""
    MIN_RH_STABLE: Float
    """RHCRIT target [fraction] at the PBL top in stable regimes."""
    MIN_RH_UNSTABLE: Float
    """RHCRIT target [fraction] at the PBL top in unstable regimes."""
    MIN_RI: Float
    """Lower bound [m] on diagnosed effective cloud-ice radius."""
    MIN_RL: Float
    """Lower bound [m] on diagnosed effective cloud-liquid radius."""
    PDFSHAPE: Int
    """Selector for the assumed sub-grid probability-distribution shape."""
    PHYS_HYDROSTATIC: Bool
    """Selects hydrostatic versus non-hydrostatic behavior for the physical microphysics setup."""
    REPORT_GFDL_1M_NEGATIVES: Bool
    """Enable reporting of negative GFDL 1-moment hydrometeor values."""
    SH_MD_DP: Bool
    """Controls the order of plume calculations."""
    TURNRHCRIT_SFC: Float
    """Height [m] of the RHCRIT profile's PBL-top transition; nonpositive values track the diagnosed PBL height."""
    TURNRHCRIT_TOP: Float
    """Height [m] above which the RHCRIT profile has relaxed to its free-tropospheric floor."""
    USE_AEROSOL_NN: Bool
    """Enable aerosol-coupled activated number concentrations for cloud nucleation."""
    USE_BERGERON: Bool
    """Enable macrophysical Wegener-Bergeron-Findeisen logic; microphysical mass transfer is controlled separately."""
    MIN_RH_CRIT: Float = Float(0.725)
    """Lower relative-humidity threshold [fraction] reached in the free troposphere."""
