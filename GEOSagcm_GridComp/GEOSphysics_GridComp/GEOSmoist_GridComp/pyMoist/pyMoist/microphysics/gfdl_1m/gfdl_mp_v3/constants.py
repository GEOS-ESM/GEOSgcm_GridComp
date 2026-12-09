"""This file contains all constants for GFDL Microphysics Core V3. These constants should not be used outside of, the microphysics core, nor should any external
constants be required beyond what is in this file. Any values starting with "_" (e.g. _NTIMES) should not be used directly. Use the value found in GFDLMPV3Config
instead, these values are merely fallbacks to fill that if they are not specified in the namelist (replicating fortran behavior and providing a single source of truth
for all constants)."""

import math

from ndsl.dsl.typing import Float, Float64, Int


# -----------------------------------------------------------------------
# physics constants
# -----------------------------------------------------------------------
GRAV = Float(9.80665)
"""Physics constants. Acceleration due to gravity [m/s^2], reference: IFS."""

RGRAV = Float(1.0) / GRAV
"""Physics constants. Inverse of gravitational acceleration [s^2/m]."""

PI = Float(4.0) * Float(math.atan(Float(1.0)))
"""Physics constants. Ratio of a circle's circumference to its diameter."""

BOLTZMANN = Float(1.38064852e-23)
"""Physics constants. Boltzmann constant [J/K]."""
AVOGADRO = Float(6.02214076e23)
"""Physics constants. Avogadro constant [1/mol]."""
RUNIVER = AVOGADRO * BOLTZMANN
"""Physics constants. Universal gas constant [J/(K mol)]; AVOGADRO * BOLTZMANN."""
MMD = Float(2.89644e-2)
"""Physics constants. Molar mass of dry air [kg/mol], reference: IFS."""
MMV = Float(1.80153e-2)
"""Physics constants. Molar mass of water vapor [kg/mol], reference: IFS."""

RDGAS = Float(287.05)
"""Physics constants. Gas constant for dry air [J/(kg K)], reference: GFDL, GFS."""
RVGAS = Float(461.50)
"""Physics constants. Gas constant for water vapor [J/(kg K)], reference: GFDL, GFS."""

ZVIR = RVGAS / RDGAS - 1.0
"""Physics constants. Dimensionless gas-constant ratio RVGAS / RDGAS - 1."""
EPS = RDGAS / RVGAS
"""Physics constants. Dimensionless gas-constant ratio RDGAS / RVGAS."""
EPSM1 = RDGAS / RVGAS - 1.0
"""Physics constants. Dimensionless gas-constant ratio RDGAS / RVGAS - 1."""

TICE = Float(273.15)
"""Physics constants. Freezing temperature [K], reference: GFDL, GFS."""
TFRZ_INST = TICE - Float(40.0)
"""Physics constants. Homogeneous freezing temperature [K]."""
TMLT_FAST = TICE + Float(2.0)
"""Physics constants. Fast melting temperature [K]."""

SATURATION_TABLE_LENGTH = Int(2621)
"""Physics constants. Number of entries in the saturation table."""
SATURATION_TABLE_TMIN = TICE - Float(160.0)
"""Physics constants. Minimum temperature [K] represented by the saturation table."""

DELT = Float64(Float(0.1))
"""Physics constants. Fortran-compatible 0.1 constant: round to default precision, then cast to 64-bit."""
RDELT = Float64(1.0) / DELT
"""Physics constants. Reciprocal of DELT; 1.0 is exactly representable in both 32- and 64-bit precision."""

CP_AIR = Float(1004.6)
"""Physics constants. Heat capacity of dry air at constant pressure [J/(kg K)], reference: GFDL, GFS."""
CV_AIR = CP_AIR - RDGAS
"""Physics constants. Heat capacity of dry air at constant volume [J/(kg K)], reference: GFDL, GFS."""
CP_VAP = Float(4.0) * RVGAS
"""Physics constants. Heat capacity of water vapor at constant pressure [J/(kg K)]."""
CV_VAP = Float(3.0) * RVGAS
"""Physics constants. Heat capacity of water vapor at constant volume [J/(kg K)]."""

C_ICE = Float(2.106e3)
"""Physics constants. Heat capacity of ice at 0 deg C [J/(kg K)], reference: IFS."""
C_LIQ = Float(4.218e3)
"""Physics constants. Heat capacity of water at 0 deg C [J/(kg K)], reference: IFS."""

DC_VAP = CP_VAP - C_LIQ
"""Physics constants. Isobaric heating/cooling heat-capacity difference for vapor [J/(kg K)]."""
DC_ICE = C_LIQ - C_ICE
"""Physics constants. Isobaric heating/cooling heat-capacity difference between liquid water and ice [J/(kg K)]."""
D2_ICE = CP_VAP - C_ICE
"""Physics constants. Isobaric heating/cooling heat-capacity difference between vapor and ice [J/(kg K)]."""

HLV = Float(2.5e6)
"""Physics constants. Latent heat of evaporation at 0 deg C [J/kg], reference: GFDL, GFS."""
HLF = Float(3.3358e5)
"""Physics constants. Latent heat of fusion at 0 deg C [J/kg], reference: GFDL, GFS."""

LATS = HLV + HLF
"""Physics constants. Sum of the latent heats of evaporation and fusion [J/kg]."""
LAT2 = LATS * LATS
"""Physics constants. Square of LATS."""

VISD = Float(1.717e-5)
"""Physics constants. Dynamic viscosity of air at 0 deg C and 1000 hPa [kg/(m s)], Mason (1971)."""
VISK = Float(1.35e-5)
"""Physics constants. Kinematic viscosity of air at 0 deg C and 1000 hPa [m^2/s], Mason (1971)."""
VDIFU = Float(2.25e-5)
"""Physics constants. Water-vapor diffusivity in air at 0 deg C and 1000 hPa [m^2/s], Mason (1971)."""
TCOND = Float(2.40e-2)
"""Physics constants. Thermal conductivity of air at 0 deg C and 1000 hPa [J/(m s K)], Mason (1971)."""

RHO0 = Float(1.0)
"""Physics constants. Reference air density [kg/m^3], reference: IFS."""
CDG = Float(3.15121)
"""Physics constants. Drag coefficient of graupel, Locatelli and Hobbs (1974)."""
CDH = Float(0.5)
"""Physics constants. Drag coefficient of hail, Heymsfield and Wright (2014)."""

LV0 = Float64(HLV - DC_VAP * TICE)
"""Physics constants. Evaporation latent-heat coefficient at 0 K [J/kg]."""
LI0 = Float64(HLF - DC_ICE * TICE)
"""Physics constants. Fusion latent-heat coefficient at 0 K [J/kg]."""
LI2 = Float64(LV0 + LI0)
"""Physics constants. Sublimation latent-heat coefficient at 0 K [J/kg]."""

E00 = Float64(Float(611.21))
"""Physics constants. Saturation vapor pressure at 0 deg C [Pa], reference: IFS.

The literal is first rounded to default precision and then cast to 64-bit to match Fortran initialization.
"""

# -----------------------------------------------------------------------
# predefined parameters
# -----------------------------------------------------------------------
QPMIN = Float(1.0e-15)
"""Predefined parameters. Minimum value for suspended rain, snow, liquid, and ice precipitation."""
QVMIN = Float(1.0e-15)
"""Predefined parameters. Minimum value for water vapor, treated as zero."""
QCMIN = Float(1.0e-15)
"""Predefined parameters. Minimum value for cloud condensates [kg/kg]."""
CFMIN = Float(1.0e-5)
"""Predefined parameters. Minimum cloud fraction (unitless)."""
QFMIN = Float(1.0e-15)
"""Predefined parameters. Minimum value for sedimentation [kg/kg]."""

DZ_MIN = Float(1.0e-2)
"""Predefined parameters. Minimum height difference used to correct flipped height [m]."""

RHOW = Float(1.0e3)
"""Predefined parameters. Density of cloud water [kg/m^3]."""
RHOI = Float(9.17e2)
"""Predefined parameters. Density of cloud ice [kg/m^3]."""
RHOR = Float(1.0e3)
"""Predefined parameters. Density of rain [kg/m^3], Lin et al. (1983)."""
RHOS = Float(1.0e2)
"""Predefined parameters. Density of snow [kg/m^3], Lin et al. (1983)."""
RHOG = Float(4.0e2)
"""Predefined parameters. Density of graupel [kg/m^3], Rutledge and Hobbs (1984)."""
RHOH = Float(9.17e2)
"""Predefined parameters. Density of hail [kg/m^3], Lin et al. (1983)."""

DT_FR = Float(8.0)
"""Predefined parameters. T_WFR - DT_FR: minimum temperature at which water can exist, Moore and Molinero (2011)."""

RC = (Float(4.0) / Float(3.0)) * PI * RHOR
"""Predefined parameters. Rain-density coefficient (4/3) * PI * RHOR."""

ONE_R8 = Float64(1.0)
"""Predefined parameters. The constant 1 represented in 64-bit precision."""
