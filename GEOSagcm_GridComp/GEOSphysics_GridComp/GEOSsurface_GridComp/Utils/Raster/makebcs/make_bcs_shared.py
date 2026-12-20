#!/usr/bin/env python3
#
# source install/bin/g5_modules

import os
import glob
import socket
import ruamel.yaml
from datetime import datetime

# --- BEGIN VERSION MATRIX ---

# Independent version mapping per questionnaire 'lbcsv'
#
# TOPO_VERSION refers to topography inputs for atm model

_VERSION_MATRIX = {
    "NL3": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "NL4": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "NL5": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "ICA": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "GM4": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "F25": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "v06": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "v07": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "v08": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "v09": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "v10": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "v11": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "v12": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v1"},
    "v13": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v2"},
    "v14": {"TOPO_VERSION": "v1", "MOM6_BATHY_VERSION": "v2"},
}

_REQUIRED_VERSION_KEYS = ("TOPO_VERSION", "MOM6_BATHY_VERSION")

def resolve_bcs_matrix(bcs_version: str):
    key = (bcs_version or "").strip()

    if not key:
        valid = ", ".join(sorted(_VERSION_MATRIX))
        raise ValueError(
            f"BCS version is not defined. Must be one of: {valid}"
        )

    if key not in _VERSION_MATRIX:
        valid = ", ".join(sorted(_VERSION_MATRIX))
        raise ValueError(
            f"Unknown BCS version '{key}'. Must be one of: {valid}"
        )

    entry = _VERSION_MATRIX[key]

    missing = [name for name in _REQUIRED_VERSION_KEYS if name not in entry]
    if missing:
        raise ValueError(
            f"BCS version '{key}' is missing required version setting(s): "
            f"{', '.join(missing)}"
        )

    return entry

def topo_version_for_bcs(bcs_version: str) -> str:
    return resolve_bcs_matrix(bcs_version)["TOPO_VERSION"]

def mom6_bathy_version_for_bcs(bcs_version: str) -> str:
    return resolve_bcs_matrix(bcs_version)["MOM6_BATHY_VERSION"]

# --- BEGIN RESOLUTION TABLES ---
#
# Ocean resolution codes -> (imo, jmo). 'CS' (Cubed-Sphere Ocean) has no
# fixed imo/jmo here; make_bcs_cube.py overrides IMO/JMO with the atm
# resolution in that case.
OCEAN_TABLE = {
    'O1':     (360,  180),
    'O2':     (1440, 720),
    'O3':     (2880, 1440),
    'T2':     (360,  200),
    'T3':     (720,  410),
    'T4':     (1440, 1080),
    'T1MOM6': (72,   36),
    'T3MOM6': (540,  458),
    'T4MOM6': (1440, 1080),
    'T5MOM6': (720,  576),
    'T8MOM6': (2880, 2240),
    'CS':     (0,    0),
}

# Lat-Lon atmosphere resolution codes -> (im, jm)
LATLON_TABLE = {
    'b': (144,  91),
    'c': (288,  181),
    'd': (576,  361),
    'e': (1152, 721),
}

# EASEv1/EASEv2 grid codes -> (im, jm); the two versions differ slightly
EASEV1_TABLE = {
    'M01': (34668, 14688),
    'M03': (11556, 4896),
    'M09': (3852,  1632),
    'M25': (1383,  586),
    'M36': (963,   408),
}
EASEV2_TABLE = {
    'M01': (34704, 14616),
    'M03': (11568, 4872),
    'M09': (3856,  1624),
    'M25': (1388,  584),
    'M36': (964,   406),
}
# --- END RESOLUTION TABLES ---

def build_grid_config(lbcsv, grid_type, resolution, orslv, skipland, out_path,
                       SG=None, inputdir=None, bcs_dir=None, topo_root=None, ncpus=16):
    """
    Build a single BCS 'config' dict for one (bcs_version, grid_type,
    resolution, ocean) combination. Used by both the interactive
    questionnaire path (get_configs_from_answers) and the non-interactive
    YAML path (yaml_to_config), so the two stay in sync.

    `topo_root` overrides where the atmosphere TOPO tree is read from,
    independently of `inputdir`. Only the generated job's single `ln -s`
    of the TOPO directory uses it; no Fortran executable (mkCatchParam.x,
    mkLandRaster.x, mk_runofftbl.x, ...) ever reads anything under
    atmosphere/TOPO, so this does not need to match `inputdir`. Use this
    when testing a freshly generated, not-yet-archived TOPO set while still
    reading all other inputs (mask, soil, veg, route, ocean bathymetry,
    ...) from the real shared `inputdir`.
    """
    hostname = socket.gethostname()
    if inputdir is None:
        if 'discover' in hostname or 'borgi' in hostname:
            inputdir = '/discover/nobackup/projects/gmao/bcs_shared/make_bcs_inputs/'
        else:
            inputdir = '/nobackup/gmao_SIteam/ModelData/make_bcs_inputs/'
    if bcs_dir is None:
        bcs_dir = '/discover/nobackup/projects/gmao/bcs_shared/fvInput/ExtData/esm/tiles/'
    if topo_root is None:
        topo_root = inputdir.rstrip('/') + '/atmosphere/TOPO'

    now = datetime.now()
    outdir = now.strftime("%Y%m%d%H%M%S")

    NX = 8640
    NY = 4320
    NT = 232000000

    maskfile = ''
    if orslv in ['O1', 'T2', 'T3', 'T4', 'T1MOM6', 'T3MOM6', 'T4MOM6', 'T5MOM6', 'T8MOM6']:
        maskfile = 'GEOS5_10arcsec_mask_freshwater-lakes.nc'
        if lbcsv in ['F25', 'GM4', 'ICA']:
            maskfile = 'global.cat_id.catch.DL'

    if orslv in ['O2', 'O3', 'CS']:
        maskfile = 'GEOS5_10arcsec_mask.nc'
        if lbcsv in ['F25', 'GM4', 'ICA']:
            maskfile = 'global.cat_id.catch.GreatLakesCaspian_Updated.DL'

    if maskfile == '':
        raise ValueError(f"Invalid Ocean Resolution '{orslv}'")

    if grid_type in ('EASEv1', 'EASEv2'):
        maskfile = 'GEOS5_10arcsec_mask.nc'

    if resolution in ['c768', 'c1440']:
        NX, NY = 17280, 8640
    if resolution == 'c2800':
        NX, NY = 21600, 10800
    if resolution in ['c3072', 'c5760']:
        NX, NY = 43200, 21600
    if 'GEOS5_10arcsec_mask' in maskfile:
        NX, NY = 43200, 21600

    LATLON_OCEAN = False
    TRIPOL_OCEAN = False
    CUBED_SPHERE_OCEAN = False
    DATENAME = 'DE'
    POLENAME = 'PE'
    OCEAN_VERSION = 'UNDEF'
    MOM_VERSION = 'UNDEF'

    if orslv in ['O2', 'O3', 'O1']:
        LATLON_OCEAN = True
        DATENAME = 'DE'
        POLENAME = 'PE'
    if orslv in ['T2', 'T3', 'T4']:
        TRIPOL_OCEAN = True
        MOM_VERSION = 'MOM5'
        DATENAME = ''
        POLENAME = ''
        OCEAN_VERSION = 'M5TP'
    if 'MOM6' in orslv:
        TRIPOL_OCEAN = True
        MOM_VERSION = 'MOM6'
        DATENAME = ''
        POLENAME = ''
        OCEAN_VERSION = 'M6TP'
    if orslv == 'CS':
        CUBED_SPHERE_OCEAN = True
        DATENAME = 'CF'
        POLENAME = ''

    if grid_type in ('Cubed-Sphere', 'Stretched_CS'):
        im = int(resolution[1:])
        jm = 6 * im
    elif grid_type == 'Lat-Lon':
        im, jm = LATLON_TABLE[resolution]
    elif grid_type == 'EASEv1':
        im, jm = EASEV1_TABLE[resolution]
    elif grid_type == 'EASEv2':
        im, jm = EASEV2_TABLE[resolution]
    else:
        raise ValueError(f"Unsupported grid_type '{grid_type}'")

    if orslv not in OCEAN_TABLE:
        raise ValueError(f"Unknown ocean resolution code '{orslv}'")
    imo, jmo = OCEAN_TABLE[orslv]

    config = {
        'LATLON_OCEAN': LATLON_OCEAN,
        'TRIPOL_OCEAN': TRIPOL_OCEAN,
        'CUBED_SPHERE_OCEAN': CUBED_SPHERE_OCEAN,
        'DATENAME': DATENAME,
        'POLENAME': POLENAME,
        'OCEAN_VERSION': OCEAN_VERSION,
        'MOM_VERSION': MOM_VERSION,
        'skipland': skipland,
        'grid_type': grid_type,
        'lbcsv': lbcsv,
        'resolution': resolution,
        'orslvs': orslv,
        'im': im,
        'jm': jm,
        'imo': imo,
        'jmo': jmo,
        'NX': NX,
        'NY': NY,
        'NT': NT,
        'MASKFILE': maskfile,
        'expdir': out_path,
        'outdir': outdir,
        'inputdir': inputdir,
        'bcs_dir': bcs_dir,
        'topo_root': topo_root,
        'NCPUS': ncpus,
    }

    if grid_type == 'Stretched_CS':
        config['SG'] = SG

    return config

def yaml_to_config(yaml_path):
    """
    Build a single BCS 'config' dict from a flat YAML file, for the
    `./make_bcs.py -c config.yaml` non-interactive path. Schema:

      bcs_version: NL4
      grid_type: Stretched_CS        # Cubed-Sphere | Stretched_CS | Lat-Lon | EASEv1 | EASEv2
      SG: SG001                      # required only for Stretched_CS
      resolution: c2160              # atm resolution code (e.g. c2160, c360, b/c/d/e, M01..M36)
      ocean: CS                      # O1|O2|O3|T2|T3|T4|T1MOM6|T3MOM6|T4MOM6|T5MOM6|T8MOM6|CS
      skipland: false
      out_path: /path/to/output/
      inputdir: null                 # optional override of make_bcs_inputs location
      bcs_dir: null                  # optional override of the archived tiles location
      topo_root: null                # optional: override where atmosphere/TOPO is read from,
                                      # independent of inputdir. Use when testing a freshly
                                      # generated, not-yet-archived TOPO (points at the directory
                                      # that contains <topo_version>/CF<IM>x6C[-<SGNAME>]/, i.e.
                                      # the equivalent of .../make_bcs_inputs/atmosphere/TOPO).
                                      # Defaults to <inputdir>/atmosphere/TOPO.
      ncpus: 16                      # optional, defaults to 16
    """
    yaml_loader = ruamel.yaml.YAML(typ='safe')
    with open(yaml_path) as f:
        doc = yaml_loader.load(f)

    required = ['bcs_version', 'grid_type', 'resolution', 'ocean', 'out_path']
    missing = [k for k in required if k not in doc or doc[k] is None]
    if missing:
        raise ValueError(f"config yaml is missing required field(s): {', '.join(missing)}")

    grid_type = doc['grid_type']
    if grid_type not in ('Cubed-Sphere', 'Stretched_CS', 'Lat-Lon', 'EASEv1', 'EASEv2'):
        raise ValueError(f"Unsupported grid_type '{grid_type}'")

    SG = doc.get('SG')
    if grid_type == 'Stretched_CS' and not SG:
        raise ValueError("grid_type 'Stretched_CS' requires an 'SG' field (e.g. SG001)")

    config = build_grid_config(
        lbcsv=doc['bcs_version'],
        grid_type=grid_type,
        resolution=doc['resolution'],
        orslv=doc['ocean'],
        skipland=bool(doc.get('skipland', False)),
        out_path=doc['out_path'],
        SG=SG,
        inputdir=doc.get('inputdir'),
        bcs_dir=doc.get('bcs_dir'),
        topo_root=doc.get('topo_root'),
        ncpus=doc.get('ncpus', 16),
    )
    return config

def get_script_head() :

  head =  """#!/bin/csh -x

#SBATCH --output={EXPDIR}/{TMP_DIR}/logs/{GRIDNAME}/{GRIDNAME}.log
#SBATCH --error={EXPDIR}/{TMP_DIR}/logs/{GRIDNAME}/{GRIDNAME}.err
#SBATCH --account={account}
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --job-name={GRIDNAME}.j
"""
  constraint = '#SBATCH --constraint="mil"'

  head = head + constraint + """
echo "-----------------------------"
echo "make_bcs starts date/time"
echo `date`
echo "-----------------------------"

cd {SCRATCH_DIR}

if( ! -d bin ) then
  /bin/ln -s {bin_dir}
endif

source bin/g5_modules
module load nco
setenv MASKFILE {MASKFILE}
setenv MAKE_BCS_INPUT_DIR {MAKE_BCS_INPUT_DIR}
limit stacksize unlimited

if( ! -d geometry ) then
  mkdir -p geometry land/shared landice/shared til rst data/MOM5 data/MOM6 clsm/plots
endif
"""
  return head

def get_change_til_file(grid_type):
  script = ""

  if grid_type == "Stretched_CS" or grid_type == "Cubed-Sphere" :

       script = """

cd geometry/{GRIDNAME}/
if( {TRIPOL_OCEAN} == True ) then
  sed -i 's/{OCEAN_VERSION}{DATENAME}{IMO}x{POLENAME}{JMO}-Pfafstetter/PE{imo}x{jmo}-{OCEAN_VERSION}/g' {GRIDNAME}{RS}.til
  sed -i 's/CF{NC}x6C/PE{nc}x{nc6}-CF/g' {GRIDNAME}{RS}.til
  ncatted -a Grid_Name,global,o,c,'PE{nc}x{nc6}-CF' {GRIDNAME}{RS}.nc4
  ncatted -a Grid_ocn_Name,global,o,c,'PE{imo}x{jmo}-{OCEAN_VERSION}' {GRIDNAME}{RS}.nc4
endif
if( {CUBED_SPHERE_OCEAN} == True ) then
  sed -i 's/{DATENAME}{IMO}x{POLENAME}{JMO}-Pfafstetter/OC{nc}x{nc6}-CF/g' {GRIDNAME}{RS}.til
  sed -i 's/CF{NC}x6C{SGNAME}/PE{nc}x{nc6}-CF/g' {GRIDNAME}{RS}.til
  ncatted -a Grid_Name,global,o,c,'PE{nc}x{nc6}-CF' {GRIDNAME}{RS}.nc4
  ncatted -a Grid_ocn_Name,global,o,c,'OC{nc}x{nc6}-CF' {GRIDNAME}{RS}.nc4
endif
if( {LATLON_OCEAN} == True ) then
  sed -i 's/{DATENAME}{IMO}x{POLENAME}{JMO}-Pfafstetter/PE{imo}x{jmo}-{DATENAME}/g' {GRIDNAME}{RS}.til
  sed -i 's/CF{NC}x6C{SGNAME}/PE{nc}x{nc6}-CF/g' {GRIDNAME}{RS}.til
  ncatted -a Grid_Name,global,o,c,'PE{nc}x{nc6}-CF' {GRIDNAME}{RS}.nc4
  ncatted -a Grid_ocn_Name,global,o,c,'PE{imo}x{jmo}-{DATENAME}' {GRIDNAME}{RS}.nc4
endif
cd ../../

"""
  if grid_type == "Lat-Lon" :

     script = """
cd geometry/{GRIDNAME}/
sed -i 's/{DATENAME}{IMO}x{POLENAME}{JMO}-Pfafstetter/PE{imo}x{jmo}-{DATENAME}/g' {GRIDNAME}{RS}.til
sed -i 's/DC{IM}xPC{JM}/PC{im}x{jm}-DC/g' {GRIDNAME}{RS}.til
ncatted -a Grid_Name,global,o,c,'PC{im}x{jm}-DC' {GRIDNAME}{RS}.nc4
ncatted -a Grid_ocn_Name,global,o,c,'PE{imo}x{jmo}-{DATENAME}' {GRIDNAME}{RS}.nc4
cd ../../

"""
  return script

def get_script_mv(grid_type):

   mv_template = """

mkdir -p geometry/{GRIDNAME}
/bin/mv {GRIDNAME}.j geometry/{GRIDNAME}/.
/bin/cp til/{GRIDNAME}*.til geometry/{GRIDNAME}/.
/bin/cp til/{GRIDNAME}*.nc4 geometry/{GRIDNAME}/.
if( {TRIPOL_OCEAN} == True ) /bin/cp til/{GRIDNAME}{RS}.TRN geometry/{GRIDNAME}/.

/bin/mv rst til geometry/{GRIDNAME}/.

mkdir -p land/{GRIDNAME}/clsm

/bin/mv clsm/irrig.dat   land/{GRIDNAME}/irrigation_{RC}.dat
/bin/mv clsm/vegdyn.data land/{GRIDNAME}/vegdyn_{RC}.dat
/bin/mv clsm/nirdf.dat   land/{GRIDNAME}/nirdf_{RC}.dat
/bin/mv clsm/visdf.dat   land/{GRIDNAME}/visdf_{RC}.dat
/bin/mv clsm/lai.dat     land/{GRIDNAME}/lai_clim_{RC}.data
/bin/mv clsm/green.dat   land/{GRIDNAME}/green_clim_{RC}.data
/bin/mv clsm/lnfm.dat    land/{GRIDNAME}/lnfm_clim_{RC}.data
/bin/mv clsm/ndvi.dat    land/{GRIDNAME}/ndvi_clim_{RC}.data

# vegdyn_{RC}.dat file is nc4; for clarification, create link with proper file name extension
cd land/{GRIDNAME}
ln -s vegdyn_{RC}.dat vegdyn_{RC}.nc4
cd ../../

/bin/mv clsm/ar.new land/{GRIDNAME}/clsm/ 
/bin/mv clsm/bf.dat land/{GRIDNAME}/clsm/
/bin/mv clsm/ts.dat land/{GRIDNAME}/clsm/
/bin/mv clsm/catchment.def land/{GRIDNAME}/clsm/
/bin/mv clsm/cti_stats.dat land/{GRIDNAME}/clsm/
/bin/mv clsm/tau_param.dat land/{GRIDNAME}/clsm/
/bin/mv clsm/soil_param.dat land/{GRIDNAME}/clsm/
/bin/mv clsm/mosaic_veg_typs_fracs land/{GRIDNAME}/clsm/
/bin/mv clsm/soil_param.first land/{GRIDNAME}/clsm/
/bin/mv clsm/bad_sat_param.tiles land/{GRIDNAME}/clsm/
/bin/mv clsm/README land/{GRIDNAME}/clsm/
/bin/mv clsm/lai.* land/{GRIDNAME}/clsm/
/bin/mv clsm/AlbMap* land/{GRIDNAME}/clsm/
/bin/mv clsm/g5fmt land/{GRIDNAME}/clsm/
/bin/mv clsm/vegetation.hst2 land/{GRIDNAME}/clsm/
/bin/mv clsm/pfaf_fractions.dat land/{GRIDNAME}/clsm/
/bin/mv clsm/plots land/{GRIDNAME}/clsm/
/bin/mv clsm/CLM_veg_typs_fracs land/{GRIDNAME}/clsm/
/bin/mv clsm/Grid2Catch_TransferData.nc land/{GRIDNAME}/clsm/
/bin/mv clsm/CLM_NDep_SoilAlb_T2m land/{GRIDNAME}/clsm/
/bin/mv clsm/CLM4.5_abm_peatf_gdp_hdm_fc land/{GRIDNAME}/clsm/
/bin/mv clsm/catch_params.nc4 land/{GRIDNAME}/clsm/
/bin/mv clsm/catchcn_params.nc4 land/{GRIDNAME}/clsm/
/bin/mv clsm/country_and_state_code.data land/{GRIDNAME}/clsm/

"""
   mv_template = mv_template + get_change_til_file(grid_type)
   mv_template = mv_template + """

/bin/mv clsm/mkCatchParam.log ../logs/{GRIDNAME}/mkCatchParam.log

# move output into final directory tree (layout as of July 2023)

mkdir -p ../../geometry ../../land/shared ../../landice/shared ../../logs

echo "-----------------------------"
echo "make_bcs ends date/time"
echo `date`
echo "-----------------------------"

/bin/mv ../logs/{GRIDNAME}  ../../logs/.

/bin/mv geometry/{GRIDNAME} ../../geometry/.
/bin/mv land/{GRIDNAME}     ../../land/.

# cd out of and clean up the temporary directory

cd ../..

/bin/rm -r {TMP_DIR}

# if necessary, copy resolution-independent CO2 and route files from MAKE_BCS_INPUT_DIR to bcs dir

if(-f land/shared/CO2_MonthlyMean_DiurnalCycle.nc4) then
    echo "CO2_MonthlyMean_DiurnalCycle.nc4 already present in bcs dir."
else
    /bin/cp -p {MAKE_BCS_INPUT_DIR}/land/CO2/v1/CO2_MonthlyMean_DiurnalCycle.nc4 land/shared/CO2_MonthlyMean_DiurnalCycle.nc4
    echo "Successfully copied CO2_MonthlyMean_DiurnalCycle.nc4 to bcs dir."
endif

# copy ISSM files to bcs dir
/bin/cp -p /discover/nobackup/projects/gmao/bcs_shared/make_bcs_inputs/landice/issm/v1/ISSM_ME22565_N35646_AIS_GRIS/* landice/shared/
echo "Successfully copied ISSM binary and toolkits files to bcs dir."

if ( ! -d route ) mkdir -p route

if(-f route/route_parameters.nc ) then
    echo "route_parameters.nc already present in bcs dir."
else
    /bin/cp -p {MAKE_BCS_INPUT_DIR}/route/routing_model/v1/route_parameters.nc route/route_parameters.nc
    echo "Successfully copied route_parameters.nc to bcs dir."
endif

"""

   if grid_type in ("Cubed-Sphere", "Stretched_CS"):
        mv_template = mv_template + """

# Link (atm) TOPO into this BCS directory based on bcs_version (only needed if grid_type is [stretched] cube-sphere)
set topo_version = {TOPO_VERSION}

if ( ! -d TOPO ) mkdir -p TOPO
echo $topo_version >! TOPO/TOPO_version_info

set topo_dir  = CF{NC}x6C{SGNAME}     # e.g., CF0024x6C or CF0540x6C-SG001
set topo_root = {TOPO_ROOT}
set topo_src  = $topo_root/$topo_version/$topo_dir

if ( -e TOPO/$topo_dir ) then
    echo "TOPO/$topo_dir already exists; not relinking."
else if ( -d $topo_src ) then
    /bin/ln -s $topo_src TOPO/$topo_dir
    echo "Linked TOPO/$topo_dir -> $topo_src"
else
    echo "WARNING: TOPO source not found: $topo_src"
endif

"""

   mv_template = mv_template + """

# adjust permissions (for all grid types)
chmod +rX -R geometry land logs route landice

"""
   return mv_template

def check_script(expdir, script):

  if glob.glob(os.path.join(expdir, '**', script), recursive=True):
       print("-------------------------------------------------------------------")
       print("                 Abort:                                            ")
       print(" This BCS run is configured to create output that already exists:  ")
       print(expdir, ' has this grid ', script)
       print(" Please delete run dir and same resolution BCS files and resubmit. ")
       print("-------------------------------------------------------------------")
       exit()

