#!/usr/bin/env python3
#
# source install/bin/g5_modules

import os
from make_bcs_questionary import *
from make_bcs_shared import * 
from datetime import datetime
import subprocess

cube_template = """

ln -s {MAKE_BCS_INPUT_DIR}/ocean/MOM5/360x200 data/MOM5/360x200
ln -s {MAKE_BCS_INPUT_DIR}/ocean/MOM5/720x410 data/MOM5/720x410
ln -s {MAKE_BCS_INPUT_DIR}/ocean/MOM5/1440x1080 data/MOM5/1440x1080

if ( {TRIPOL_OCEAN} == True ) then
  set mom6v    = {mom6_bathy_version}
  set mom6root = {MAKE_BCS_INPUT_DIR}/ocean/MOM6/$mom6v
  set req      = {imo}x{jmo}

  if ( ! -d $mom6root/$req ) then
    echo "ERROR: MOM6/$mom6v/$req missing under {MAKE_BCS_INPUT_DIR}/ocean/MOM6"
    echo "       Selected via questionnaire '{lbcsv}' -> MOM6_BATHY_VERSION=$mom6v"
    exit 10
  endif

  if ( ! -d data/MOM6 ) mkdir -p data/MOM6
  if ( -e data/MOM6/$req ) /bin/rm -f data/MOM6/$req
  ln -s $mom6root/$req data/MOM6/$req
endif

ln -s {MAKE_BCS_INPUT_DIR}/ocean/MOM6/{mom6_bathy_version}/72x36 data/MOM6/72x36
ln -s {MAKE_BCS_INPUT_DIR}/ocean/MOM6/{mom6_bathy_version}/540x458 data/MOM6/540x458
ln -s {MAKE_BCS_INPUT_DIR}/ocean/MOM6/{mom6_bathy_version}/1440x1080 data/MOM6/1440x1080
ln -s {MAKE_BCS_INPUT_DIR}/ocean/MOM6/{mom6_bathy_version}/720x576 data/MOM6/720x576
ln -s {MAKE_BCS_INPUT_DIR}/ocean/MOM6/{mom6_bathy_version}/2880x2240 data/MOM6/2880x2240


if( -e CF{NC}x6C{SGNAME}_{DATENAME}{IMO}x{POLENAME}{JMO}.stdout ) /bin/rm -f CF{NC}x6C{SGNAME}_{DATENAME}{IMO}x{POLENAME}{JMO}.stdout

bin/mkCubeFVRaster.x -x {NX} -y {NY} {SGPARAM} {STRETCH} {NC} >/dev/null 
bin/mkLandRaster.x -x {NX} -y {NY} -v -t {NT}

if( {LATLON_OCEAN} == True ) then
    bin/mkLatLonRaster.x -x {NX} -y {NY} -b DE -p PE -t 0 {IMO} {JMO} >/dev/null
    bin/CombineRasters.x -f 0 -t {NT} DE{IMO}xPE{JMO} Pfafstetter >/dev/null
    bin/CombineRasters.x -t {NT} CF{NC}x6C{SGNAME} DE{IMO}xPE{JMO}-Pfafstetter
    setenv OMP_NUM_THREADS {NCPUS}
    if ( {SKIPLAND} != True ) bin/mkCatchParam.x -x {NX} -y {NY} -g CF{NC}x6C{SGNAME}_DE{IMO}xPE{JMO}-Pfafstetter -v {lbcsv}
    setenv OMP_NUM_THREADS 1
    chmod 755 bin/create_README.csh
    bin/create_README.csh
endif

if( {TRIPOL_OCEAN} == True ) then
    bin/mkMOMAquaRaster.x -x {NX} -y {NY} -w {OCEAN_VERSION} data/{MOM_VERSION}/{imo}x{jmo}/MAPL_Tripolar.nc > /dev/null
    /bin/cp til/Pfafstetter.til til/Pfafstetter-ORIG.til
    /bin/cp rst/Pfafstetter.rst rst/Pfafstetter-ORIG.rst
    bin/FillMomGrid.x -f 0 -g Pfafstetter-M {OCEAN_VERSION}{DATENAME}{IMO}x{POLENAME}{JMO} Pfafstetter data/{MOM_VERSION}/{imo}x{jmo}/MAPL_Tripolar.nc 
    /bin/mv til/Pfafstetter-M.til til/Pfafstetter.til
    /bin/mv rst/Pfafstetter-M.rst rst/Pfafstetter.rst
    bin/CombineRasters.x -f 0 -t {NT} {OCEAN_VERSION}{DATENAME}{IMO}x{POLENAME}{JMO} Pfafstetter >/dev/null
    bin/CombineRasters.x -t {NT} CF{NC}x6C{SGNAME} {OCEAN_VERSION}{DATENAME}{IMO}x{POLENAME}{JMO}-Pfafstetter
    bin/mk_runofftbl.x -g CF{NC}x6C{SGNAME}_{OCEAN_VERSION}{DATENAME}{IMO}x{POLENAME}{JMO}-Pfafstetter -v {lbcsv}

    if ({SKIPLAND} != True) then
      bin/mkCatchParam.x -x {NX} -y {NY} -g CF{NC}x6C{SGNAME}_{OCEAN_VERSION}{DATENAME}{IMO}x{POLENAME}{JMO}-Pfafstetter -v {lbcsv} -p no
      bin/ExtractBCsFromOrig.py {BCS_DIR}  {lbcsv} CF{NC}x6C{SGNAME} {OCEAN_VERSION}{DATENAME}{IMO}x{POLENAME}{JMO}
    endif
 
    chmod 755 bin/create_README.csh
    bin/create_README.csh
endif

if( {CUBED_SPHERE_OCEAN} == True ) then
    if ( {IS_STRETCHED} == True ) then
       bin/mkCubeFVRaster.x -x {NX} -y {NY} {STRETCH} {NC} >/dev/null 
    endif
    bin/CombineRasters.x -f 0 -t {NT} CF{NC}x6C Pfafstetter >/dev/null
    bin/CombineRasters.x -t {NT} {SGPARAM} CF{NC}x6C CF{NC}x6C-Pfafstetter
    setenv OMP_NUM_THREADS {NCPUS}
    if ({SKIPLAND} != True) bin/mkCatchParam.x -x {NX} -y {NY} -g CF{NC}x6C{SGNAME}_CF{NC}x6C-Pfafstetter -v {lbcsv}
    setenv OMP_NUM_THREADS 1
    chmod 755 bin/create_README.csh
    bin/create_README.csh
endif

"""
def make_bcs_cube(config):

  bin_dir = os.getcwd()
  if '/bin' not in bin_dir:
    print(" please run this program in installed bin directory")
    return
  grid_type  = config['grid_type']
  
  if grid_type not in ["Stretched_CS", "Cubed-Sphere"] :
     print('This should be a Cubed-Sphere or Stretched Cubed-Sphere (Stretched_CS) grid')
     return

  resolution = config['resolution']
  orslv      = config['orslvs']

  account = get_account()
  IMO = '%04d'%config['imo']
  JMO = '%04d'%config['jmo']
  NC  = '%04d'%config['im']
  imo = config['imo']
  jmo = config['jmo']
  nc  = config['im']
  nc6 = nc*6
  RC = str(nc)+'x'+str(nc6)

  IS_STRETCHED = False
  STRETCH = ""
  SG = ""
  SGNAME = ""
  SGPARAM = ""
  if 'Stretched_CS' in grid_type:
     IS_STRETCHED = True
     SG       = config['SG']
     if SG == 'SG001' :
        STRETCH  = '-F 2.5 -X -98.35 -Y 39.5' 
     if SG == 'SG002' :
        STRETCH  = '-F 3.0 -X -98.35 -Y 39.5'
     if SG == 'SG003' :
        STRETCH  = '-F 4.0 -X -98.35 -Y 39.5'
     SGNAME = '-'+''.join(SG)
     SGPARAM = '-s '+''.join(SG)


  DATENAME = config['DATENAME']
  POLENAME = config['POLENAME']
  OCEAN_VERSION = config['OCEAN_VERSION']
  SKIPLAND = config['skipland']
      
  GRIDNAME = 'CF'+NC+'x6C'+SGNAME+'_'+DATENAME+IMO+'x'+POLENAME+JMO

  if config['CUBED_SPHERE_OCEAN'] :
    DATENAME = 'CF'
    POLENAME = ''
    IMO = NC
    JMO = '6C'
    GRIDNAME   =  'CF'+ NC+'x6C'+SGNAME+'_CF'+NC+'x6C' 

  if config['TRIPOL_OCEAN'] :
      GRIDNAME = 'CF'+ NC+'x6C'+SGNAME+'_'+OCEAN_VERSION+IMO+'x'+JMO

  now   = datetime.now()
  tmp_dir =now.strftime("%Y%m%d%H%M%S") 
  tmp_dir=f"{resolution}_{orslv}_{tmp_dir}"
  expdir = config['expdir']
  scratch_dir = expdir+ tmp_dir+'/'+GRIDNAME+'.scratch/'
  log_dir     = expdir+'/'+tmp_dir+'/logs/'+ GRIDNAME
  bcjob       = scratch_dir+'/'+GRIDNAME+'.j'

  check_script(expdir, GRIDNAME+'.j')

  os.makedirs(scratch_dir)
  if not os.path.exists(log_dir):
    os.makedirs(log_dir)

  TOPO_VERSION       = topo_version_for_bcs(config['lbcsv'])
  MOM6_BATHY_VERSION = mom6_bathy_version_for_bcs(config['lbcsv'])

  # TOPO_ROOT is independent of 'inputdir': no Fortran executable in this
  # pipeline (mkCatchParam.x, mkLandRaster.x, mk_runofftbl.x, ...) ever reads
  # anything under atmosphere/TOPO -- the only consumer is the single `ln -s`
  # below, so a freshly generated/unarchived TOPO can be used here while
  # 'inputdir' keeps pointing at the real shared inputs for everything else.
  TOPO_ROOT = config.get('topo_root') or os.path.join(config['inputdir'], "atmosphere", "TOPO")

  # ---------- INPUT CHECKS (abort before sbatch) ----------
  # 1) TOPO must exist for this grid
  topo_dir = f"CF{NC}x6C{SGNAME}"              # CF0090x6C or CF0540x6C-SG001
  topo_src = os.path.join(TOPO_ROOT, TOPO_VERSION, topo_dir)
  if not os.path.isdir(topo_src):
      print(f"ABORT: Missing TOPO: {topo_src} "
            f"(LBCSV={config['lbcsv']} TOPO_VERSION={TOPO_VERSION})")
      return
  
  # 2) MOM6 bathymetry: strict, check ONLY the size used by this run
  if config["TRIPOL_OCEAN"]:
      req = f"{config['imo']}x{config['jmo']}"  # 540x458 or 1440x1080
      mom6_src = os.path.join(config['inputdir'], "ocean", "MOM6", MOM6_BATHY_VERSION, req)
      if not os.path.isdir(mom6_src):
          print(f"ABORT: Missing MOM6 bathymetry: {mom6_src} "
                f"(LBCSV={config['lbcsv']} MOM6={MOM6_BATHY_VERSION})")
          return

  msg = f"[make_bcs_cube] LBCSV={config['lbcsv']}  TOPO={TOPO_VERSION}  GRID={GRIDNAME}"
  
  if config["TRIPOL_OCEAN"]:
      msg = msg + f"  MOM6={MOM6_BATHY_VERSION}  REQ={config['imo']}x{config['jmo']}"
  
  print(msg)
  # -------------------------------------------------------------------

  script_template = get_script_head() + cube_template + get_script_mv(config['grid_type'])

  script_string = script_template.format(\
           account = account, \
           EXPDIR = config['expdir'], \
           TMP_DIR = tmp_dir, \
           GRIDNAME  = GRIDNAME, \
           SCRATCH_DIR = scratch_dir, \
           bin_dir = bin_dir, \
           MAKE_BCS_INPUT_DIR = config['inputdir'], \
           BCS_DIR  = config['bcs_dir'], \
           DATENAME = DATENAME, \
           POLENAME = POLENAME, \
           OCEAN_VERSION = OCEAN_VERSION, \
           SKIPLAND = SKIPLAND, \
           MOM_VERSION = config['MOM_VERSION'], \
           LATLON_OCEAN= config['LATLON_OCEAN'], \
           TRIPOL_OCEAN= config['TRIPOL_OCEAN'], \
           CUBED_SPHERE_OCEAN = config['CUBED_SPHERE_OCEAN'], \
           nc  = nc, \
           nc6 = nc6, \
           imo = config['imo'], \
           jmo = config['jmo'], \
           IRRIGTHRES = 2, \
           IMO = IMO, \
           JMO = JMO, \
           NC  = NC, \
           MASKFILE = config['MASKFILE'], \
           lbcsv    = config['lbcsv'], \
           NX = config['NX'], \
           NY = config['NY'], \
           NT = config['NT'], \
           RS = '-Pfafstetter',\
           RC = RC,\
           SG = SG,\
           STRETCH = STRETCH, \
           SGNAME  = SGNAME, \
           SGPARAM = SGPARAM, \
           TOPO_VERSION = TOPO_VERSION, \
           TOPO_ROOT = TOPO_ROOT, \
           mom6_bathy_version = MOM6_BATHY_VERSION, \
           IS_STRETCHED = IS_STRETCHED, \
           NCPUS = config['NCPUS'])           

  cube_job = open(bcjob,'wt')
  cube_job.write(script_string)
  cube_job.close()

  interactive = os.getenv('SLURM_JOB_ID', default = None)
  if ( interactive ) :
     if resolution in ['c1080' ,'c1536', 'c2160', 'c2880', 'c3072','c4230','c5760'] :
        exit("resolution is too high for interactive mode")
     print('interactive mode\n')
     ntasks = os.getenv('SLURM_NTASKS', default = None)
     if ( not ntasks):
        nnodes = int(os.getenv('SLURM_NNODES', default = '1'))
        ncpus  = int(os.getenv('SLURM_CPUS_ON_NODE', default = '28'))
        subprocess.call(['chmod', '755', bcjob])
        log_name = bcjob+'.log'
        print(bcjob+  '  1>' + log_name  + '  2>&1')
        os.system(bcjob + ' 1>' + log_name+ ' 2>&1')
  else:
    print("sbatch " + bcjob +"\n")
    out = subprocess.check_output(['sbatch', bcjob])
    jobid = str(int(out.split()[3]))
    print( "Submitted batch job " + jobid)
       
  print( "cd " + bin_dir)
  os.chdir(bin_dir)
 
  #print(stretched_script_string)

if __name__ == "__main__":

   answers = ask_questions()
   configs = get_configs_from_answers(answers)
   for config in configs:
       if config['grid_type'] in ["Stretched_CS", "Cubed-Sphere"]:
           make_bcs_cube(config)   
