from bitsea.commons.mask import Mask
import numpy as np
from bitsea.commons.submask import SubMask
from IC import RSTwriter, smoother
from bitsea.commons import density
from bitsea.commons import netcdf4
from pathlib import Path
from bitsea.basins import V2 as OGS
from bitsea.basins.basin import SimplePolygonalBasin

from bitsea.basins.region import Rectangle

# override the Alboran Sea definition in V2 with a rectangle with ends with Atlantic basin at -6.0 lon
alb = Rectangle(lonmin=-6.0, lonmax=-1.0, latmin=32.0, latmax=40.0)
OGS.alb = SimplePolygonalBasin('alb', alb, 'Alboran Sea')
OGS.med.basin_list[0] = OGS.alb
OGS.Pred.basin_list[0] = OGS.alb


MEDBGCINS_DIR = Path("/g100_scratch/userexternal/vdibiagi/ICs_for_RAN24_2027/toCarolina/FINAL")
WOA_DIR = Path("/g100_work/OGS_test2528/Benchmark/SETUP/PREPROC/BC/inputs/")
OUTDIR = Path("/g100_scratch/userexternal/gbolzon0/RA_24/wrkdir/")
GLODAP_BC_DIR= Path("/g100_work/OGS_test2528/RA_24_2027/SETUP/BC/")

maskfile="/g100_work/OGS_test2528/RA_24_2027/SETUP/MASK/OGS/meshmask.nc"
maskfile_CMCC="/g100_work/OGS_test2528/RA_24_2027/SETUP/MASK/CMCC/meshmask_CMCC.nc"
filename="/g100_work/OGS_test2528/RA_24_2027/SETUP/FORCINGS/READY_FOR_MODEL/T_1995_01.nc"
date="19950101-00:00:00"

TheMask = Mask.from_file(maskfile)
IngvMask= Mask.from_file(maskfile_CMCC)

jpk, jpj, jpi = TheMask.shape
JPK, JPJ, JPI = IngvMask.shape
rho =density.get_density(filename, IngvMask)
rho=rho[:jpk,:,JPI-jpi:]

#VARLIST=['N1p','N3n','O2o','N5s','O3h','O3c']
#VARLIST=['N1p','N3n','O2o','N5s']
def get_nut_climatology(varname):
    medbgcins_climfile=MEDBGCINS_DIR / f"{varname}.nc"
    woaclim_file=WOA_DIR / f"{varname}.nc"
    CLIM_17=np.zeros((17,125), np.float32)
    CLIM_17[:16,:]=netcdf4.readfile(medbgcins_climfile,varname)
    CLIM_17[-1,:] = netcdf4.readfile(woaclim_file,varname)
    return CLIM_17

def get_carb_climatology(varname):
    Carb_dict={'O3h':'ALK','O3c':'DIC'}
    medbgcins_climfile=MEDBGCINS_DIR / f"{Carb_dict[varname]}.nc"
    CLIM_16=np.zeros((16,125), np.float32)
    CLIM_16[:,:]=netcdf4.readfile(medbgcins_climfile,Carb_dict[varname])
    return CLIM_16


# then 3D arrays generation ---------
for varname in ['N1p','N3n','O2o','N5s']:
    outfile = OUTDIR / f"RST.{date}.{varname}.nc"
    print(outfile)
    RST = np.zeros((jpk,jpj,jpi),np.double)
    for isub, sub in enumerate(OGS.Pred):
        p = get_nut_climatology(varname)[isub,:]
        S =SubMask(sub, TheMask)
        for k in range(jpk):
            submask = S.mask[k,:,:]
            V = RST[k,:,:]
            V[submask] =p[k]
    print("smoother")
    RST_s = smoother(TheMask, RST)
    print("writer")
    check = np.isnan(RST_s[TheMask.mask])
    print("number of nans: ", check.sum())
    RSTwriter(outfile, varname, RST_s, TheMask)

for varname in ['O3h','O3c']:
    outfile = OUTDIR / f"RST.{date}.{varname}.nc"
    print(outfile)
    RST = np.zeros((jpk,jpj,jpi),np.double)
    for isub, sub in enumerate(OGS.med):
        p = get_carb_climatology(varname)[isub,:]
        S =SubMask(sub, TheMask)
        for k in range(jpk):
            submask = S.mask[k,:,:]
            V = RST[k,:,:]
            V[submask] =p[k]
    # conversion with zeroes in Atlantic
    if varname == 'O3h':  RST = RST*rho/1000
    if varname == 'O3c':  RST = RST*rho*12/1000
    glodap_clim_file=GLODAP_BC_DIR / f"{varname}.nc"
    atlantic_profile=netcdf4.readfile(glodap_clim_file,varname)
    S =SubMask(OGS.atl, TheMask)
    for k in range(jpk):
        submask = S.mask[k,:,:]
        V = RST[k,:,:]
        V[submask] =atlantic_profile[k]


    print("smoother")
    RST_s = smoother(TheMask, RST)
    print("writer")
    check = np.isnan(RST_s[TheMask.mask])
    print("number of nans: ", check.sum())
    RSTwriter(outfile, varname, RST_s, TheMask)

