import argparse
from bitsea.utilities.argparse_types import existing_file_path
from pathlib import Path
import netCDF4 as nc
from bitsea.commons.mask import Mask


def argument():
    parser = argparse.ArgumentParser(description = '''
   Generates bfmmask file from meshmask.
    ''')
    parser.add_argument(   '--outfile', '-o',
                                type = Path,
                                required = True,
                                help = 'Output file of the generated bfmmask'
                                )

    parser.add_argument(   '--maskfile','-m',
                                type = existing_file_path,
                                required = False,
                                default = "/g100_work/OGS_test2528/V13C/QUID/SETUP/PREPROC/MASK/OGS/meshmask.nc",
                                help = 'Path of the mask file'
                                )

    return parser.parse_args()

args = argument()


meshmask = Mask.from_file(args.maskfile)
(jpk, jpj, jpi) = meshmask.shape
out = nc.Dataset(args.outfile, 'w')

out.createDimension("x", jpi);
out.createDimension("y", jpj);
out.createDimension("z", jpk);

ncvar = out.createVariable("bfmmask", 'b', ("z", "y", "x"))
ncvar[:] = meshmask.mask
out.close()
