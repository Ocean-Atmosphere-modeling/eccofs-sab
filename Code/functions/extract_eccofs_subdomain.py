import xarray as xr
import os
import argparse

def ext_eccofs_subdomain(infile, outfile, filetype, xmin, xmax, emin, emax, decimate=False, fnum=None):
    """
    Spatially subset ROMS ECCOFS files for sub-domain applications.
    
    Parameters:
    -----------
    infile : str
        Path to the input NetCDF file.
    outfile : str
        Path to the output NetCDF file.
    filetype : str
        'grdfile', 'tidfile', 'inifile', or 'clmfile'.
    xmin, xmax, emin, emax : int
        Starting and ending xi and eta indices for the RHO points grid.
    decimate : bool
        If True, decimates the grid by dividing the limits by 2.
    fnum : str or int, optional
        Part of the 3-D file name (used primarily for record keeping or print statements).
    """
    
    valid_filetypes = ['grdfile', 'tidfile', 'inifile', 'clmfile']
    if filetype not in valid_filetypes:
        raise ValueError(f"filetype must be one of {valid_filetypes}")

    # 1. Handle Grid Decimation
    if decimate:
        xmin //= 2
        xmax //= 2
        emin //= 2
        emax //= 2

    # 2. Open Dataset
    print(f"Reading from ...\n{infile}")
    ds = xr.open_dataset(infile)

    # 3. Calculate dimension limits
    xmaxu = xmax - 1
    emaxv = emax - 1
    
    slices = {
        'xi_rho': slice(xmin, xmax + 1),
        'eta_rho': slice(emin, emax + 1),
        'xi_u': slice(xmin, xmaxu + 1),
        'eta_u': slice(emin, emax + 1),
        'xi_v': slice(xmin, xmax + 1),
        'eta_v': slice(emin, emaxv + 1),
        'xi_psi': slice(xmin, xmaxu + 1),
        'eta_psi': slice(emin, emaxv + 1)
    }

    # 4. Build constraint dictionary based on available dimensions
    subset_dict = {dim: slc for dim, slc in slices.items() if dim in ds.dims}
    ds_sub = ds.isel(**subset_dict)

    # 5. Apply filetype-specific variable and time constraints
    type_attr = "UNKNOWN"
    
    # Variables to keep for both initial and climatology 3D files
    vars_to_keep_3d = [
        'temp', 'salt', 'u', 'v', 'w', 'ubar', 'vbar', 'zeta', 
        'AKs', 'AKt', 'spherical', 'f', 'angle', 'pm', 'pn', 
        'mask_rho', 'mask_u', 'mask_v', 'mask_psi', 'ocean_time',
        'Vtransform', 'Vstretching', 'theta_b', 'theta_s', 'Tcline', 'N',
        'h','hc', 's_rho', 's_w', 'Cs_r', 'Cs_w'
    ]
    
    if filetype == 'grdfile':
        print("Subsetting grid file")
        type_attr = "GRID file"
        
    elif filetype == 'tidfile':
        print("Subsetting tide file")
        type_attr = "TIDES file"
        
    elif filetype == 'inifile':
        print("Subsetting 3-D file for initial conditions (one time record)")
        # Isolate the first time record
        if 'ocean_time' in ds_sub.dims:
            ds_sub = ds_sub.isel(ocean_time=[0]) 
            
        # Filter for specific variables
        vars_in_ds = [v for v in vars_to_keep_3d if v in ds_sub.variables]
        ds_sub = ds_sub[vars_in_ds]
        type_attr = "INITIAL file"
        
    elif filetype == 'clmfile':
        print("Subsetting 3-D file for clm/nud conditions (all time records)")
        # Keep all time records, but filter out bloated unnecessary variables
        vars_in_ds = [v for v in vars_to_keep_3d if v in ds_sub.variables]
        ds_sub = ds_sub[vars_in_ds]
        type_attr = "CLIMATOLOGY file"

    # 6. Inject Metadata Attributes
    print(f"Writing to ...\n{outfile}")
    
    title_str = (f"Extracted from East Coast Community Ocean Forecast System (ECCOFS) "
                 f"3-km forecast grid {infile} using python wrapper script")
    ds_sub.attrs['title'] = title_str
    
    decimate_str = " with factor of 2 decimation" if decimate else ""
    subdomain_str = f"Subdomain limits in ECCOFS xi={xmin},{xmax}, eta={emin},{emax}{decimate_str}"
    
    ds_sub.attrs['subdomain'] = subdomain_str
    ds_sub.attrs['type'] = type_attr

    # 7. Save out to NetCDF
    ds_sub.to_netcdf(outfile, mode='w', format='NETCDF4')
    ds.close()
    ds_sub.close()
    
    print("Done.\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Spatially subset ROMS ECCOFS files for sub-domain applications.")
    
    # Define positional arguments
    parser.add_argument("infile", type=str, help="Path to the input NetCDF file")
    parser.add_argument("outfile", type=str, help="Path to the output NetCDF file")
    parser.add_argument("filetype", type=str, choices=['grdfile', 'tidfile', 'inifile', 'clmfile'], help="Type of file being processed")
    parser.add_argument("xmin", type=int, help="Starting xi index")
    parser.add_argument("xmax", type=int, help="Ending xi index")
    parser.add_argument("emin", type=int, help="Starting eta index")
    parser.add_argument("emax", type=int, help="Ending eta index")
    
    # Define optional arguments
    parser.add_argument("--decimate", action="store_true", help="Include this flag to decimate the grid by dividing limits by 2")
    parser.add_argument("--fnum", type=str, default=None, help="Part of the 3-D file name")

    args = parser.parse_args()

    # Call the function with parsed arguments
    ext_eccofs_subdomain(
        infile=args.infile, 
        outfile=args.outfile, 
        filetype=args.filetype, 
        xmin=args.xmin, 
        xmax=args.xmax, 
        emin=args.emin, 
        emax=args.emax,
        decimate=args.decimate,
        fnum=args.fnum
    )