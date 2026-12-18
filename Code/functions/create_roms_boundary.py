#!/home/mjf354/miniconda3/envs/roms/bin/python3
import netCDF4 as nc

def create_roms_boundary(clm_filename, bdy_filename):
    """
    Produces a ROMS boundary forcing file from an input climatology file.
    Translates Matlab 1-based indexing to Python 0-based indexing (1 -> 0, end -> -1).
    """
    with nc.Dataset(clm_filename, 'r') as clm, nc.Dataset(bdy_filename, 'w', format='NETCDF4') as bdy:
        
        # 1. Define Dimensions[cite: 1, 2]
        bdy.createDimension('bry_time', None) 
        dims_to_copy = ['xi_rho', 'xi_u', 'xi_v', 'eta_rho', 'eta_u', 'eta_v', 's_rho', 's_w', 'tracer']
        for dim_name in dims_to_copy:
            if dim_name in clm.dimensions:
                bdy.createDimension(dim_name, len(clm.dimensions[dim_name]))
                
        # 2. Map Time Variable[cite: 1, 2]
        bry_time = bdy.createVariable('bry_time', 'f8', ('bry_time',))
        bry_time.units = clm.variables['ocean_time'].units
        bry_time[:] = clm.variables['ocean_time'][:]
        
        # Helper function to create boundary variables and copy attributes
        def create_and_fill(base_var, suffix, dims, data):
            bdy_var = bdy.createVariable(f"{base_var}_{suffix}", clm.variables[base_var].dtype, dims)
            bdy_var[:] = data
            # Copy attributes if needed
            for attr in clm.variables[base_var].ncattrs():
                if attr not in ['_FillValue']:
                    bdy_var.setncattr(attr, clm.variables[base_var].getncattr(attr))

        # 3. Map 2D Variables (zeta, ubar, vbar)[cite: 1, 2]
        # zeta
        create_and_fill('zeta', 'west', ('bry_time', 'eta_rho'), clm['zeta'][:, :, 0])
        create_and_fill('zeta', 'east', ('bry_time', 'eta_rho'), clm['zeta'][:, :, -1])
        create_and_fill('zeta', 'south', ('bry_time', 'xi_rho'), clm['zeta'][:, 0, :])
        create_and_fill('zeta', 'north', ('bry_time', 'xi_rho'), clm['zeta'][:, -1, :])
        
        # ubar
        create_and_fill('ubar', 'west', ('bry_time', 'eta_u'), clm['ubar'][:, :, 0])
        create_and_fill('ubar', 'east', ('bry_time', 'eta_u'), clm['ubar'][:, :, -1])
        create_and_fill('ubar', 'south', ('bry_time', 'xi_u'), clm['ubar'][:, 0, :])
        create_and_fill('ubar', 'north', ('bry_time', 'xi_u'), clm['ubar'][:, -1, :])

        # vbar
        create_and_fill('vbar', 'west', ('bry_time', 'eta_v'), clm['vbar'][:, :, 0])
        create_and_fill('vbar', 'east', ('bry_time', 'eta_v'), clm['vbar'][:, :, -1])
        create_and_fill('vbar', 'south', ('bry_time', 'xi_v'), clm['vbar'][:, 0, :])
        create_and_fill('vbar', 'north', ('bry_time', 'xi_v'), clm['vbar'][:, -1, :])

        # 4. Map 3D Variables (temp, salt, u, v)[cite: 1, 2]
        # temp
        create_and_fill('temp', 'west', ('bry_time', 's_rho', 'eta_rho'), clm['temp'][:, :, :, 0])
        create_and_fill('temp', 'east', ('bry_time', 's_rho', 'eta_rho'), clm['temp'][:, :, :, -1])
        create_and_fill('temp', 'south', ('bry_time', 's_rho', 'xi_rho'), clm['temp'][:, :, 0, :])
        create_and_fill('temp', 'north', ('bry_time', 's_rho', 'xi_rho'), clm['temp'][:, :, -1, :])

        # salt
        create_and_fill('salt', 'west', ('bry_time', 's_rho', 'eta_rho'), clm['salt'][:, :, :, 0])
        create_and_fill('salt', 'east', ('bry_time', 's_rho', 'eta_rho'), clm['salt'][:, :, :, -1])
        create_and_fill('salt', 'south', ('bry_time', 's_rho', 'xi_rho'), clm['salt'][:, :, 0, :])
        create_and_fill('salt', 'north', ('bry_time', 's_rho', 'xi_rho'), clm['salt'][:, :, -1, :])

        # u
        create_and_fill('u', 'west', ('bry_time', 's_rho', 'eta_u'), clm['u'][:, :, :, 0])
        create_and_fill('u', 'east', ('bry_time', 's_rho', 'eta_u'), clm['u'][:, :, :, -1])
        create_and_fill('u', 'south', ('bry_time', 's_rho', 'xi_u'), clm['u'][:, :, 0, :])
        create_and_fill('u', 'north', ('bry_time', 's_rho', 'xi_u'), clm['u'][:, :, -1, :])

        # v
        create_and_fill('v', 'west', ('bry_time', 's_rho', 'eta_v'), clm['v'][:, :, :, 0])
        create_and_fill('v', 'east', ('bry_time', 's_rho', 'eta_v'), clm['v'][:, :, :, -1])
        create_and_fill('v', 'south', ('bry_time', 's_rho', 'xi_v'), clm['v'][:, :, 0, :])
        create_and_fill('v', 'north', ('bry_time', 's_rho', 'xi_v'), clm['v'][:, :, -1, :])
        
        # 5. Global Attributes[cite: 2]
        bdy.type = "BOUNDARY file"
        bdy.title = clm.title if hasattr(clm, 'title') else "ROMS Boundary Forcing"
        
# Example usage:
create_roms_boundary('clm_avg_pr3km_402x530_erin_2025-08-15_12.nc', 'bdy_avg_pr3km_402x530.nc')
