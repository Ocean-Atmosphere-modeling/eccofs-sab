import numpy as np
from netCDF4 import Dataset

def subset_roms_rivers(input_file, output_file, grid_file, xmin, emin):
    """
    Subsets a ROMS river forcing file for a given subregion grid.
    """
    # 1. Load subregion grid dimensions and land/sea mask
    with Dataset(grid_file, "r") as grd:
        mask_rho = grd.variables["mask_rho"][:]
        Mp, Lp = mask_rho.shape

    # 2. Read parent river file positions and parameters
    with Dataset(input_file, "r") as src:
        xpos = src.variables["river_Xposition"][:]
        epos = src.variables["river_Eposition"][:]
        
        # Convert to local grid coordinate indices
        xposd = xpos - xmin
        eposd = epos - emin

        # Identify river sources falling within the subregion domain
        keep = np.where((xposd >= 0) & (xposd < Lp) & (eposd >= 0) & (eposd < Mp))[0]
        print(f"NumRivers in the subdomain: {len(keep)}")

        # Check for sources falling on land mask points
        selected_epos = eposd[keep].astype(int)
        selected_xpos = xposd[keep].astype(int)
        if np.any(mask_rho[selected_epos, selected_xpos] == 0):
            print("WARNING: Some river sources in the subdomain lie on land mask points.")

        # 3. Create the subsetted output NetCDF file
        with Dataset(output_file, "w", format="NETCDF4") as dst:
            # Copy dimensions (adjust 'river' dimension length to match kept sources)
            for dim_name, dim in src.dimensions.items():
                if dim_name == "river":
                    dst.createDimension(dim_name, len(keep))
                else:
                    dst.createDimension(
                        dim_name, len(dim) if not dim.isunlimited() else None
                    )

            # Copy global attributes
            for attr in src.ncattrs():
                dst.setncattr(attr, src.getncattr(attr))
            
            # Add subdomain tracking global attribute
            dst.setncattr(
                "subdomain",
                f"Extracted from {input_file} for subdomain {grid_file} using Python script (based on J. Wilkin workflow)"
            )

            # Copy variables and subset data along the 'river' dimension
            for var_name, var in src.variables.items():
                dims = var.dimensions
                fill_value = getattr(var, "_FillValue", None)
                
                out_var = dst.createVariable(
                    var_name, var.datatype, dims, fill_value=fill_value
                )
                
                # Copy variable attributes (excluding _FillValue which is handled in createVariable)
                attrs_to_copy = {k: var.getncattr(k) for k in var.ncattrs() if k != "_FillValue"}
                out_var.setncatts(attrs_to_copy)

                # Read parent variable data
                data = var[:]

                # Subset if 'river' dimension is present in the variable
                if "river" in dims:
                    # Construct dynamic slicing for multi-dimensional arrays containing 'river'
                    slc = [slice(None)] * data.ndim
                    for idx, d in enumerate(dims):
                        if d == "river":
                            slc[idx] = keep
                    
                    subset_data = data[tuple(slc)]

                    # Update position variables with local grid coordinates
                    if var_name == "river_Xposition":
                        subset_data = xposd[keep]
                    elif var_name == "river_Eposition":
                        subset_data = eposd[keep]

                    out_var[:] = subset_data
                else:
                    out_var[:] = data

            # Update specialized metadata and fields
            if "num_real_source" in dst.variables:
                river_ids = dst.variables["river"][:]
                dst.variables["num_real_source"][:] = len(np.unique(river_ids))

            if "river" in dst.variables:
                dst.variables["river"].setncatts(
                    {"subdomain": "values match numbering in the original ECCOFS river file"}
                )

    print(f"Successfully generated subset river file: {output_file}")

if __name__ == "__main__":
    # Example execution configuration (matching SAB/Dorian 3km grid setup)
    INPUT_RIVER_FILE = "ECCOFS_splitrivers_file_2025.nc"
    OUTPUT_RIVER_FILE = "test_pr_splitrivers_file_2025.nc"
    GRID_FILE = "grd_pr3km_402x530.nc"
    
    # Subdomain grid index offsets
    XMIN = 597
    EMIN = 89

    subset_roms_rivers(INPUT_RIVER_FILE, OUTPUT_RIVER_FILE, GRID_FILE, XMIN, EMIN)
