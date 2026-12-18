#!/usr/bin/env python3
"""
subset_eccofs: spatially subset ROMS ECCOFS files for a nested sub-domain and
build the companion forcing files (boundary, rivers, nudging).

Command line:
    python subset_eccofs.py --xmin 590 --xmax 998 --ymin 89 --ymax 618 \\
                            --date 20261130 --app_name pr [--forecast 1]

    --xmin/--xmax : first/last RHO-point index in the ROMS xi direction  (0-based, inclusive)
    --ymin/--ymax : first/last RHO-point index in the ROMS eta direction (0-based, inclusive)
    --date        : forecast start date, yyyymmdd
    --app_name    : name of the sub-domain application (used in output file names)
    --forecast    : 0 (default) = generate all files
                    1           = forecast only: skip the grid, tide and nudging files

Optional:
    --source   : where the ECCOFS files are read from (default: the NOAA ECCOFS bucket
                 https://noaa-nos-eccofs-pds.s3.amazonaws.com). A local folder with the
                 same grd/, inp/, his/, avg/, riv/ layout can be given instead.
    --out_dir  : parent folder for the output (default: the folder of this script)

Inputs read from <source> (remote files are read in place with HTTP byte-range
requests; only the sub-domain part of each file is downloaded):
    netCDF4/HDF5 files (avg, tide, river) via h5netcdf  -> needs: pip install h5netcdf h5py
    classic netCDF3 files (grid, his) via a built-in reader
    grd/grid_eccofs_3km_*.nc            -> grdfile
    inp/tides_tpxo_eccofs_3km_01.nc     -> tidfile   (subset of the TPXO tide file)
    his/eccofs_his_<date>_*.nc          -> inifile   (first record)
    avg/eccofs_avg_<date>_*.nc          -> clmfile   (ALL avg files, concatenated in time)
    riv/eccofs_riv_<date>.nc            -> river file

Outputs written to <out_dir>/eccofs_<app_name>_subset_files/:
    <app_name>_{grd,tid,nud}.nc               (static files, no date)
    <app_name>_{ini,clm,bdy,riv}_<date>.nc

It can also be called from Python:
    from subset_eccofs import subset_eccofs
    subset_eccofs(590, 998, 89, 618, "20261130", "pr", forecast=0)
"""
# imports
import argparse
from collections import OrderedDict
from datetime import datetime
import glob
import io
import os
from pathlib import Path
import struct
import time
from concurrent.futures import ThreadPoolExecutor
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

import netCDF4 as nc
from netCDF4 import Dataset
import numpy as np
from scipy.ndimage import uniform_filter
import xarray as xr

SCRIPT_DIR = Path(__file__).resolve().parent

# Tide file used for every application (subset spatially, no time dimension)
TIDE_FILE_NAME = "tides_tpxo_eccofs_3km_01.nc"

# Default data source: NOAA Open Data Dissemination bucket for ECCOFS
DEFAULT_SOURCE = "https://noaa-nos-eccofs-pds.s3.amazonaws.com"


# ---------------------------------------------------------------------------
# Data source (cloud bucket or local folder)
# ---------------------------------------------------------------------------
def is_remote(path) -> bool:
    return str(path).startswith(("http://", "https://"))


def grid_dims(path) -> dict:
    """Dimension sizes of a (local or remote) grid file."""
    if is_remote(path) and remote_is_netcdf3(path):
        return dict(RemoteNC3(path).dims)
    with open_nc(path) as g:
        return {k: len(d) for k, d in g.dimensions.items()}


def read_subset(path, varname: str, sel: dict) -> np.ndarray:
    """Read one variable of a (local or remote) file over a sub-domain selection."""
    if is_remote(path) and remote_is_netcdf3(path):
        return RemoteNC3(path).read(varname, sel)
    with open_nc(path) as d:
        v = d.variables[varname]
        return v[tuple(sel.get(dim, slice(None)) for dim in v.dimensions)]


def open_nc(path) -> Dataset:
    """
    Open a local or remote NetCDF file read-only (netCDF4.Dataset API).
    A remote file is downloaded into memory first, so use this only for small files
    (e.g. the river file); large files are read piecewise by _subset_one.
    """
    if is_remote(path):
        size = remote_size(str(path))
        if size > 500 * 2**20:
            raise ValueError(f"{path} is {size / 2**20:.0f} MB; too large to download into memory")
        buf = _http_range(str(path), 0, size)
        return Dataset(os.path.basename(str(path)), "r", memory=buf)
    return _retry(lambda: Dataset(str(path), "r"), f"opening {path}")


def remote_size(url: str) -> int:
    """Size in bytes of a remote file."""
    def get():
        req = urllib.request.Request(url, headers={"Range": "bytes=0-0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            cr = r.headers.get("Content-Range")
            if cr and "/" in cr:
                return int(cr.split("/")[-1])
            return int(r.headers["Content-Length"])
    return _retry(get, f"getting the size of {os.path.basename(url)}")


class RemoteFile(io.RawIOBase):
    """
    Read-only, seekable file object over HTTP byte-range requests, with a small
    block cache. Lets h5py/h5netcdf read netCDF4 (HDF5) files in the bucket without
    downloading them; only the HDF5 chunks overlapping the sub-domain are fetched.
    """
    def __init__(self, url: str, block_size: int = 1 * 2**20, max_blocks: int = 64):
        super().__init__()
        self.url, self.block_size, self.max_blocks = url, block_size, max_blocks
        self.size = remote_size(url)
        self.pos = 0
        self._cache = OrderedDict()
        self.nrequests = 0

    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos

    def seek(self, offset, whence=io.SEEK_SET):
        if whence == io.SEEK_SET:
            self.pos = offset
        elif whence == io.SEEK_CUR:
            self.pos += offset
        else:
            self.pos = self.size + offset
        return self.pos

    def _block(self, i):
        if i in self._cache:
            self._cache.move_to_end(i)
            return self._cache[i]
        start = i * self.block_size
        data = _http_range(self.url, start, min(self.block_size, self.size - start))
        self.nrequests += 1
        self._cache[i] = data
        if len(self._cache) > self.max_blocks:
            self._cache.popitem(last=False)
        return data

    def readinto(self, b):
        n = min(len(b), self.size - self.pos)
        if n <= 0:
            return 0
        if n > 256 * 1024:                   # data chunk: fetch exactly these bytes
            b[:n] = _http_range(self.url, self.pos, n)
            self.nrequests += 1
        else:                                # small read (HDF5 metadata): use the block cache
            out, p, end = bytearray(), self.pos, self.pos + n
            while p < end:
                i = p // self.block_size
                blk = self._block(i)
                o = p - i * self.block_size
                piece = blk[o:o + (end - p)]
                out += piece
                p += len(piece)
            b[:n] = out
        self.pos += n
        return n


def open_remote_netcdf4(url: str) -> xr.Dataset:
    """Open a remote netCDF4/HDF5 file lazily with h5netcdf over ranged requests."""
    try:
        import h5netcdf  # noqa: F401
        import h5py  # noqa: F401
    except ImportError:
        raise ImportError(
            "Reading netCDF4 files from the cloud needs the h5netcdf and h5py packages: "
            "pip install h5netcdf h5py   (or: conda install -c conda-forge h5netcdf h5py)"
        ) from None
    f = RemoteFile(url)
    return xr.open_dataset(f, engine="h5netcdf", decode_times=False)


def _retry(func, what: str, attempts: int = 4, wait: float = 5.0):
    for i in range(attempts):
        try:
            return func()
        except (OSError, RuntimeError) as e:
            if i == attempts - 1:
                raise
            print(f"  network/read error while {what}: {e} -- retrying in {wait:.0f} s")
            time.sleep(wait)
            wait *= 2


def _s3_list(bucket_url: str, prefix: str) -> list:
    """List object keys under a prefix in a public S3 bucket (ListObjectsV2, anonymous)."""
    keys, token = [], None
    while True:
        query = {"list-type": "2", "prefix": prefix}
        if token:
            query["continuation-token"] = token
        url = f"{bucket_url.rstrip('/')}/?{urllib.parse.urlencode(query)}"
        xml = _retry(lambda: urllib.request.urlopen(url, timeout=60).read(), f"listing {prefix}")
        root = ET.fromstring(xml)
        ns = {"s3": root.tag.split("}")[0].strip("{")} if root.tag.startswith("{") else {}
        find = (lambda e, t: e.findall(f"s3:{t}", ns)) if ns else (lambda e, t: e.findall(t))
        keys += [k.text for c in find(root, "Contents") for k in find(c, "Key")]
        truncated = [t.text for t in find(root, "IsTruncated")]
        nxt = [t.text for t in find(root, "NextContinuationToken")]
        if truncated and truncated[0] == "true" and nxt:
            token = nxt[0]
        else:
            return keys


def list_files(source, subdir: str, prefix: str) -> list:
    """All .nc files in <source>/<subdir>/ whose name starts with prefix (sorted)."""
    if is_remote(source):
        keys = _s3_list(str(source), f"{subdir}/{prefix}")
        return sorted(f"{str(source).rstrip('/')}/{k}" for k in keys if k.endswith(".nc"))
    return sorted(glob.glob(str(Path(source) / subdir / f"{prefix}*.nc")))


def find_files(source, subdir: str, prefix: str, what: str) -> list:
    files = list_files(source, subdir, prefix)
    if not files:
        raise FileNotFoundError(f"No {what} found in {str(source).rstrip('/')}/{subdir}/ matching '{prefix}*.nc'")
    return files


def _http_range(url: str, start: int, length: int) -> bytes:
    """GET bytes [start, start+length) of a URL."""
    def get():
        req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{start + length - 1}"})
        with urllib.request.urlopen(req, timeout=120) as r:
            data = r.read()
        if len(data) != length:
            raise OSError(f"short read from {url}: got {len(data)} of {length} bytes")
        return data
    return _retry(get, f"downloading bytes {start}-{start + length - 1} of {os.path.basename(url)}")


def remote_is_netcdf3(url: str) -> bool:
    """True if a remote file is classic netCDF3 (CDF-1/CDF-2), False if netCDF4/HDF5."""
    return _http_range(url, 0, 4)[:3] == b"CDF"


class RemoteNC3:
    """
    Minimal reader for classic netCDF3 files on a web server / S3 bucket.

    netCDF-C reads netCDF3 files over HTTP in 16 KB blocks, which needs tens of
    thousands of requests for one ECCOFS history file. This reader parses the
    header itself and downloads each 2-D band (sub-domain eta rows x all xi) of a
    variable with a single ranged request, several requests at a time.
    """
    _TYPES = {1: ">i1", 2: "S1", 3: ">i2", 4: ">i4", 5: ">f4", 6: ">f8"}

    def __init__(self, url: str, nthreads: int = 8):
        self.url = url
        self.nthreads = nthreads
        size = 1 << 20
        while True:
            self._buf = _http_range(url, 0, size)
            try:
                self._parse()
                break
            except (IndexError, struct.error):
                size *= 4          # header larger than what was read
                if size > 1 << 28:
                    raise
        del self._buf

    # --- header parsing (netCDF classic format specification) ---
    def _u32(self):
        v = struct.unpack(">I", self._buf[self._p:self._p + 4])[0]; self._p += 4; return v

    def _off(self):
        if self._version == 1:
            return self._u32()
        v = struct.unpack(">Q", self._buf[self._p:self._p + 8])[0]; self._p += 8; return v

    def _name(self):
        n = self._u32(); s = self._buf[self._p:self._p + n].decode("utf-8")
        self._p += (n + 3) // 4 * 4; return s

    def _attrs(self):
        tag, n = self._u32(), self._u32()
        out = {}
        for _ in range(n if tag == 0x0C else 0):
            name, t, nel = self._name(), self._u32(), self._u32()
            dt = np.dtype(self._TYPES[t])
            raw = self._buf[self._p:self._p + nel * dt.itemsize]
            self._p += (nel * dt.itemsize + 3) // 4 * 4
            if t == 2:
                out[name] = raw.decode("utf-8", errors="replace").rstrip("\x00")
            else:
                val = np.frombuffer(raw, dt).astype(dt.newbyteorder("="))
                out[name] = val[0] if nel == 1 else val
        return out

    def _parse(self):
        if self._buf[:3] != b"CDF" or self._buf[3] not in (1, 2):
            raise ValueError(f"{self.url} is not a CDF-1/CDF-2 netCDF3 file")
        self._version = self._buf[3]
        self._p = 4
        self.numrecs = self._u32()
        tag, n = self._u32(), self._u32()
        self.dims, self.unlimited = {}, None
        for _ in range(n if tag == 0x0A else 0):
            name, length = self._name(), self._u32()
            if length == 0:
                self.unlimited, length = name, self.numrecs
            self.dims[name] = length
        dimnames = list(self.dims)
        self.attrs = self._attrs()
        tag, n = self._u32(), self._u32()
        self.vars = {}
        for _ in range(n if tag == 0x0B else 0):
            name = self._name()
            dims = tuple(dimnames[self._u32()] for _ in range(self._u32()))
            attrs = self._attrs()
            t, vsize, begin = self._u32(), self._u32(), self._off()
            self.vars[name] = dict(dims=dims, attrs=attrs, dtype=np.dtype(self._TYPES[t]),
                                   vsize=vsize, begin=begin,
                                   is_rec=bool(dims) and dims[0] == self.unlimited)
        rec = [v for v in self.vars.values() if v["is_rec"]]
        if len(rec) == 1:
            v = rec[0]
            self.recsize = int(np.prod([self.dims[d] for d in v["dims"][1:]])) * v["dtype"].itemsize
        else:
            self.recsize = sum(v["vsize"] for v in rec)

    # --- data access ---
    def read(self, name: str, sel: dict) -> np.ndarray:
        """
        Read variable `name`; sel maps dimension name -> slice (dims not in sel are
        read whole). Returns a native-endian numpy array.
        """
        v = self.vars[name]
        dims, dt = v["dims"], v["dtype"]
        shape = [self.dims[d] for d in dims]
        sl = [sel.get(d, slice(None)).indices(n) for d, n in zip(dims, shape)]
        sl = [slice(a, b) for a, b, _ in sl]

        # The last (up to) two non-record dims (normally eta, xi) form one block
        # per leading index; within a block the selected eta rows across all xi
        # are contiguous, so each block is fetched with one ranged request.
        ncore = len(dims) - (1 if v["is_rec"] else 0)
        nlast = min(2, ncore)
        nlead = len(dims) - nlast
        lead_shape_full = shape[:nlead]
        blk_shape = shape[nlead:]
        blk = int(np.prod(blk_shape)) if blk_shape else 1
        if nlast == 2:
            r0, r1, ncol = sl[-2].start, sl[-2].stop, blk_shape[1]
        else:                       # 0 or 1 block dims: read the block whole
            r0, r1, ncol = 0, blk, 1
        rows = max(r1 - r0, 0)
        lead_shape = [s.stop - s.start for s in sl[:nlead]]

        def offset(idx):
            idx = [s.start + i for s, i in zip(sl, idx)]
            if v["is_rec"]:
                base = v["begin"] + idx[0] * self.recsize
                inner = int(np.ravel_multi_index(idx[1:], lead_shape_full[1:])) if nlead > 1 else 0
            else:
                base = v["begin"]
                inner = int(np.ravel_multi_index(idx, lead_shape_full)) if nlead else 0
            return base + (inner * blk + r0 * ncol) * dt.itemsize

        nbytes = rows * ncol * dt.itemsize
        lead_idx = list(np.ndindex(*lead_shape))
        if nbytes == 0 or not lead_idx:
            out = np.empty([0], dt)
        elif len(lead_idx) == 1:
            out = np.frombuffer(_http_range(self.url, offset(lead_idx[0]), nbytes), dt)
        else:
            with ThreadPoolExecutor(self.nthreads) as ex:
                parts = list(ex.map(lambda i: _http_range(self.url, offset(i), nbytes), lead_idx))
            out = np.frombuffer(b"".join(parts), dt)

        if nlast == 2:
            out = out.reshape(lead_shape + [rows, ncol])[..., sl[-1]]
        elif nlast == 1:
            out = out.reshape(lead_shape + blk_shape)[..., sl[-1]]
        else:
            out = out.reshape(lead_shape)
        return out if dt.kind == "S" else out.astype(dt.newbyteorder("="))

    def subset_dataset(self, sel: dict, keep_vars=None) -> xr.Dataset:
        """Sub-domain xarray Dataset, decoded like xr.open_dataset(decode_times=False)."""
        if keep_vars is not None:
            # also keep the coordinate variables (lon_*, lat_*, ...) the kept variables
            # point to, as xr.open_dataset does
            keep_vars = set(keep_vars)
            for n in list(keep_vars):
                if n in self.vars:
                    keep_vars |= set(str(self.vars[n]["attrs"].get("coordinates", "")).split())
        names = [n for n in self.vars if keep_vars is None or n in keep_vars]
        data = {}
        for n in names:
            v = self.vars[n]
            attrs = dict(v["attrs"])
            data[n] = xr.Variable(v["dims"], self.read(n, sel), attrs=attrs)
        ds = xr.Dataset(data, attrs=dict(self.attrs))
        return xr.decode_cf(ds, decode_times=False)


# ---------------------------------------------------------------------------
# Sub-domain definitions (0-based, inclusive RHO-point indices)
# ---------------------------------------------------------------------------
def make_bounds(xmin: int, xmax: int, ymin: int, ymax: int) -> dict:
    """
    RHO-point index limits of the sub-domain (0-based, inclusive).
    x -> ROMS xi direction (xi_rho), y -> ROMS eta direction (eta_rho).
    """
    xmin, xmax, ymin, ymax = int(xmin), int(xmax), int(ymin), int(ymax)
    if xmin < 0 or ymin < 0 or xmin >= xmax or ymin >= ymax:
        raise ValueError(
            f"Invalid subdomain bounds: xi=({xmin}, {xmax}), eta=({ymin}, {ymax}); "
            "need 0 <= min < max"
        )
    return dict(xmin=xmin, xmax=xmax, emin=ymin, emax=ymax)


def get_slices(bounds: dict) -> dict:
    """Index slices for every staggered Arakawa C-grid dimension."""
    xmin, xmax, emin, emax = bounds["xmin"], bounds["xmax"], bounds["emin"], bounds["emax"]
    xmaxu = xmax - 1
    emaxv = emax - 1
    return {
        "xi_rho": slice(xmin, xmax + 1),
        "eta_rho": slice(emin, emax + 1),
        "xi_u": slice(xmin, xmaxu + 1),
        "eta_u": slice(emin, emax + 1),
        "xi_v": slice(xmin, xmax + 1),
        "eta_v": slice(emin, emaxv + 1),
        "xi_psi": slice(xmin, xmaxu + 1),
        "eta_psi": slice(emin, emaxv + 1),
    }


# ---------------------------------------------------------------------------
# Boundary file from climatology file
# ---------------------------------------------------------------------------
def create_roms_boundary(clm_filename, bdy_filename):
    """
    Produces a ROMS boundary forcing file from an input climatology file.
    Translates Matlab 1-based indexing to Python 0-based indexing (1 -> 0, end -> -1).
    """
    with nc.Dataset(clm_filename, 'r') as clm, nc.Dataset(bdy_filename, 'w', format='NETCDF4') as bdy:

        # 1. Define Dimensions
        bdy.createDimension('bry_time', None)
        dims_to_copy = ['xi_rho', 'xi_u', 'xi_v', 'eta_rho', 'eta_u', 'eta_v', 's_rho', 's_w', 'tracer']
        for dim_name in dims_to_copy:
            if dim_name in clm.dimensions:
                bdy.createDimension(dim_name, len(clm.dimensions[dim_name]))

        # 2. Map Time Variable
        bry_time = bdy.createVariable('bry_time', 'f8', ('bry_time',))
        bry_time.units = clm.variables['ocean_time'].units
        bry_time[:] = clm.variables['ocean_time'][:]

        # Helper function to create boundary variables and copy attributes
        def create_and_fill(base_var, suffix, dims, data):
            bdy_var = bdy.createVariable(f"{base_var}_{suffix}", clm.variables[base_var].dtype, dims)
            bdy_var[:] = data
            for attr in clm.variables[base_var].ncattrs():
                if attr not in ['_FillValue']:
                    bdy_var.setncattr(attr, clm.variables[base_var].getncattr(attr))

        # 3. 2D variables
        for var, eta, xi in (('zeta', 'eta_rho', 'xi_rho'), ('ubar', 'eta_u', 'xi_u'), ('vbar', 'eta_v', 'xi_v')):
            create_and_fill(var, 'west', ('bry_time', eta), clm[var][:, :, 0])
            create_and_fill(var, 'east', ('bry_time', eta), clm[var][:, :, -1])
            create_and_fill(var, 'south', ('bry_time', xi), clm[var][:, 0, :])
            create_and_fill(var, 'north', ('bry_time', xi), clm[var][:, -1, :])

        # 4. 3D variables
        for var, eta, xi in (('temp', 'eta_rho', 'xi_rho'), ('salt', 'eta_rho', 'xi_rho'),
                             ('u', 'eta_u', 'xi_u'), ('v', 'eta_v', 'xi_v')):
            create_and_fill(var, 'west', ('bry_time', 's_rho', eta), clm[var][:, :, :, 0])
            create_and_fill(var, 'east', ('bry_time', 's_rho', eta), clm[var][:, :, :, -1])
            create_and_fill(var, 'south', ('bry_time', 's_rho', xi), clm[var][:, :, 0, :])
            create_and_fill(var, 'north', ('bry_time', 's_rho', xi), clm[var][:, :, -1, :])

        # 5. Global Attributes
        bdy.type = "BOUNDARY file"
        bdy.title = clm.title if hasattr(clm, 'title') else "ROMS Boundary Forcing"
        bdy.source = f"Built from climatology file {clm_filename}"

    print(f"Successfully wrote boundary file: {bdy_filename}")


# ---------------------------------------------------------------------------
# Spatial subset of ECCOFS files
# ---------------------------------------------------------------------------
VARS_TO_KEEP_3D = [
    "temp", "salt", "u", "v", "w", "ubar", "vbar", "zeta",
    "AKs", "AKt", "spherical", "f", "angle", "pm", "pn",
    "mask_rho", "mask_u", "mask_v", "mask_psi", "ocean_time",
    "Vtransform", "Vstretching", "theta_b", "theta_s", "Tcline", "N",
    "h", "hc", "s_rho", "s_w", "Cs_r", "Cs_w",
]

# Files that do not change between forecasts: no date in their names
STATIC_FILETYPES = ("grdfile", "tidfile", "nudfile")


def output_name(app_name: str, filetype: str, date) -> str:
    """
    Output file name:
      ('pr', 'clmfile', 20261130) -> 'pr_clm_20261130.nc'
      ('pr', 'grdfile', 20261130) -> 'pr_grd.nc'   (grid, tide, nudging: no date)
    """
    short = filetype[:-len("file")] if filetype.endswith("file") else filetype
    if filetype in STATIC_FILETYPES:
        return f"{app_name}_{short}.nc"
    return f"{app_name}_{short}_{date}.nc"


def output_dir_name(app_name: str) -> str:
    """Name of the folder that receives all output files of an application."""
    return f"eccofs_{app_name}_subset_files"


TYPE_ATTR = {
    "grdfile": "GRID file",
    "tidfile": "TIDES file",
    "inifile": "INITIAL file",
    "clmfile": "CLIMATOLOGY file",
}


def _subset_one(infile: str, filetype: str, slices: dict) -> xr.Dataset:
    """
    Open one parent file (local or remote) and return the sub-domain dataset, in memory.

    Remote netCDF3 files (grid, history) are read with RemoteNC3; everything else
    (local files, remote netCDF4/HDF5 files) through netCDF-C, which reads only the
    HDF5 chunks that overlap the sub-domain.
    """
    if is_remote(infile) and remote_is_netcdf3(infile):
        nc3 = RemoteNC3(infile)
        for dim in ("xi_rho", "eta_rho"):
            if dim in nc3.dims and slices[dim].stop > nc3.dims[dim]:
                raise IndexError(
                    f"Sub-domain limit {slices[dim].stop - 1} exceeds {dim} size ({nc3.dims[dim]}) in {infile}"
                )
        sel = {d: s for d, s in slices.items() if d in nc3.dims}
        keep = set(VARS_TO_KEEP_3D) if filetype in ("inifile", "clmfile") else None
        if filetype == "inifile" and nc3.unlimited == "ocean_time":
            sel["ocean_time"] = slice(0, 1)
        return nc3.subset_dataset(sel, keep)

    # decode_times=False keeps ocean_time as raw seconds so records from
    # several files can be appended consistently.
    if is_remote(infile):
        ds = _retry(lambda: open_remote_netcdf4(infile), f"opening {infile}")
    else:
        ds = _retry(lambda: xr.open_dataset(infile, engine="netcdf4", decode_times=False),
                    f"opening {infile}")
    try:
        for dim in ("xi_rho", "eta_rho"):
            if dim in ds.sizes and slices[dim].stop > ds.sizes[dim]:
                raise IndexError(
                    f"Sub-domain limit {slices[dim].stop - 1} exceeds {dim} size ({ds.sizes[dim]}) in {infile}"
                )

        if filetype in ("inifile", "clmfile"):
            ds = ds[[v for v in VARS_TO_KEEP_3D if v in ds.variables]]
        if filetype == "inifile" and "ocean_time" in ds.dims:
            ds = ds.isel(ocean_time=[0])

        ds_sub = ds.isel(**{d: s for d, s in slices.items() if d in ds.dims})
        for name, var in ds_sub.variables.items():
            _retry(var.load, f"reading {name} from {os.path.basename(infile)}")
        return ds_sub
    finally:
        ds.close()


def ext_eccofs_subdomain(
    infile,
    filetype: str,
    app_name: str,
    date,
    out_dir,
    bounds: dict,
):
    """
    Spatially subset ROMS ECCOFS files for sub-domain applications.

    Parameters
    ----------
    infile : str or list of str
        Input NetCDF file. For 'clmfile' a list of files may be given; every
        file is subset and the records are concatenated along ocean_time.
    filetype : str
        'grdfile', 'tidfile', 'inifile', or 'clmfile'.
    app_name : str
        Sub-domain name, used in the output file name.
    date : str or int
        Forecast start date, used in the output file name.
    out_dir : str or Path
        Output directory.
    bounds : dict
        Sub-domain limits from make_bounds().

    Returns
    -------
    str : path of the file written.
    """
    if filetype not in TYPE_ATTR:
        raise ValueError(f"filetype must be one of {list(TYPE_ATTR)}, got '{filetype}'")

    infiles = sorted(infile) if isinstance(infile, (list, tuple)) else [infile]
    if not infiles:
        raise FileNotFoundError(f"No input files given for {filetype}")
    if filetype != "clmfile" and len(infiles) > 1:
        raise ValueError(f"{filetype} takes a single input file, got {len(infiles)}")

    slices = get_slices(bounds)

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_file = out_dir / output_name(app_name, filetype, date)

    print(f"Subsetting {TYPE_ATTR[filetype]} ({len(infiles)} input file(s))")

    title_str = (
        "Extracted from East Coast Community Ocean Forecast System (ECCOFS) "
        "3-km forecast grid using python wrapper script (subset_eccofs.py)"
    )
    subdomain_str = (
        f"xi_rho={bounds['xmin']}:{bounds['xmax']}, eta_rho={bounds['emin']}:{bounds['emax']} "
        f"(0-based, inclusive) of the ECCOFS 3-km grid"
    )

    for n, f in enumerate(infiles):
        print(f"Reading [file {n + 1}/{len(infiles)}] ...\n{f}")
        ds_sub = _subset_one(f, filetype, slices)

        if n == 0:
            ds_sub.attrs["title"] = title_str
            ds_sub.attrs["subdomain"] = subdomain_str
            ds_sub.attrs["type"] = TYPE_ATTR[filetype]
            ds_sub.attrs["source_files"] = ", ".join(str(x) for x in infiles)
            unlimited = ["ocean_time"] if "ocean_time" in ds_sub.dims else None
            print(f"Writing to ...\n{out_file}")
            ds_sub.to_netcdf(out_file, mode="w", format="NETCDF4", unlimited_dims=unlimited)
        else:
            # append the time-dependent records of this file
            with Dataset(out_file, "a") as dst:
                t0 = len(dst.dimensions["ocean_time"])
                nt = ds_sub.sizes["ocean_time"]
                for name, da in ds_sub.data_vars.items():
                    if "ocean_time" in da.dims:
                        dst.variables[name][t0:t0 + nt] = np.ma.masked_invalid(da.values)
                dst.variables["ocean_time"][t0:t0 + nt] = ds_sub["ocean_time"].values
        ds_sub.close()

    if filetype == "clmfile":
        with Dataset(out_file, "a") as d:
            t = d["ocean_time"][:]
            if np.any(np.diff(t) <= 0):
                raise RuntimeError(f"ocean_time in {out_file} is not strictly increasing: {t}")
            units = d["ocean_time"].units
            # The last avg record is stamped at noon of the last day; move it to
            # 24:00 of that day (midnight of the next day) so the climatology (and the
            # boundary file built from it) covers the whole last forecast day.
            day = {"sec": 86400.0, "min": 1440.0, "hou": 24.0, "day": 1.0}.get(units.strip()[:3].lower())
            if day is None:
                print(f"WARNING: unrecognised ocean_time units '{units}'; last record time not changed")
            else:
                t_last = float(t[-1])
                if not np.isclose(t_last % day, 0.0):
                    t_new = (np.floor(t_last / day) + 1.0) * day
                    d["ocean_time"][len(t) - 1] = t_new
                    d["ocean_time"].setncattr(
                        "comment",
                        "last record (daily average centred at noon) re-stamped to 24:00 of its day",
                    )
                    print(f"Last climatology record moved from {t_last:.0f} to {t_new:.0f} {units} "
                          f"(+{(t_new - t_last) * 86400.0 / day / 3600.0:.0f} h, to 24:00 of its day)")
            print(f"Climatology has {len(t)} time records ({units})")

    print("Done.\n")
    return str(out_file)


# ---------------------------------------------------------------------------
# Rivers
# ---------------------------------------------------------------------------
def subset_roms_rivers(input_file, output_file, parent_grid_file, app_name, bounds):
    """
    Subsets a ROMS river forcing file for a given sub-domain.
    The sub-domain land/sea mask is taken from the parent grid using the same
    index limits as the grid/tide/ini/clm extraction, so they always agree.
    """
    slices = get_slices(bounds)
    xmin, emin = bounds["xmin"], bounds["emin"]

    # 1. Sub-domain land/sea mask
    mask_rho = read_subset(parent_grid_file, "mask_rho",
                           {"eta_rho": slices["eta_rho"], "xi_rho": slices["xi_rho"]})
    Mp, Lp = mask_rho.shape

    # 2. Read parent river file positions and parameters
    with open_nc(input_file) as src:
        xpos = src.variables["river_Xposition"][:]
        epos = src.variables["river_Eposition"][:]

        xposd = xpos - xmin
        eposd = epos - emin

        keep = np.where((xposd >= 0) & (xposd < Lp) & (eposd >= 0) & (eposd < Mp))[0]
        print(f"NumRivers in the subdomain: {len(keep)}")

        selected_epos = eposd[keep].astype(int)
        selected_xpos = xposd[keep].astype(int)
        if len(keep) and np.any(mask_rho[selected_epos, selected_xpos] == 0):
            print("WARNING: Some river sources in the subdomain lie on land mask points.")

        # 3. Create the subsetted output NetCDF file
        with Dataset(output_file, "w", format="NETCDF4") as dst:
            for dim_name, dim in src.dimensions.items():
                if dim_name == "river":
                    dst.createDimension(dim_name, len(keep))
                else:
                    dst.createDimension(dim_name, len(dim) if not dim.isunlimited() else None)

            for attr in src.ncattrs():
                dst.setncattr(attr, src.getncattr(attr))
            dst.setncattr(
                "subdomain",
                f"Extracted from {input_file} for subdomain {app_name} "
                f"(xmin={xmin}, emin={emin}) using Python script (based on J. Wilkin workflow)",
            )

            for var_name, var in src.variables.items():
                dims = var.dimensions
                fill_value = getattr(var, "_FillValue", None)
                out_var = dst.createVariable(var_name, var.datatype, dims, fill_value=fill_value)
                out_var.setncatts({k: var.getncattr(k) for k in var.ncattrs() if k != "_FillValue"})

                data = var[:]
                if "river" in dims:
                    slc = [slice(None)] * data.ndim
                    for idx, d in enumerate(dims):
                        if d == "river":
                            slc[idx] = keep
                    subset_data = data[tuple(slc)]
                    if var_name == "river_Xposition":
                        subset_data = xposd[keep]
                    elif var_name == "river_Eposition":
                        subset_data = eposd[keep]
                    out_var[:] = subset_data
                else:
                    out_var[:] = data

            if "num_real_source" in dst.variables:
                river_ids = dst.variables["river"][:]
                dst.variables["num_real_source"][:] = len(np.unique(river_ids))

            if "river" in dst.variables:
                dst.variables["river"].setncatts(
                    {"subdomain": "values match numbering in the original ECCOFS river file"}
                )

    print(f"Successfully generated subset river file: {output_file}")


# ---------------------------------------------------------------------------
# Nudging coefficients
# ---------------------------------------------------------------------------
def create_nudging_file(
    grid_file: str,
    ic_file: str,
    output_file: str,
    nscale: int = 15,
    dt: float = 120.0,
    ndtfast: int = 30,
    title: str = "Nudging for subset of ECCOFS",
) -> Path:
    """Generate a ROMS nudging coefficients NetCDF file for the (sub-domain) grid."""
    out_path = Path(output_file)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # --- Read Grid & Vertical Dimension ---
    with xr.open_dataset(grid_file) as ds:
        mask_rho = ds["mask_rho"].values
        lon_rho = ds["lon_rho"].values.astype(np.float64)
        lat_rho = ds["lat_rho"].values.astype(np.float64)
        eta_rho, xi_rho = ds["h"].shape

    with xr.open_dataset(ic_file, decode_times=False) as ds_ic:
        s_rho = ds_ic.sizes["s_rho"]

    # --- Pseudo-Diffusion from Open Boundaries ---
    wrk = np.zeros((eta_rho, xi_rho), dtype=np.float64)
    wrk[:, [0, -1]] = mask_rho[:, [0, -1]]
    wrk[[0, -1], :] = mask_rho[[0, -1], :]

    # Replicate MATLAB edge padding: wrk([1 1:end end], [1 1:end end])
    wrk = np.pad(wrk, pad_width=1, mode="edge")

    for _ in range(nscale**2):
        tmp = uniform_filter(wrk, size=3, mode="constant", cval=0.0)
        wrk = np.maximum(tmp, wrk)
        # Enforce zero on the north boundary
        wrk[-1, :] = 0.0

    wrk = wrk[1:-1, 1:-1]

    nought = np.finfo(np.float32).eps
    wrk[wrk <= nought] = 0.0

    max_val = np.max(wrk)
    if max_val > 0:
        wrk = wrk / max_val

    nudg2D = xr.DataArray(wrk * mask_rho, dims=("eta_rho", "xi_rho"))
    nudg3D = nudg2D.expand_dims(s_rho=s_rho)

    # --- Compute Inverse Nudging Time Scales (day^-1) ---
    dtdays = dt / 86400.0
    gamma3D = 1.0 / (10.0 * dtdays)
    gamma2D = 1.0 / (10.0 * (dtdays / ndtfast))

    script_path = os.path.abspath(__file__)
    date_str = datetime.now().strftime("%Y-%m-%d")

    ds_out = xr.Dataset(
        data_vars={
            "spherical": xr.DataArray(
                np.int32(1),
                attrs={
                    "long_name": "grid type logical switch",
                    "flag_values": np.array([0, 1], dtype=np.int32),
                    "flag_meanings": "Cartesian spherical",
                },
            ),
            "lon_rho": xr.DataArray(
                lon_rho, dims=("eta_rho", "xi_rho"),
                attrs={"long_name": "longitude of RHO-points", "units": "degree_east", "standard_name": "longitude"},
            ),
            "lat_rho": xr.DataArray(
                lat_rho, dims=("eta_rho", "xi_rho"),
                attrs={"long_name": "latitude of RHO-points", "units": "degree_north", "standard_name": "latitude"},
            ),
            "M2_NudgeCoef": (gamma2D * nudg2D).astype(np.float64).assign_attrs(
                long_name="2D momentum inverse nudging coefficients", units="day-1",
                coordinates="xi_rho eta_rho ",
            ),
            "M3_NudgeCoef": (gamma3D * nudg3D).astype(np.float64).assign_attrs(
                long_name="3D momentum inverse nudging coefficients", units="day-1",
                coordinates="xi_rho eta_rho s_rho ",
            ),
            "temp_NudgeCoef": (gamma3D * nudg3D).astype(np.float64).assign_attrs(
                long_name="temp inverse nudging coefficients", units="day-1",
                coordinates="xi_rho eta_rho s_rho ",
            ),
            "salt_NudgeCoef": (gamma3D * nudg3D).astype(np.float64).assign_attrs(
                long_name="salt inverse nudging coefficients", units="day-1",
                coordinates="xi_rho eta_rho s_rho ",
            ),
            "tracer_NudgeCoef": xr.full_like(
                nudg3D, fill_value=9.969209968386869e+36, dtype=np.float64
            ).assign_attrs(
                long_name="generic tracer inverse nudging coefficients", units="day-1",
                coordinates="xi_rho eta_rho s_rho ",
            ),
        },
        attrs={
            "type": "Nudging Coeffcients file",
            "title": title,
            "history": f"Created by J. Zavala {date_str} for {grid_file} using {script_path}",
            "grd_file": str(grid_file),
            "comment1": (
                f"Using very stiff perimeter 3D nudging time scale of {1.0 / (dtdays * gamma3D):.0f} "
                "times delta-t and M2/2D time scale further reduced by NDTFAST"
            ),
        },
    )

    encoding = {var: {"_FillValue": None} for var in ds_out.data_vars}
    ds_out.to_netcdf(out_path, format="NETCDF4", encoding=encoding)
    print(f"Successfully wrote {out_path.resolve()}")
    return out_path


# ---------------------------------------------------------------------------
# Main function
# ---------------------------------------------------------------------------
def subset_eccofs(
    xmin: int,
    xmax: int,
    ymin: int,
    ymax: int,
    date: str,
    app_name: str,
    forecast: int = 0,
    source=DEFAULT_SOURCE,
    out_dir=SCRIPT_DIR,
) -> dict:
    """
    Generate all sub-domain ROMS files for one forecast.

    Parameters
    ----------
    xmin, xmax : int
        First/last RHO-point index in the ROMS xi direction (0-based, inclusive).
    ymin, ymax : int
        First/last RHO-point index in the ROMS eta direction (0-based, inclusive).
    date : str
        Forecast start date, 'yyyymmdd'.
    app_name : str
        Sub-domain application name, used in the output file names.
    forecast : int
        0 = generate all files (default); 1 = skip the grid, tide and nudging files.
    source : str or Path
        Where the ECCOFS files are read from: the NOAA bucket URL (default) or a
        local folder with the same grd/, inp/, his/, avg/, riv/ layout.
    out_dir : str or Path
        Parent folder; files go to <out_dir>/eccofs_<app_name>_subset_files/.

    Returns
    -------
    dict mapping file type -> path written.
    """
    # --- validate inputs ---
    date = str(date)
    try:
        datetime.strptime(date, "%Y%m%d")
    except ValueError:
        raise ValueError(f"date must be yyyymmdd, got '{date}'") from None
    if forecast not in (0, 1):
        raise ValueError(f"forecast must be 0 or 1, got {forecast}")
    if not app_name or any(c in app_name for c in "/\\ "):
        raise ValueError(f"app_name must be a non-empty name without spaces or slashes, got '{app_name}'")

    bounds = make_bounds(xmin, xmax, ymin, ymax)
    out_dir = Path(out_dir) / output_dir_name(app_name)

    # --- input file(s) for each file type ---
    print(f"Reading ECCOFS files from: {source}")
    inputs = {
        "grdfile": find_files(source, "grd", "grid_eccofs_3km_", "3-km grid file")[0],
        "tidfile": find_files(source, "inp", TIDE_FILE_NAME[:-3], "tide file")[0],
        # first history file of the forecast cycle -> initial conditions
        "inifile": find_files(source, "his", f"eccofs_his_{date}_", f"history files for {date}")[0],
        # ALL avg files of this forecast cycle go into the climatology
        "clmfile": find_files(source, "avg", f"eccofs_avg_{date}_", f"avg files for {date}"),
    }
    river_in = find_files(source, "riv", f"eccofs_riv_{date}", f"river file for {date}")[0]
    print(f"  grid : {os.path.basename(inputs['grdfile'])}")
    print(f"  tide : {os.path.basename(inputs['tidfile'])}")
    print(f"  ini  : {os.path.basename(inputs['inifile'])}")
    print(f"  clm  : {len(inputs['clmfile'])} avg files")
    print(f"  river: {os.path.basename(river_in)}\n")

    # check the limits against the parent grid before doing any work
    gd = grid_dims(inputs["grdfile"])
    L, M = gd["xi_rho"], gd["eta_rho"]
    if bounds["xmax"] >= L or bounds["emax"] >= M:
        raise IndexError(
            f"Sub-domain exceeds the parent grid: xmax={bounds['xmax']} (xi_rho size {L}), "
            f"ymax={bounds['emax']} (eta_rho size {M})"
        )
    print(f"Sub-domain '{app_name}': xi_rho {bounds['xmin']}-{bounds['xmax']}, "
          f"eta_rho {bounds['emin']}-{bounds['emax']} -> "
          f"{bounds['xmax'] - bounds['xmin'] + 1} x {bounds['emax'] - bounds['emin'] + 1} (xi x eta)")
    print(f"Mode: {'forecast (no grid/tide/nudging)' if forecast else 'all files'}\n")

    filetypes = ["clmfile", "inifile"] if forecast else ["grdfile", "tidfile", "inifile", "clmfile"]

    outputs = {}
    for filetype in filetypes:
        outputs[filetype] = ext_eccofs_subdomain(
            infile=inputs[filetype],
            filetype=filetype,
            app_name=app_name,
            date=date,
            out_dir=out_dir,
            bounds=bounds,
        )

    # Boundary file from the climatology file
    outputs["bdyfile"] = str(out_dir / output_name(app_name, "bdyfile", date))
    create_roms_boundary(outputs["clmfile"], outputs["bdyfile"])

    # Rivers
    outputs["rivfile"] = str(out_dir / output_name(app_name, "rivfile", date))
    subset_roms_rivers(
        input_file=river_in,
        output_file=outputs["rivfile"],
        parent_grid_file=inputs["grdfile"],
        app_name=app_name,
        bounds=bounds,
    )

    # Nudging coefficients (static, on the sub-domain grid)
    if forecast == 0:
        outputs["nudfile"] = str(out_dir / output_name(app_name, "nudfile", date))
        create_nudging_file(
            grid_file=outputs["grdfile"],
            ic_file=outputs["inifile"],
            output_file=outputs["nudfile"],
            nscale=15,
            dt=120,
            ndtfast=30,
            title=f"Nudging for {app_name} subset of ECCOFS",
        )

    print("\nAll files written to", out_dir)
    for k, v in outputs.items():
        print(f"  {k}: {os.path.basename(v)}")
    return outputs


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------
def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="subset_eccofs",
        description="Spatially subset ROMS ECCOFS files for a nested sub-domain and generate "
                    "grid, tide, initial, climatology, boundary, river and nudging files.",
    )
    parser.add_argument("--xmin", type=int, required=True, help="first RHO index in the xi direction (0-based)")
    parser.add_argument("--xmax", type=int, required=True, help="last RHO index in the xi direction (0-based, inclusive)")
    parser.add_argument("--ymin", type=int, required=True, help="first RHO index in the eta direction (0-based)")
    parser.add_argument("--ymax", type=int, required=True, help="last RHO index in the eta direction (0-based, inclusive)")
    parser.add_argument("--date", type=str, required=True, help="forecast start date, yyyymmdd")
    parser.add_argument("--app_name", type=str, required=True, help="name of the sub-domain application")
    parser.add_argument("--forecast", type=int, choices=[0, 1], default=0,
                        help="0 (default): all files; 1: skip grid, tide and nudging files")
    parser.add_argument("--source", type=str, default=DEFAULT_SOURCE,
                        help=f"bucket URL or local folder with grd/, inp/, his/, avg/, riv/ (default: {DEFAULT_SOURCE})")
    parser.add_argument("--out_dir", type=str, default=str(SCRIPT_DIR),
                        help="parent folder for eccofs_<app_name>_subset_files/ (default: folder of this script)")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    subset_eccofs(
        xmin=args.xmin, xmax=args.xmax, ymin=args.ymin, ymax=args.ymax,
        date=args.date, app_name=args.app_name, forecast=args.forecast,
        source=args.source, out_dir=args.out_dir,
    )


if __name__ == "__main__":
    main()
