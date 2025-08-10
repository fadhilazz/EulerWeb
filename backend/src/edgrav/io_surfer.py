"""
Surfer ASCII Grid File I/O

Handles reading and writing of Golden Software Surfer ASCII Grid (.grd) files
in DSAA format compatible with the original MATLAB regder2_0v5.m implementation.
"""

from __future__ import annotations
from typing import Dict, Any, BinaryIO, Union
import numpy as np
from pathlib import Path

DSAA = b"DSAA"

def read_surfer_grd(f: Union[BinaryIO, str, Path]) -> Dict[str, Any]:
    """
    Read Surfer ASCII Grid file in DSAA format.
    
    Args:
        f: File-like object, file path string, or Path object
        
    Returns:
        Dictionary containing:
        - grid: 2D numpy array with grid values
        - cols: number of columns 
        - rows: number of rows
        - minx, maxx: X coordinate bounds
        - miny, maxy: Y coordinate bounds
        
    Raises:
        ValueError: If file is not valid DSAA format
        FileNotFoundError: If file path doesn't exist
    """
    if not hasattr(f, "read"):
        f = open(f, "rb")
    
    try:
        with f:
            # Read header
            header = f.readline().strip()
            if DSAA not in header:
                raise ValueError("Not a Surfer ASCII (DSAA) grid file")
            
            # Read dimensions
            nrowcol = f.readline().split()
            if len(nrowcol) != 2:
                raise ValueError("Invalid grid dimensions format")
            cols = int(nrowcol[0])
            rows = int(nrowcol[1])
            
            # Read coordinate bounds
            x_bounds = f.readline().split()
            if len(x_bounds) != 2:
                raise ValueError("Invalid X bounds format")
            minx, maxx = map(float, x_bounds)
            
            y_bounds = f.readline().split()
            if len(y_bounds) != 2:
                raise ValueError("Invalid Y bounds format")
            miny, maxy = map(float, y_bounds)
            
            # Read value bounds (not used but required in format)
            minv, maxv = map(float, f.readline().split())
            
            # Read grid data
            arr = np.fromfile(f, sep=" ")
            if len(arr) != rows * cols:
                raise ValueError(f"Expected {rows * cols} values, got {len(arr)}")
                
            # Reshape and transpose to match MATLAB convention
            # MATLAB script uses transpose: A' 
            arr = arr.reshape((rows, cols), order="C").T
            
            return {
                "grid": arr,
                "cols": cols,
                "rows": rows,
                "minx": minx,
                "maxx": maxx,
                "miny": miny,
                "maxy": maxy
            }
    except Exception as e:
        if hasattr(f, "close"):
            f.close()
        raise e

def write_surfer_grd(
    path: Union[str, Path], 
    grid: np.ndarray, 
    *,
    cols: int, 
    rows: int, 
    minx: float, 
    maxx: float, 
    miny: float, 
    maxy: float
) -> None:
    """
    Write Surfer ASCII Grid file in DSAA format.
    
    Args:
        path: Output file path
        grid: 2D numpy array with grid values
        cols: number of columns
        rows: number of rows  
        minx, maxx: X coordinate bounds
        miny, maxy: Y coordinate bounds
        
    Raises:
        ValueError: If grid dimensions don't match cols/rows
        OSError: If file cannot be written
    """
    g = np.asarray(grid, dtype=float)
    
    if g.shape != (rows, cols):
        raise ValueError(f"Grid shape {g.shape} doesn't match specified dimensions ({rows}, {cols})")
    
    # Calculate value bounds
    minv = float(np.nanmin(g))
    maxv = float(np.nanmax(g))
    
    with open(path, "w") as fp:
        # Write header
        fp.write("DSAA\n")
        fp.write(f"{cols:3d} {rows:3d}\n")
        fp.write(f"{minx} {maxx}\n")
        fp.write(f"{miny} {maxy}\n")
        fp.write(f"{minv:e} {maxv:e}\n")
        
        # Write grid data
        # Surfer expects row-major format; transpose back from MATLAB convention
        grid_output = g.T.reshape(rows, cols)
        np.savetxt(fp, grid_output, fmt="%e ")

def validate_grid_consistency(grid_data: Dict[str, Any]) -> bool:
    """
    Validate that grid data is internally consistent.
    
    Args:
        grid_data: Dictionary from read_surfer_grd
        
    Returns:
        True if consistent, False otherwise
    """
    try:
        grid = grid_data["grid"]
        expected_shape = (grid_data["rows"], grid_data["cols"])
        
        if grid.shape != expected_shape:
            return False
            
        # Check coordinate bounds make sense
        if grid_data["minx"] >= grid_data["maxx"]:
            return False
        if grid_data["miny"] >= grid_data["maxy"]:
            return False
            
        return True
    except (KeyError, AttributeError):
        return False

def get_coordinate_arrays(grid_data: Dict[str, Any]) -> tuple[np.ndarray, np.ndarray]:
    """
    Generate coordinate arrays for grid data.
    
    Args:
        grid_data: Dictionary from read_surfer_grd
        
    Returns:
        Tuple of (x_coords, y_coords) 1D arrays
    """
    x_coords = np.linspace(
        grid_data["minx"], 
        grid_data["maxx"], 
        grid_data["cols"]
    )
    y_coords = np.linspace(
        grid_data["miny"], 
        grid_data["maxy"], 
        grid_data["rows"]
    )
    
    return x_coords, y_coords

def create_meshgrid(grid_data: Dict[str, Any]) -> tuple[np.ndarray, np.ndarray]:
    """
    Create coordinate meshgrids for grid data.
    
    Args:
        grid_data: Dictionary from read_surfer_grd
        
    Returns:
        Tuple of (X, Y) 2D coordinate arrays
    """
    x_coords, y_coords = get_coordinate_arrays(grid_data)
    return np.meshgrid(x_coords, y_coords)