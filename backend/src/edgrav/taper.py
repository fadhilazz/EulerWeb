"""
Cosine Taper Extrapolation

Implements cosine taper extrapolation to extend grids and profiles
by a specified percentage to reduce edge effects during FFT processing.
Based on the cosxp2 and cosxp2prof functions from regder2_0v5.m.
"""

from __future__ import annotations
import numpy as np
from typing import Dict, Any, Tuple

def _even_extent(n: int, perc: float) -> int:
    """
    Calculate even extension size to match MATLAB Eve10Ext behavior.
    
    Args:
        n: Original size
        perc: Extension percentage (e.g., 0.15 for 15%)
        
    Returns:
        Extended size (always even)
    """
    target = int(round((1 + perc) * n))
    # Ensure result is even
    if target % 2 == 1:
        target += 1
    return target

def cosine_extrapolate_1d(data: np.ndarray, perc: float = 0.15) -> Tuple[np.ndarray, int]:
    """
    Extend 1D profile using cosine taper mirror function.
    
    This mirrors the cosxp2prof function from regder2_0v5.m.
    
    Args:
        data: 1D input array to extend
        perc: Extension percentage (default 0.15 = 15%)
        
    Returns:
        Tuple of (extended_data, points_added_per_side)
    """
    n = len(data)
    n_ext = _even_extent(n, perc)
    points_ext = n_ext - n
    
    if points_ext == 0:
        return data.copy(), 0
    
    g = data.copy()
    
    # Right side extension using cosine taper
    lim = points_ext
    rlamb = lim + 1
    arg = np.pi / rlamb
    
    # Half-cosine taper parameters
    s = 0.5 * (g[-1] + g[0])  # average of endpoints
    r = 0.5 * (g[-1] - g[0])  # half difference
    
    # Generate right extension
    k_values = np.arange(1, lim + 1)
    right_ext = s + r * np.cos(arg * k_values)
    g = np.concatenate([g, right_ext])
    
    # Left side extension (flip, extend, flip back)
    g = np.flip(g)
    current_len = len(g)
    s = 0.5 * (g[current_len - lim - 1] + g[lim])
    r = 0.5 * (g[current_len - lim - 1] - g[lim])
    
    left_ext = s + r * np.cos(arg * k_values)
    g = np.concatenate([g, left_ext])
    g = np.flip(g)
    
    return g, points_ext

def cosine_extrapolate_2d(
    grid: np.ndarray, 
    dx: float, 
    dy: float, 
    meta: Dict[str, Any], 
    perc: float = 0.15
) -> Tuple[np.ndarray, int, int, float, float, float, float]:
    """
    Extend 2D grid using cosine taper mirror function.
    
    This mirrors the cosxp2 function from regder2_0v5.m.
    
    Args:
        grid: 2D input array to extend
        dx: Grid spacing in X direction
        dy: Grid spacing in Y direction  
        meta: Metadata dictionary with coordinate bounds
        perc: Extension percentage (default 0.15 = 15%)
        
    Returns:
        Tuple of (extended_grid, row_ext, col_ext, minx, maxx, miny, maxy)
    """
    ny, nx = grid.shape
    nx_ext = _even_extent(nx, perc)
    ny_ext = _even_extent(ny, perc)
    
    col_ext = nx_ext - nx
    row_ext = ny_ext - ny
    
    g = grid.copy()
    
    # Horizontal extension (columns)
    if col_ext > 0:
        # Right side extension
        lim = col_ext
        rlamb = lim + 1
        arg = np.pi / rlamb
        
        s = 0.5 * (g[:, -1:] + g[:, :1])  # average of left and right edges
        r = 0.5 * (g[:, -1:] - g[:, :1])  # half difference
        
        k_values = np.arange(1, lim + 1).reshape(1, -1)
        right_ext = s + r * np.cos(arg * k_values)
        g = np.concatenate([g, right_ext], axis=1)
        
        # Left side extension (flip, extend, flip back)
        g = np.fliplr(g)
        current_cols = g.shape[1]
        s = 0.5 * (g[:, current_cols-lim:current_cols-lim+1] + g[:, lim:lim+1])
        r = 0.5 * (g[:, current_cols-lim:current_cols-lim+1] - g[:, lim:lim+1])
        
        left_ext = s + r * np.cos(arg * k_values)
        g = np.concatenate([g, left_ext], axis=1)
        g = np.fliplr(g)
    
    # Vertical extension (rows)
    if row_ext > 0:
        # Upper side extension
        lim = row_ext
        rlamb = lim + 1
        arg = np.pi / rlamb
        
        s = 0.5 * (g[-1:, :] + g[:1, :])  # average of top and bottom edges
        r = 0.5 * (g[-1:, :] - g[:1, :])  # half difference
        
        k_values = np.arange(1, lim + 1).reshape(-1, 1)
        upper_ext = s + r * np.cos(arg * k_values)
        g = np.concatenate([g, upper_ext], axis=0)
        
        # Lower side extension (flip, extend, flip back)
        g = np.flipud(g)
        current_rows = g.shape[0]
        s = 0.5 * (g[current_rows-lim:current_rows-lim+1, :] + g[lim:lim+1, :])
        r = 0.5 * (g[current_rows-lim:current_rows-lim+1, :] - g[lim:lim+1, :])
        
        lower_ext = s + r * np.cos(arg * k_values)
        g = np.concatenate([g, lower_ext], axis=0)
        g = np.flipud(g)
    
    # Update coordinate bounds for extended grid
    minx_ext = meta["minx"] - col_ext * dx
    maxx_ext = meta["maxx"] + col_ext * dx
    miny_ext = meta["miny"] - row_ext * dy
    maxy_ext = meta["maxy"] + row_ext * dy
    
    return g, row_ext, col_ext, minx_ext, maxx_ext, miny_ext, maxy_ext

def extract_original_size(
    extended_data: np.ndarray, 
    row_ext: int, 
    col_ext: int
) -> np.ndarray:
    """
    Extract original size data from extended grid.
    
    Args:
        extended_data: Extended 2D array
        row_ext: Number of rows added per side
        col_ext: Number of columns added per side
        
    Returns:
        Original size array
    """
    if extended_data.ndim == 1:
        # 1D case
        ext = col_ext  # Use col_ext as the extension amount
        if ext == 0:
            return extended_data.copy()
        return extended_data[ext:-ext]
    
    elif extended_data.ndim == 2:
        # 2D case
        if row_ext == 0 and col_ext == 0:
            return extended_data.copy()
        
        start_row = row_ext if row_ext > 0 else None
        end_row = -row_ext if row_ext > 0 else None
        start_col = col_ext if col_ext > 0 else None
        end_col = -col_ext if col_ext > 0 else None
        
        return extended_data[start_row:end_row, start_col:end_col]
    
    else:
        raise ValueError("Only 1D and 2D arrays supported")

def validate_extension(
    original: np.ndarray, 
    extended: np.ndarray, 
    row_ext: int, 
    col_ext: int
) -> bool:
    """
    Validate that extension was performed correctly.
    
    Args:
        original: Original data
        extended: Extended data
        row_ext: Rows added per side
        col_ext: Columns added per side
        
    Returns:
        True if extension is valid
    """
    try:
        recovered = extract_original_size(extended, row_ext, col_ext)
        return np.allclose(original, recovered, rtol=1e-10)
    except Exception:
        return False