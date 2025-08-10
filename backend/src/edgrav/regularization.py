"""
Regularized Derivatives using Tikhonov Regularization

Implements FFT-based calculation of regularized derivatives with Tikhonov filtering
to match the regder2_0v5.m MATLAB implementation. Supports both 2D and 3D grids
with automatic C-norm scanning for optimal alpha parameter selection.
"""

from __future__ import annotations
import numpy as np
from numpy.fft import fft2, ifft2, fftfreq, fft, ifft
from typing import Dict, Any, Tuple
from src.edgrav.taper import cosine_extrapolate_2d, cosine_extrapolate_1d, extract_original_size

def _freq_axes_2d(nx: int, ny: int, dx: float, dy: float) -> Tuple[np.ndarray, np.ndarray]:
    """
    Generate frequency axes for 2D FFT.
    
    Args:
        nx, ny: Grid dimensions
        dx, dy: Grid spacing
        
    Returns:
        Tuple of (fkx, fky) frequency arrays
    """
    fkx = fftfreq(nx, d=dx)
    fky = fftfreq(ny, d=dy)
    return fkx, fky

def _freq_axes_1d(n: int, dx: float) -> np.ndarray:
    """
    Generate frequency axis for 1D FFT.
    
    Args:
        n: Data length
        dx: Data spacing
        
    Returns:
        Frequency array
    """
    return fftfreq(n, d=dx)

def _tikhonov_filter_2d(fkx: np.ndarray, fky: np.ndarray, alpha: float) -> np.ndarray:
    """
    Calculate Tikhonov filter for 2D regularization.
    
    Implements the filter from regder2_0v5.m:
    1 + (alpha/(4*pi^2)) * (kx^2 + ky^2) * tanh^2(2*pi*sqrt(kx^2 + ky^2))
    
    Args:
        fkx, fky: Frequency arrays
        alpha: Regularization parameter
        
    Returns:
        Filter denominator array
    """
    # Create 2D frequency grids
    FKX, FKY = np.meshgrid(fkx, fky, indexing='ij')
    K2 = FKX**2 + FKY**2
    
    # Avoid division by zero at DC component
    K = np.sqrt(K2)
    
    # MATLAB uses tanh(2*pi*sqrt(kx^2+ky^2)) terms
    T = np.tanh(2 * np.pi * K)
    
    # Tikhonov filter denominator
    denom = 1.0 + (alpha / (4 * np.pi**2)) * K2 * (T**2)
    
    return denom

def _tikhonov_filter_1d(fk: np.ndarray, alpha: float) -> np.ndarray:
    """
    Calculate Tikhonov filter for 1D regularization.
    
    Args:
        fk: Frequency array
        alpha: Regularization parameter
        
    Returns:
        Filter denominator array
    """
    K2 = fk**2
    K = np.abs(fk)
    
    # MATLAB uses tanh(2*pi*|k|) for 1D
    T = np.tanh(2 * np.pi * K)
    
    # Tikhonov filter denominator
    denom = 1.0 + alpha * K2 * (T**2)
    
    return denom

def regularized_derivatives_3d(
    field: Dict[str, Any], 
    alpha_x: float, 
    alpha_y: float, 
    alpha_z: float, 
    perc_extrap: float = 0.15
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Dict[str, Any]]:
    """
    Calculate regularized derivatives for 3D grid data.
    
    Args:
        field: Grid data dictionary from read_surfer_grd
        alpha_x: Regularization parameter for X derivative
        alpha_y: Regularization parameter for Y derivative
        alpha_z: Regularization parameter for Z derivative
        perc_extrap: Extension percentage for cosine taper
        
    Returns:
        Tuple of (dx, dy, dz, metadata)
    """
    g = field["grid"].copy()
    ny, nx = g.shape
    
    # Calculate grid spacing
    dx = (field["maxx"] - field["minx"]) / (field["cols"] - 1)
    dy = (field["maxy"] - field["miny"]) / (field["rows"] - 1)
    
    # Cosine extrapolation to reduce edge effects
    ge, row_ext, col_ext, minx_ext, maxx_ext, miny_ext, maxy_ext = cosine_extrapolate_2d(
        g, dx, dy, field, perc_extrap
    )
    
    # FFT of extended grid
    Gk = fft2(ge)
    
    # Frequency axes
    fkx, fky = _freq_axes_2d(ge.shape[1], ge.shape[0], dx, dy)
    
    # Calculate filters
    denom_x = _tikhonov_filter_2d(fkx, fky, alpha_x)
    denom_y = _tikhonov_filter_2d(fkx, fky, alpha_y)
    denom_z = _tikhonov_filter_2d(fkx, fky, alpha_z)
    
    # Create 2D frequency grids for derivatives
    FKX, FKY = np.meshgrid(fkx, fky, indexing='ij')
    K = np.sqrt(FKX**2 + FKY**2)
    
    # Calculate derivatives in frequency domain
    j = 1j
    
    # X derivative: multiply by i*kx*2π
    Yx = Gk * (j * FKX * 2 * np.pi) / denom_x
    
    # Y derivative: multiply by i*ky*2π  
    Yy = Gk * (j * FKY * 2 * np.pi) / denom_y
    
    # Z derivative: multiply by |k|*2π
    Yz = Gk * (K * 2 * np.pi) / denom_z
    
    # Inverse FFT to get derivatives
    dx_g = np.real(ifft2(Yx))
    dy_g = np.real(ifft2(Yy))
    dz_g = np.real(ifft2(Yz))
    
    # Extract original size
    dx_g = extract_original_size(dx_g, row_ext, col_ext)
    dy_g = extract_original_size(dy_g, row_ext, col_ext)
    dz_g = extract_original_size(dz_g, row_ext, col_ext)
    
    # Prepare metadata
    meta = {
        "cols": field["cols"],
        "rows": field["rows"],
        "minx": field["minx"],
        "maxx": field["maxx"],
        "miny": field["miny"],
        "maxy": field["maxy"]
    }
    
    return dx_g, dy_g, dz_g, meta

def regularized_derivatives_2d(
    x: np.ndarray,
    f: np.ndarray, 
    alpha_x: float, 
    alpha_z: float, 
    perc_extrap: float = 0.15
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Calculate regularized derivatives for 2D profile data.
    
    Args:
        x: Position array
        f: Field values array
        alpha_x: Regularization parameter for X derivative
        alpha_z: Regularization parameter for Z derivative  
        perc_extrap: Extension percentage for cosine taper
        
    Returns:
        Tuple of (dx, dz) derivatives
    """
    # Extend profile using cosine taper
    f_ext, points_ext = cosine_extrapolate_1d(f, perc_extrap)
    
    # Calculate spacing
    dx = x[1] - x[0] if len(x) > 1 else 1.0
    
    # FFT of extended profile
    Fk = fft(f_ext)
    
    # Frequency axis
    fk = _freq_axes_1d(len(f_ext), dx)
    
    # Calculate filters
    denom_x = _tikhonov_filter_1d(fk, alpha_x)
    denom_z = _tikhonov_filter_1d(fk, alpha_z)
    
    # Calculate derivatives in frequency domain
    j = 1j
    
    # X derivative: multiply by i*k*2π
    Yx = Fk * (j * fk * 2 * np.pi) / denom_x
    
    # Z derivative: multiply by |k|*2π
    Yz = Fk * (np.abs(fk) * 2 * np.pi) / denom_z
    
    # Inverse FFT
    dx_prof = np.real(ifft(Yx))
    dz_prof = np.real(ifft(Yz))
    
    # Extract original size
    if points_ext > 0:
        dx_prof = dx_prof[points_ext:-points_ext]
        dz_prof = dz_prof[points_ext:-points_ext]
    
    return dx_prof, dz_prof

def c_norm_scan(
    field: Dict[str, Any], 
    alpha_min: float, 
    alpha_max: float, 
    steps: int = 160, 
    perc_extrap: float = 0.15
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Scan C-norm (L-infinity norm) to find optimal alpha parameters.
    
    This implements the norm evaluation from regder2_0v5.m to find
    local minima in the C-norm function for automatic alpha selection.
    
    Args:
        field: Grid data dictionary
        alpha_min: Minimum alpha value
        alpha_max: Maximum alpha value
        steps: Number of alpha values to test
        perc_extrap: Extension percentage for cosine taper
        
    Returns:
        Tuple of (alphas, cn_x, cn_y, cn_z) arrays
    """
    g = field["grid"].copy()
    ny, nx = g.shape
    
    # Calculate grid spacing
    dx = (field["maxx"] - field["minx"]) / (field["cols"] - 1)
    dy = (field["maxy"] - field["miny"]) / (field["rows"] - 1)
    
    # Extend grid
    ge, row_ext, col_ext, *_ = cosine_extrapolate_2d(g, dx, dy, field, perc_extrap)
    
    # FFT
    Gk = fft2(ge)
    
    # Frequency axes
    fkx, fky = _freq_axes_2d(ge.shape[1], ge.shape[0], dx, dy)
    FKX, FKY = np.meshgrid(fkx, fky, indexing='ij')
    K = np.sqrt(FKX**2 + FKY**2)
    
    # Alpha values in geometric progression (like MATLAB)
    alphas = np.geomspace(alpha_min, alpha_max, steps)
    
    # Initialize arrays for C-norms
    cn_x = np.zeros(steps)
    cn_y = np.zeros(steps)
    cn_z = np.zeros(steps)
    
    # Previous solutions for norm calculation
    prev_x = np.zeros_like(ge)
    prev_y = np.zeros_like(ge)
    prev_z = np.zeros_like(ge)
    
    j = 1j
    
    for i, alpha in enumerate(alphas):
        # Calculate filter
        denom = _tikhonov_filter_2d(fkx, fky, alpha)
        
        # Calculate derivatives
        Yx = Gk * (j * FKX * 2 * np.pi) / denom
        Yy = Gk * (j * FKY * 2 * np.pi) / denom
        Yz = Gk * (K * 2 * np.pi) / denom
        
        # Inverse FFT
        Bx = np.real(ifft2(Yx))
        By = np.real(ifft2(Yy))
        Bz = np.real(ifft2(Yz))
        
        # Calculate C-norm (L-infinity norm) of difference from previous
        cn_x[i] = np.max(np.abs(Bx - prev_x))
        cn_y[i] = np.max(np.abs(By - prev_y))
        cn_z[i] = np.max(np.abs(Bz - prev_z))
        
        # Update previous solutions
        prev_x = Bx.copy()
        prev_y = By.copy()
        prev_z = Bz.copy()
    
    # Fix first value (cannot be computed correctly)
    cn_x[0] = cn_x[1]
    cn_y[0] = cn_y[1]
    cn_z[0] = cn_z[1]
    
    return alphas, cn_x, cn_y, cn_z

def find_optimal_alpha(alphas: np.ndarray, c_norms: np.ndarray) -> float:
    """
    Find optimal alpha as local minimum in C-norm curve.
    
    Args:
        alphas: Alpha values array
        c_norms: C-norm values array
        
    Returns:
        Optimal alpha value or None if no minimum found
    """
    if len(c_norms) < 3:
        return None
    
    # Look for local minima (like MATLAB code)
    for i in range(len(c_norms) - 2, 2, -1):  # Search from end backwards
        if c_norms[i] < c_norms[i-1] and c_norms[i] < c_norms[i+1]:
            return float(alphas[i])
    
    return None

def c_norm_scan_1d(
    x: np.ndarray,
    f: np.ndarray,
    alpha_min: float,
    alpha_max: float,
    steps: int = 160,
    perc_extrap: float = 0.15
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    C-norm scan for 1D profile data.
    
    Args:
        x: Position array
        f: Field values
        alpha_min: Minimum alpha
        alpha_max: Maximum alpha
        steps: Number of steps
        perc_extrap: Extension percentage
        
    Returns:
        Tuple of (alphas, cn_x, cn_z)
    """
    # Extend profile
    f_ext, points_ext = cosine_extrapolate_1d(f, perc_extrap)
    
    # Calculate spacing
    dx = x[1] - x[0] if len(x) > 1 else 1.0
    
    # FFT
    Fk = fft(f_ext)
    fk = _freq_axes_1d(len(f_ext), dx)
    
    # Alpha values
    alphas = np.geomspace(alpha_min, alpha_max, steps)
    
    # Initialize C-norm arrays
    cn_x = np.zeros(steps)
    cn_z = np.zeros(steps)
    
    # Previous solutions
    prev_x = np.zeros_like(f_ext)
    prev_z = np.zeros_like(f_ext)
    
    j = 1j
    
    for i, alpha in enumerate(alphas):
        # Calculate filter
        denom = _tikhonov_filter_1d(fk, alpha)
        
        # Calculate derivatives
        Yx = Fk * (j * fk * 2 * np.pi) / denom
        Yz = Fk * (np.abs(fk) * 2 * np.pi) / denom
        
        # Inverse FFT
        Bx = np.real(ifft(Yx))
        Bz = np.real(ifft(Yz))
        
        # C-norm
        cn_x[i] = np.max(np.abs(Bx - prev_x))
        cn_z[i] = np.max(np.abs(Bz - prev_z))
        
        # Update previous
        prev_x = Bx.copy()
        prev_z = Bz.copy()
    
    # Fix first values
    cn_x[0] = cn_x[1]
    cn_z[0] = cn_z[1]
    
    return alphas, cn_x, cn_z