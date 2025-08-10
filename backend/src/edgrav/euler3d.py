"""
3D Euler Deconvolution

Implements the Reid et al. (1990) 3D Euler deconvolution algorithm for
automatic estimation of source positions and depths from magnetic and gravity data.
Based on the 3D implementation in regder2_0v5.m.
"""

from __future__ import annotations
import numpy as np
from typing import Dict, Any, List
import warnings

def euler_decon_3d(
    field: Dict[str, Any],
    Fx: Dict[str, Any], 
    Fy: Dict[str, Any], 
    Fz: Dict[str, Any],
    window: int,
    SI: int,
    poly_degree: int = 0
) -> Dict[str, List[float]]:
    """
    3D Euler deconvolution using Reid et al. (1990) formulation.
    
    The Euler equation for 3D is:
    (x - x0) * dF/dx + (y - y0) * dF/dy + (z - z0) * dF/dz = N * (F - B)
    
    Where:
    - (x0, y0, z0) are source coordinates
    - N is the structural index (SI)
    - B is the base level
    - F is the field value
    - dF/dx, dF/dy, dF/dz are the field derivatives
    
    Args:
        field: Original field data dictionary
        Fx, Fy, Fz: Derivative data dictionaries or numpy arrays
        window: Window size for moving window analysis
        SI: Structural index (0=contact/dike, 1=dike/cylinder, 2=cylinder/sphere, 3=sphere)
        poly_degree: Polynomial interference degree (0=classical, 1,2=with polynomial terms)
        
    Returns:
        Dictionary with solution lists: X, Y, Z, SD, CN, Cerr
    """
    # Extract grid information
    G = field["grid"]
    rows, cols = field["rows"], field["cols"]
    Xmin, Xmax = field["minx"], field["maxx"]
    Ymin, Ymax = field["miny"], field["maxy"]
    
    # Calculate grid spacing
    dx = (Xmax - Xmin) / (cols - 1)
    dy = (Ymax - Ymin) / (rows - 1)
    
    # Create coordinate arrays
    XX = np.linspace(Xmin, Xmax, cols)
    YY = np.linspace(Ymin, Ymax, rows)
    
    # Extract derivative grids
    Fx_grid = Fx["grid"] if isinstance(Fx, dict) else Fx
    Fy_grid = Fy["grid"] if isinstance(Fy, dict) else Fy
    Fz_grid = Fz["grid"] if isinstance(Fz, dict) else Fz
    
    # Initialize output arrays
    solutions = {
        "X": [],
        "Y": [],
        "Z": [],
        "SD": [],
        "CN": [],
        "Cerr": []
    }
    
    # Moving window analysis
    for i in range(cols - window):
        for j in range(rows - window):
            try:
                # Build system of equations for current window
                A, b = _build_euler_system_3d(
                    i, j, window, XX, YY, G, Fx_grid, Fy_grid, Fz_grid, SI, poly_degree
                )
                
                if A is None or b is None:
                    continue
                
                # Solve using least squares
                xs, residuals, rank, s = np.linalg.lstsq(A, b, rcond=None)
                
                if len(xs) < 4:  # Need at least x0, y0, z0, B
                    continue
                
                # Extract solution parameters
                x0, y0, z0 = xs[0], xs[1], -xs[2]  # Note: z0 = -xs[2] for depth
                
                # Calculate statistics
                cond_num = _calculate_condition_number(A)
                std_dev = _calculate_standard_deviation(A, residuals if len(residuals) > 0 else 0)
                cooper_error = _calculate_cooper_error(
                    xs, i, j, window, XX, YY, G, Fx_grid, Fy_grid, Fz_grid, SI, poly_degree
                )
                
                # Apply acceptance criteria
                if _accept_solution_3d(x0, y0, z0, i, j, window, XX, YY):
                    solutions["X"].append(float(x0))
                    solutions["Y"].append(float(y0))
                    solutions["Z"].append(float(z0))
                    solutions["SD"].append(float(std_dev))
                    solutions["CN"].append(float(cond_num))
                    solutions["Cerr"].append(float(cooper_error))
                    
            except (np.linalg.LinAlgError, ValueError, RuntimeWarning):
                # Skip problematic windows
                continue
    
    return solutions

def _build_euler_system_3d(
    i: int, j: int, window: int,
    XX: np.ndarray, YY: np.ndarray, G: np.ndarray,
    Fx: np.ndarray, Fy: np.ndarray, Fz: np.ndarray,
    SI: int, poly_degree: int
) -> tuple[np.ndarray, np.ndarray]:
    """
    Build the system of equations A*x = b for 3D Euler deconvolution.
    
    The system is built from the Euler equation rearranged as:
    x0*dF/dx + y0*dF/dy + z0*dF/dz + N*B + [polynomial terms] = x*dF/dx + y*dF/dy + N*F
    """
    equations = []
    rhs = []
    
    for ki in range(window):
        for kj in range(window):
            ii, jj = i + ki, j + kj
            
            # Skip if indices out of bounds
            if ii >= len(XX) or jj >= len(YY):
                continue
                
            x = XX[ii]
            y = YY[jj]
            f = G[jj, ii]
            fx = Fx[jj, ii]
            fy = Fy[jj, ii]
            fz = Fz[jj, ii]
            
            # Check for invalid values
            if not all(np.isfinite([x, y, f, fx, fy, fz])):
                continue
            
            # Build equation coefficients based on polynomial degree
            if poly_degree == 0:
                # Classical Euler: [x0*fx, y0*fy, z0*fz, N*B] = x*fx + y*fy + N*f
                equation = [fx, fy, fz, SI]
                
            elif poly_degree == 1:
                # With linear polynomial interference
                equation = [fx, fy, fz, 1, x, y, x*y]
                
            elif poly_degree == 2:
                # With quadratic polynomial interference
                equation = [fx, fy, fz, 1, x, y, x*y, x*x, y*y, x*x*y, x*y*y]
                
            else:
                raise ValueError(f"Unsupported polynomial degree: {poly_degree}")
            
            # Right-hand side: x*fx + y*fy + SI*f
            rhs_value = x*fx + y*fy + SI*f
            
            equations.append(equation)
            rhs.append(rhs_value)
    
    if len(equations) < 4:  # Need at least 4 equations for 4 unknowns
        return None, None
    
    A = np.array(equations, dtype=float)
    b = np.array(rhs, dtype=float)
    
    return A, b

def _calculate_condition_number(A: np.ndarray) -> float:
    """Calculate condition number of matrix A."""
    try:
        U, s, Vt = np.linalg.svd(A, full_matrices=False)
        if len(s) == 0 or s[-1] <= 0:
            return np.inf
        return float(s[0] / s[-1])
    except:
        return np.inf

def _calculate_standard_deviation(A: np.ndarray, residual: float) -> float:
    """Calculate standard deviation of depth solution."""
    try:
        # Covariance matrix approximation
        ATA = A.T @ A
        cov = np.linalg.pinv(ATA)
        
        # Standard deviation of z0 (3rd parameter, index 2)
        if cov.shape[0] > 2 and cov.shape[1] > 2:
            variance = abs(cov[2, 2])
            return float(np.sqrt(variance))
        else:
            return np.inf
    except:
        return np.inf

def _calculate_cooper_error(
    xs: np.ndarray, i: int, j: int, window: int,
    XX: np.ndarray, YY: np.ndarray, G: np.ndarray,
    Fx: np.ndarray, Fy: np.ndarray, Fz: np.ndarray,
    SI: int, poly_degree: int
) -> float:
    """
    Calculate Cooper error (sum of equation residuals).
    
    This implements the error calculation from Cooper (2004) as used in regder2_0v5.m.
    """
    try:
        total_error = 0.0
        
        for ki in range(window):
            for kj in range(window):
                ii, jj = i + ki, j + kj
                
                if ii >= len(XX) or jj >= len(YY):
                    continue
                
                x = XX[ii]
                y = YY[jj]
                f = G[jj, ii]
                fx = Fx[jj, ii]
                fy = Fy[jj, ii]
                fz = Fz[jj, ii]
                
                if not all(np.isfinite([x, y, f, fx, fy, fz])):
                    continue
                
                # Calculate predicted vs actual based on polynomial degree
                if poly_degree == 0:
                    predicted = xs[0]*fx + xs[1]*fy + xs[2]*fz + SI*xs[3]
                    actual = x*fx + y*fy + SI*f
                    
                elif poly_degree == 1:
                    predicted = (xs[0]*fx + xs[1]*fy + xs[2]*fz + SI*xs[3] + 
                               SI*xs[4]*x + SI*xs[5]*y + SI*xs[6]*x*y)
                    actual = x*fx + y*fy + SI*f
                    
                elif poly_degree == 2:
                    predicted = (xs[0]*fx + xs[1]*fy + xs[2]*fz + SI*xs[3] + 
                               SI*xs[4]*x + SI*xs[5]*y + SI*xs[6]*x*y +
                               SI*xs[7]*x*x + SI*xs[8]*y*y + SI*xs[9]*x*x*y + SI*xs[10]*x*y*y)
                    actual = x*fx + y*fy + SI*f
                
                error = predicted - actual
                total_error += error
        
        return float(total_error)
        
    except:
        return np.inf

def _accept_solution_3d(
    x0: float, y0: float, z0: float,
    i: int, j: int, window: int,
    XX: np.ndarray, YY: np.ndarray
) -> bool:
    """
    Apply acceptance criteria for 3D Euler solutions.
    
    Solutions are rejected if:
    - Source position is outside the analysis window
    - Depth is positive (above surface)
    - Solution contains complex numbers
    """
    try:
        # Check for complex solutions
        if np.iscomplex(x0) or np.iscomplex(y0) or np.iscomplex(z0):
            return False
        
        # Check for NaN or infinite values
        if not all(np.isfinite([x0, y0, z0])):
            return False
        
        # Check if source is within window bounds
        x_min, x_max = XX[i], XX[i + window - 1]
        y_min, y_max = YY[j], YY[j + window - 1]
        
        if x0 < x_min or x0 > x_max:
            return False
        if y0 < y_min or y0 > y_max:
            return False
        
        # Check if depth is negative (below surface)
        if z0 > 0:
            return False
        
        return True
        
    except:
        return False

def validate_inputs_3d(
    field: Dict[str, Any],
    Fx: Dict[str, Any], 
    Fy: Dict[str, Any], 
    Fz: Dict[str, Any],
    window: int,
    SI: int
) -> bool:
    """
    Validate inputs for 3D Euler deconvolution.
    
    Returns:
        True if inputs are valid, False otherwise
    """
    try:
        # Check field data
        if not isinstance(field, dict) or "grid" not in field:
            return False
        
        # Check derivatives
        for deriv in [Fx, Fy, Fz]:
            if isinstance(deriv, dict):
                if "grid" not in deriv:
                    return False
            elif not isinstance(deriv, np.ndarray):
                return False
        
        # Check grid dimensions match
        G = field["grid"]
        Fx_grid = Fx["grid"] if isinstance(Fx, dict) else Fx
        Fy_grid = Fy["grid"] if isinstance(Fy, dict) else Fy
        Fz_grid = Fz["grid"] if isinstance(Fz, dict) else Fz
        
        if not all(arr.shape == G.shape for arr in [Fx_grid, Fy_grid, Fz_grid]):
            return False
        
        # Check parameters
        if window < 3 or window > min(G.shape):
            return False
        
        if SI < 0 or SI > 3:
            return False
        
        return True
        
    except:
        return False