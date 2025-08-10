"""
2D Euler Deconvolution

Implements the Thompson (1982) 2D Euler deconvolution algorithm for
profile data analysis. Based on the 2D implementation in regder2_0v5.m.
"""

from __future__ import annotations
import numpy as np
from typing import List, Dict
from src.edgrav.regularization import regularized_derivatives_2d

def euler_decon_2d(
    x: np.ndarray,
    f: np.ndarray, 
    window: int,
    SI: int,
    poly_degree: int = 0,
    alpha_x: float = 1e5,
    alpha_z: float = 1e7
) -> Dict[str, List[float]]:
    """
    2D Euler deconvolution using Thompson (1982) formulation.
    
    The 2D Euler equation is:
    (x - x0) * dF/dx + (z - z0) * dF/dz = N * (F - B)
    
    Where:
    - (x0, z0) are source coordinates (z0 is depth, negative)
    - N is the structural index (SI)
    - B is the base level
    - F is the field value
    - dF/dx, dF/dz are the field derivatives
    
    Args:
        x: Position array
        f: Field values array
        window: Window size for moving window analysis
        SI: Structural index (0=contact, 1=dike/cylinder, 2=cylinder)
        poly_degree: Polynomial interference degree (0=classical, 1,2=with polynomial)
        alpha_x: Regularization parameter for X derivative (if derivatives not provided)
        alpha_z: Regularization parameter for Z derivative (if derivatives not provided)
        
    Returns:
        Dictionary with solution lists: X, Z, SD, CN, Cerr
    """
    # Calculate regularized derivatives
    dx_prof, dz_prof = regularized_derivatives_2d(x, f, alpha_x, alpha_z)
    
    # Initialize output arrays
    solutions = {
        "X": [],
        "Z": [],
        "SD": [],
        "CN": [],
        "Cerr": []
    }
    
    # Moving window analysis
    m = len(x)
    for i in range(m - window):
        try:
            # Build system of equations for current window
            A, b = _build_euler_system_2d(
                i, window, x, f, dx_prof, dz_prof, SI, poly_degree
            )
            
            if A is None or b is None:
                continue
            
            # Solve using least squares (Moore-Penrose pseudoinverse)
            xs = np.linalg.pinv(A) @ b
            
            if len(xs) < 3:  # Need at least x0, z0, B
                continue
            
            # Extract solution parameters
            x0 = xs[0]
            z0 = -xs[1]  # Note: z0 = -xs[1] for depth (negative)
            
            # Calculate statistics
            cond_num = _calculate_condition_number_2d(A)
            std_dev = _calculate_standard_deviation_2d(A)
            cooper_error = _calculate_cooper_error_2d(
                xs, i, window, x, f, dx_prof, dz_prof, SI, poly_degree
            )
            
            # Apply acceptance criteria
            if _accept_solution_2d(x0, z0, i, window, x):
                solutions["X"].append(float(x0))
                solutions["Z"].append(float(z0))
                solutions["SD"].append(float(std_dev))
                solutions["CN"].append(float(cond_num))
                solutions["Cerr"].append(float(cooper_error))
                
        except (np.linalg.LinAlgError, ValueError):
            # Skip problematic windows
            continue
    
    return solutions

def _build_euler_system_2d(
    i: int, window: int,
    x: np.ndarray, f: np.ndarray, dx: np.ndarray, dz: np.ndarray,
    SI: int, poly_degree: int
) -> tuple[np.ndarray, np.ndarray]:
    """
    Build the system of equations A*x = b for 2D Euler deconvolution.
    
    The system is built from the Euler equation rearranged as:
    x0*dF/dx + z0*dF/dz + N*B + [polynomial terms] = x*dF/dx + N*F
    """
    equations = []
    rhs = []
    
    for k in range(window):
        idx = i + k
        
        # Skip if index out of bounds
        if idx >= len(x):
            continue
        
        pos = x[idx]
        field = f[idx]
        fx = dx[idx]
        fz = dz[idx]
        
        # Check for invalid values
        if not all(np.isfinite([pos, field, fx, fz])):
            continue
        
        # Build equation coefficients based on polynomial degree
        if poly_degree == 0:
            # Classical Euler: [x0*fx, z0*fz, N*B] = x*fx + N*f
            equation = [fx, fz, SI]
            
        elif poly_degree == 1:
            # With linear polynomial interference
            equation = [fx, fz, 1, pos]
            
        elif poly_degree == 2:
            # With quadratic polynomial interference  
            equation = [fx, fz, 1, pos, pos*pos]
            
        else:
            raise ValueError(f"Unsupported polynomial degree: {poly_degree}")
        
        # Right-hand side: x*fx + SI*f
        rhs_value = pos*fx + SI*field
        
        equations.append(equation)
        rhs.append(rhs_value)
    
    if len(equations) < 3:  # Need at least 3 equations for 3 unknowns
        return None, None
    
    A = np.array(equations, dtype=float)
    b = np.array(rhs, dtype=float)
    
    return A, b

def _calculate_condition_number_2d(A: np.ndarray) -> float:
    """Calculate condition number of matrix A."""
    try:
        return float(np.linalg.cond(A))
    except:
        return np.inf

def _calculate_standard_deviation_2d(A: np.ndarray) -> float:
    """Calculate standard deviation of depth solution."""
    try:
        # Inverse of normal equation matrix
        ATA = A.T @ A
        iA = np.linalg.inv(ATA)
        
        # Standard deviation of z0 (2nd parameter, index 1)
        if iA.shape[0] > 1 and iA.shape[1] > 1:
            variance = abs(iA[1, 1])
            return float(np.sqrt(variance))
        else:
            return np.inf
    except:
        return np.inf

def _calculate_cooper_error_2d(
    xs: np.ndarray, i: int, window: int,
    x: np.ndarray, f: np.ndarray, dx: np.ndarray, dz: np.ndarray,
    SI: int, poly_degree: int
) -> float:
    """
    Calculate Cooper error (sum of equation residuals) for 2D case.
    """
    try:
        total_error = 0.0
        
        for k in range(window):
            idx = i + k
            
            if idx >= len(x):
                continue
            
            pos = x[idx]
            field = f[idx]
            fx = dx[idx]
            fz = dz[idx]
            
            if not all(np.isfinite([pos, field, fx, fz])):
                continue
            
            # Calculate predicted vs actual based on polynomial degree
            if poly_degree == 0:
                predicted = xs[0]*fx + xs[1]*fz + xs[2]*SI
                actual = pos*fx + SI*field
                
            elif poly_degree == 1:
                predicted = xs[0]*fx + xs[1]*fz + xs[2]*SI + xs[3]*pos
                actual = pos*fx + SI*field
                
            elif poly_degree == 2:
                predicted = xs[0]*fx + xs[1]*fz + xs[2]*SI + xs[3]*pos + xs[4]*pos*pos
                actual = pos*fx + SI*field
            
            error = predicted - actual
            total_error += error
        
        return float(total_error)
        
    except:
        return np.inf

def _accept_solution_2d(
    x0: float, z0: float,
    i: int, window: int,
    x: np.ndarray
) -> bool:
    """
    Apply acceptance criteria for 2D Euler solutions.
    
    Solutions are rejected if:
    - Source position is outside the analysis window
    - Depth is positive (above surface)
    - Solution contains complex numbers
    """
    try:
        # Check for complex solutions
        if np.iscomplex(x0) or np.iscomplex(z0):
            return False
        
        # Check for NaN or infinite values
        if not all(np.isfinite([x0, z0])):
            return False
        
        # Check if source is within window bounds
        x_min = x[i]
        x_max = x[i + window - 1] if (i + window - 1) < len(x) else x[-1]
        
        if x0 < x_min or x0 > x_max:
            return False
        
        # Check if depth is negative (below surface)
        if z0 > 0:
            return False
        
        return True
        
    except:
        return False

def validate_inputs_2d(
    x: np.ndarray,
    f: np.ndarray,
    window: int,
    SI: int
) -> bool:
    """
    Validate inputs for 2D Euler deconvolution.
    
    Returns:
        True if inputs are valid, False otherwise
    """
    try:
        # Check array types and shapes
        if not isinstance(x, np.ndarray) or not isinstance(f, np.ndarray):
            return False
        
        if x.shape != f.shape:
            return False
        
        if len(x) < window + 2:  # Need enough points for analysis
            return False
        
        # Check for valid values
        if not (np.all(np.isfinite(x)) and np.all(np.isfinite(f))):
            return False
        
        # Check parameters
        if window < 3 or window > len(x) - 2:
            return False
        
        if SI < 0 or SI > 2:  # 2D supports 0, 1, 2
            return False
        
        return True
        
    except:
        return False

def process_profile_file(
    file_path: str,
    window: int = 10,
    SI: int = 1,
    poly_degree: int = 0,
    alpha_x: float = 1e5,
    alpha_z: float = 1e7
) -> Dict[str, List[float]]:
    """
    Process a profile data file and perform 2D Euler deconvolution.
    
    Args:
        file_path: Path to profile data file (2-column format: X, F)
        window: Window size
        SI: Structural index
        poly_degree: Polynomial degree
        alpha_x: X derivative regularization
        alpha_z: Z derivative regularization
        
    Returns:
        Dictionary with Euler solutions
    """
    try:
        # Read profile data (assuming space-separated 2-column format)
        data = np.loadtxt(file_path)
        
        if data.shape[1] < 2:
            raise ValueError("Profile file must have at least 2 columns (X, F)")
        
        x = data[:, 0]
        f = data[:, 1]
        
        # Validate inputs
        if not validate_inputs_2d(x, f, window, SI):
            raise ValueError("Invalid input parameters for 2D Euler deconvolution")
        
        # Perform Euler deconvolution
        solutions = euler_decon_2d(x, f, window, SI, poly_degree, alpha_x, alpha_z)
        
        return solutions
        
    except Exception as e:
        raise ValueError(f"Failed to process profile file: {str(e)}")