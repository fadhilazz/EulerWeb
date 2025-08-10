"""
Synthetic Data Generation

Generates synthetic gravity and magnetic data for testing and validation
of the Euler deconvolution algorithms. Includes various source geometries
and noise models compatible with the original MATLAB test data.
"""

from __future__ import annotations
import numpy as np
from typing import Tuple, Dict, Any, Optional
from scipy.interpolate import griddata

# Physical constants (in SI units, but scaled for synthetic modeling)
G_CONST = 6.674e-11  # Gravitational constant
MU_0 = 4 * np.pi * 1e-7  # Magnetic permeability

def synth_cylinder_profile(
    n: int = 501,
    dx: float = 1.0,
    radius: float = 10.0,
    depth: float = 21.0,
    density: float = 500.0,
    noise_pct: float = 5.0,
    x_center: float = 0.0
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Generate synthetic gravity profile for horizontal infinite cylinder.
    
    This creates a 2D gravity anomaly compatible with cyl5noise.dat
    from the original MATLAB implementation.
    
    Args:
        n: Number of profile points
        dx: Profile spacing
        radius: Cylinder radius
        depth: Cylinder depth (positive, below surface)
        density: Density contrast (kg/m³)
        noise_pct: Noise percentage
        x_center: Horizontal position of cylinder center
        
    Returns:
        Tuple of (x_coords, gravity_values)
    """
    # Create position array centered around x_center
    x = (np.arange(n) - (n // 2)) * dx + x_center
    
    # Calculate horizontal distance from cylinder center
    r_horizontal = x - x_center
    
    # Gravity anomaly for infinite horizontal cylinder (2D)
    # Formula: g = 2 * G * density * R² * depth / (r² + depth²)
    # Simplified with scaling factor for synthetic modeling
    k = G_CONST * density * radius**2 * 1e9  # Scale factor for mGal units
    
    g = k * (2 * depth) / (r_horizontal**2 + depth**2)
    
    # Add noise if specified
    if noise_pct > 0:
        sigma = (noise_pct / 100.0) * np.std(g)
        noise = np.random.normal(0, sigma, size=g.shape)
        g = g + noise
    
    return x, g

def synth_sphere_profile(
    n: int = 501,
    dx: float = 1.0,
    radius: float = 10.0,
    depth: float = 21.0,
    density: float = 500.0,
    noise_pct: float = 5.0,
    x_center: float = 0.0
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Generate synthetic gravity profile for sphere.
    
    Args:
        n: Number of profile points
        dx: Profile spacing
        radius: Sphere radius
        depth: Sphere center depth
        density: Density contrast
        noise_pct: Noise percentage
        x_center: Horizontal position of sphere center
        
    Returns:
        Tuple of (x_coords, gravity_values)
    """
    x = (np.arange(n) - (n // 2)) * dx + x_center
    r_horizontal = x - x_center
    
    # Total distance from sphere center
    r_total = np.sqrt(r_horizontal**2 + depth**2)
    
    # Gravity anomaly for sphere
    # Formula: g = G * M / r² * (depth / r)
    # Where M = (4/3) * π * R³ * density
    mass = (4/3) * np.pi * radius**3 * density
    k = G_CONST * mass * 1e9  # Scale factor
    
    g = k * depth / (r_total**3)
    
    # Add noise
    if noise_pct > 0:
        sigma = (noise_pct / 100.0) * np.std(g)
        g = g + np.random.normal(0, sigma, size=g.shape)
    
    return x, g

def synth_dike_profile(
    n: int = 501,
    dx: float = 1.0,
    thickness: float = 5.0,
    depth_top: float = 10.0,
    depth_bottom: float = 50.0,
    density: float = 500.0,
    noise_pct: float = 5.0,
    x_center: float = 0.0
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Generate synthetic gravity profile for vertical dike.
    
    Args:
        n: Number of profile points
        dx: Profile spacing
        thickness: Dike thickness
        depth_top: Depth to top of dike
        depth_bottom: Depth to bottom of dike
        density: Density contrast
        noise_pct: Noise percentage
        x_center: Horizontal position of dike center
        
    Returns:
        Tuple of (x_coords, gravity_values)
    """
    x = (np.arange(n) - (n // 2)) * dx + x_center
    r = x - x_center
    
    # Simplified dike formula (approximation)
    # More complex formulation would use atan functions
    k = 2 * G_CONST * density * thickness * 1e9
    
    # Approximate as difference of two semi-infinite slabs
    g1 = k * np.arctan((thickness/2) / np.sqrt(r**2 + depth_top**2))
    g2 = k * np.arctan((thickness/2) / np.sqrt(r**2 + depth_bottom**2))
    
    g = g1 - g2
    
    # Add noise
    if noise_pct > 0:
        sigma = (noise_pct / 100.0) * np.std(g)
        g = g + np.random.normal(0, sigma, size=g.shape)
    
    return x, g

def synth_cylinder_grid(
    nx: int = 64,
    ny: int = 64,
    dx: float = 1000.0,
    dy: float = 1000.0,
    radius: float = 5000.0,
    depth: float = 10000.0,
    density: float = 500.0,
    noise_pct: float = 2.0,
    x_center: float = 0.0,
    y_center: float = 0.0
) -> Dict[str, Any]:
    """
    Generate synthetic 2D gravity grid for vertical cylinder.
    
    Args:
        nx, ny: Grid dimensions
        dx, dy: Grid spacing
        radius: Cylinder radius
        depth: Cylinder depth
        density: Density contrast
        noise_pct: Noise percentage
        x_center, y_center: Cylinder center coordinates
        
    Returns:
        Grid data dictionary compatible with Surfer format
    """
    # Create coordinate arrays
    x = np.linspace(-nx*dx/2, nx*dx/2, nx) + x_center
    y = np.linspace(-ny*dy/2, ny*dy/2, ny) + y_center
    
    X, Y = np.meshgrid(x, y)
    
    # Distance from cylinder center
    R = np.sqrt((X - x_center)**2 + (Y - y_center)**2)
    
    # Gravity anomaly for vertical cylinder
    # Formula: g = 2π * G * density * R² * depth / (R² + depth²)
    k = 2 * np.pi * G_CONST * density * radius**2 * 1e9
    
    g = k * depth / (R**2 + depth**2)
    
    # Add noise
    if noise_pct > 0:
        sigma = (noise_pct / 100.0) * np.std(g)
        noise = np.random.normal(0, sigma, size=g.shape)
        g = g + noise
    
    # Create grid data dictionary
    grid_data = {
        "grid": g,
        "cols": nx,
        "rows": ny,
        "minx": float(x.min()),
        "maxx": float(x.max()),
        "miny": float(y.min()),
        "maxy": float(y.max())
    }
    
    return grid_data

def synth_sphere_grid(
    nx: int = 64,
    ny: int = 64,
    dx: float = 1000.0,
    dy: float = 1000.0,
    radius: float = 3000.0,
    depth: float = 8000.0,
    density: float = 500.0,
    noise_pct: float = 2.0,
    x_center: float = 0.0,
    y_center: float = 0.0
) -> Dict[str, Any]:
    """
    Generate synthetic 2D gravity grid for sphere.
    
    Similar to synth_cylinder_grid but for spherical source.
    """
    x = np.linspace(-nx*dx/2, nx*dx/2, nx) + x_center
    y = np.linspace(-ny*dy/2, ny*dy/2, ny) + y_center
    
    X, Y = np.meshgrid(x, y)
    
    # Distance from sphere center
    R = np.sqrt((X - x_center)**2 + (Y - y_center)**2 + depth**2)
    
    # Gravity anomaly for sphere
    mass = (4/3) * np.pi * radius**3 * density
    k = G_CONST * mass * 1e9
    
    g = k * depth / (R**3)
    
    # Add noise
    if noise_pct > 0:
        sigma = (noise_pct / 100.0) * np.std(g)
        g = g + np.random.normal(0, sigma, size=g.shape)
    
    grid_data = {
        "grid": g,
        "cols": nx,
        "rows": ny,
        "minx": float(x.min()),
        "maxx": float(x.max()),
        "miny": float(y.min()),
        "maxy": float(y.max())
    }
    
    return grid_data

def synth_multiple_sources_grid(
    nx: int = 64,
    ny: int = 64,
    dx: float = 1000.0,
    dy: float = 1000.0,
    sources: list = None,
    noise_pct: float = 2.0
) -> Dict[str, Any]:
    """
    Generate synthetic grid with multiple sources.
    
    Args:
        nx, ny: Grid dimensions
        dx, dy: Grid spacing
        sources: List of source dictionaries with parameters
        noise_pct: Noise percentage
        
    Returns:
        Combined grid data dictionary
    """
    if sources is None:
        # Default: two cylinders at different positions
        sources = [
            {"type": "cylinder", "x": -10000, "y": 5000, "radius": 3000, "depth": 8000, "density": 400},
            {"type": "sphere", "x": 8000, "y": -3000, "radius": 2000, "depth": 12000, "density": 600}
        ]
    
    # Create coordinate arrays
    x = np.linspace(-nx*dx/2, nx*dx/2, nx)
    y = np.linspace(-ny*dy/2, ny*dy/2, ny)
    
    # Initialize combined gravity field
    g_total = np.zeros((ny, nx))
    
    # Add each source
    for source in sources:
        if source["type"] == "cylinder":
            grid = synth_cylinder_grid(
                nx, ny, dx, dy,
                radius=source["radius"],
                depth=source["depth"],
                density=source["density"],
                noise_pct=0,  # Add noise only once at the end
                x_center=source["x"],
                y_center=source["y"]
            )
        elif source["type"] == "sphere":
            grid = synth_sphere_grid(
                nx, ny, dx, dy,
                radius=source["radius"],
                depth=source["depth"],
                density=source["density"],
                noise_pct=0,
                x_center=source["x"],
                y_center=source["y"]
            )
        else:
            continue  # Skip unknown source types
        
        g_total += grid["grid"]
    
    # Add noise to combined field
    if noise_pct > 0:
        sigma = (noise_pct / 100.0) * np.std(g_total)
        noise = np.random.normal(0, sigma, size=g_total.shape)
        g_total += noise
    
    grid_data = {
        "grid": g_total,
        "cols": nx,
        "rows": ny,
        "minx": float(x.min()),
        "maxx": float(x.max()),
        "miny": float(y.min()),
        "maxy": float(y.max())
    }
    
    return grid_data

def grid_from_points(
    x: np.ndarray, 
    y: np.ndarray, 
    v: np.ndarray, 
    nx: int = 100, 
    ny: int = 100,
    method: str = "linear"
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Interpolate scattered points to regular grid.
    
    Args:
        x, y: Coordinate arrays
        v: Value array
        nx, ny: Output grid dimensions
        method: Interpolation method ('linear', 'nearest', 'cubic')
        
    Returns:
        Tuple of (X_grid, Y_grid, V_grid)
    """
    # Create regular grid
    xi = np.linspace(x.min(), x.max(), nx)
    yi = np.linspace(y.min(), y.max(), ny)
    X, Y = np.meshgrid(xi, yi)
    
    # Interpolate values
    V = griddata((x, y), v, (X, Y), method=method, fill_value=0.0)
    
    return X, Y, V

def add_regional_trend(
    grid_data: Dict[str, Any],
    trend_type: str = "linear",
    trend_params: Optional[Dict] = None
) -> Dict[str, Any]:
    """
    Add regional trend to synthetic data.
    
    Args:
        grid_data: Input grid data
        trend_type: Type of trend ('linear', 'quadratic', 'planar')
        trend_params: Trend parameters
        
    Returns:
        Grid data with added trend
    """
    if trend_params is None:
        trend_params = {"gradient_x": 0.001, "gradient_y": 0.0005}
    
    g = grid_data["grid"].copy()
    nx, ny = grid_data["cols"], grid_data["rows"]
    
    # Create coordinate arrays
    x = np.linspace(grid_data["minx"], grid_data["maxx"], nx)
    y = np.linspace(grid_data["miny"], grid_data["maxy"], ny)
    X, Y = np.meshgrid(x, y)
    
    # Add trend based on type
    if trend_type == "linear":
        trend = (trend_params.get("gradient_x", 0) * X + 
                trend_params.get("gradient_y", 0) * Y +
                trend_params.get("offset", 0))
    
    elif trend_type == "quadratic":
        trend = (trend_params.get("a", 0) * X**2 +
                trend_params.get("b", 0) * Y**2 +
                trend_params.get("c", 0) * X * Y +
                trend_params.get("d", 0) * X +
                trend_params.get("e", 0) * Y +
                trend_params.get("f", 0))
    
    else:
        trend = np.zeros_like(g)
    
    # Add trend to data
    result = grid_data.copy()
    result["grid"] = g + trend
    
    return result

def create_test_dataset(
    dataset_name: str = "bram_synthetic",
    nx: int = 64,
    ny: int = 64
) -> Dict[str, Any]:
    """
    Create standardized test dataset for validation.
    
    Args:
        dataset_name: Name of test dataset to create
        nx, ny: Grid dimensions
        
    Returns:
        Test grid data
    """
    if dataset_name == "bram_synthetic":
        # Recreate something similar to bram.grd
        sources = [
            {"type": "cylinder", "x": -5000, "y": 8000, "radius": 4000, "depth": 15000, "density": 300},
            {"type": "sphere", "x": 10000, "y": -5000, "radius": 3000, "depth": 12000, "density": -200},
            {"type": "cylinder", "x": 0, "y": 0, "radius": 2000, "depth": 8000, "density": 500}
        ]
        
        grid = synth_multiple_sources_grid(
            nx=nx, ny=ny, dx=2000, dy=2000,
            sources=sources, noise_pct=3.0
        )
        
        # Add regional trend
        grid = add_regional_trend(
            grid, "linear", 
            {"gradient_x": 0.0001, "gradient_y": -0.00005, "offset": 5.0}
        )
        
    elif dataset_name == "cylinder_test":
        # Simple single cylinder
        grid = synth_cylinder_grid(
            nx=nx, ny=ny, dx=1000, dy=1000,
            radius=3000, depth=10000, density=400, noise_pct=5.0
        )
        
    else:
        raise ValueError(f"Unknown test dataset: {dataset_name}")
    
    return grid