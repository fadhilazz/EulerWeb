"""
Visualization and Plotting

Creates Plotly-compatible data structures for web visualization
of gravity data, derivatives, and Euler deconvolution results.
"""

from __future__ import annotations
import numpy as np
import pandas as pd
from typing import Dict, Any, List, Optional, Union
import json

def create_plotly_data(
    data: Union[Dict[str, Any], pd.DataFrame, np.ndarray],
    plot_type: str = "contour",
    **kwargs
) -> Dict[str, Any]:
    """
    Create Plotly-compatible data structure for various plot types.
    
    Args:
        data: Input data (grid dictionary, DataFrame, or array)
        plot_type: Type of plot ('contour', 'heatmap', 'scatter3d', 'line', 'scatter')
        **kwargs: Additional plot parameters
        
    Returns:
        Dictionary with Plotly trace data and layout
    """
    if plot_type == "contour":
        return _create_contour_plot(data, **kwargs)
    elif plot_type == "heatmap":
        return _create_heatmap_plot(data, **kwargs)
    elif plot_type == "scatter3d":
        return _create_scatter3d_plot(data, **kwargs)
    elif plot_type == "line":
        return _create_line_plot(data, **kwargs)
    elif plot_type == "scatter":
        return _create_scatter_plot(data, **kwargs)
    elif plot_type == "surface":
        return _create_surface_plot(data, **kwargs)
    else:
        raise ValueError(f"Unsupported plot type: {plot_type}")

def _create_contour_plot(
    grid_data: Dict[str, Any], 
    title: str = "Gravity Data",
    colorscale: str = "RdBu",
    **kwargs
) -> Dict[str, Any]:
    """Create contour plot for grid data."""
    g = grid_data["grid"]
    nx, ny = grid_data["cols"], grid_data["rows"]
    
    # Create coordinate arrays
    x = np.linspace(grid_data["minx"], grid_data["maxx"], nx)
    y = np.linspace(grid_data["miny"], grid_data["maxy"], ny)
    
    trace = {
        "type": "contour",
        "x": x.tolist(),
        "y": y.tolist(),
        "z": g.tolist(),
        "colorscale": colorscale,
        "colorbar": {"title": "mGal"},
        "line": {"width": 0.5, "color": "black"},
        "contours": {
            "showlines": True,
            "labelfont": {"size": 10}
        }
    }
    
    layout = {
        "title": title,
        "xaxis": {"title": "X (m)"},
        "yaxis": {"title": "Y (m)"},
        "showlegend": False,
        "width": 800,
        "height": 600
    }
    
    return {
        "data": [trace],
        "layout": layout
    }

def _create_heatmap_plot(
    grid_data: Dict[str, Any],
    title: str = "Gravity Data",
    colorscale: str = "RdBu",
    **kwargs
) -> Dict[str, Any]:
    """Create heatmap plot for grid data."""
    g = grid_data["grid"]
    nx, ny = grid_data["cols"], grid_data["rows"]
    
    x = np.linspace(grid_data["minx"], grid_data["maxx"], nx)
    y = np.linspace(grid_data["miny"], grid_data["maxy"], ny)
    
    trace = {
        "type": "heatmap",
        "x": x.tolist(),
        "y": y.tolist(),
        "z": g.tolist(),
        "colorscale": colorscale,
        "colorbar": {"title": "mGal"}
    }
    
    layout = {
        "title": title,
        "xaxis": {"title": "X (m)"},
        "yaxis": {"title": "Y (m)"},
        "showlegend": False
    }
    
    return {
        "data": [trace],
        "layout": layout
    }

def _create_scatter3d_plot(
    df: pd.DataFrame,
    title: str = "Euler Solutions",
    color_col: str = "Z",
    **kwargs
) -> Dict[str, Any]:
    """Create 3D scatter plot for Euler solutions."""
    if "Y" in df.columns:
        # 3D solutions
        trace = {
            "type": "scatter3d",
            "x": df["X"].tolist(),
            "y": df["Y"].tolist(),
            "z": df["Z"].tolist(),
            "mode": "markers",
            "marker": {
                "size": 4,
                "color": df[color_col].tolist() if color_col in df.columns else df["Z"].tolist(),
                "colorscale": "Viridis",
                "colorbar": {"title": "Depth (m)"},
                "line": {"width": 0.5, "color": "black"}
            },
            "text": [f"X: {x:.1f}<br>Y: {y:.1f}<br>Z: {z:.1f}" 
                    for x, y, z in zip(df["X"], df["Y"], df["Z"])],
            "hovertemplate": "%{text}<extra></extra>"
        }
        
        layout = {
            "title": title,
            "scene": {
                "xaxis": {"title": "X (m)"},
                "yaxis": {"title": "Y (m)"},
                "zaxis": {"title": "Depth (m)", "autorange": "reversed"},
                "camera": {"eye": {"x": 1.5, "y": 1.5, "z": 1.5}}
            },
            "showlegend": False
        }
    else:
        # 2D solutions - create pseudo-3D with Y=0
        trace = {
            "type": "scatter3d",
            "x": df["X"].tolist(),
            "y": [0] * len(df),
            "z": df["Z"].tolist(),
            "mode": "markers",
            "marker": {
                "size": 6,
                "color": df[color_col].tolist() if color_col in df.columns else df["Z"].tolist(),
                "colorscale": "Viridis",
                "colorbar": {"title": "Depth (m)"}
            },
            "text": [f"X: {x:.1f}<br>Z: {z:.1f}" 
                    for x, z in zip(df["X"], df["Z"])],
            "hovertemplate": "%{text}<extra></extra>"
        }
        
        layout = {
            "title": title,
            "scene": {
                "xaxis": {"title": "X (m)"},
                "yaxis": {"title": "Y (m)", "range": [-1, 1]},
                "zaxis": {"title": "Depth (m)", "autorange": "reversed"}
            },
            "showlegend": False
        }
    
    return {
        "data": [trace],
        "layout": layout
    }

def _create_line_plot(
    data: Union[pd.DataFrame, Dict],
    title: str = "Profile Data",
    x_col: str = "X",
    y_col: str = None,
    **kwargs
) -> Dict[str, Any]:
    """Create line plot for profile data."""
    if isinstance(data, pd.DataFrame):
        x_data = data[x_col].tolist()
        if y_col is None:
            # Auto-detect y column
            y_col = [col for col in data.columns if col != x_col][0]
        y_data = data[y_col].tolist()
    else:
        # Assume it's arrays
        x_data = data.get("x", data.get("X", []))
        y_data = data.get("y", data.get("F", data.get("values", [])))
    
    trace = {
        "type": "scatter",
        "x": x_data,
        "y": y_data,
        "mode": "lines+markers",
        "line": {"width": 2},
        "marker": {"size": 4}
    }
    
    layout = {
        "title": title,
        "xaxis": {"title": "Distance (m)"},
        "yaxis": {"title": "Gravity (mGal)"},
        "showlegend": False
    }
    
    return {
        "data": [trace],
        "layout": layout
    }

def _create_scatter_plot(
    df: pd.DataFrame,
    title: str = "Scatter Plot",
    x_col: str = "X",
    y_col: str = "Z",
    color_col: str = None,
    **kwargs
) -> Dict[str, Any]:
    """Create 2D scatter plot."""
    trace = {
        "type": "scatter",
        "x": df[x_col].tolist(),
        "y": df[y_col].tolist(),
        "mode": "markers",
        "marker": {
            "size": 6,
            "line": {"width": 0.5, "color": "black"}
        }
    }
    
    if color_col and color_col in df.columns:
        trace["marker"]["color"] = df[color_col].tolist()
        trace["marker"]["colorscale"] = "Viridis"
        trace["marker"]["colorbar"] = {"title": color_col}
    
    layout = {
        "title": title,
        "xaxis": {"title": x_col},
        "yaxis": {"title": y_col},
        "showlegend": False
    }
    
    return {
        "data": [trace],
        "layout": layout
    }

def _create_surface_plot(
    grid_data: Dict[str, Any],
    title: str = "Surface Plot",
    colorscale: str = "RdBu",
    **kwargs
) -> Dict[str, Any]:
    """Create 3D surface plot."""
    g = grid_data["grid"]
    nx, ny = grid_data["cols"], grid_data["rows"]
    
    x = np.linspace(grid_data["minx"], grid_data["maxx"], nx)
    y = np.linspace(grid_data["miny"], grid_data["maxy"], ny)
    
    trace = {
        "type": "surface",
        "x": x.tolist(),
        "y": y.tolist(),
        "z": g.tolist(),
        "colorscale": colorscale,
        "colorbar": {"title": "mGal"}
    }
    
    layout = {
        "title": title,
        "scene": {
            "xaxis": {"title": "X (m)"},
            "yaxis": {"title": "Y (m)"},
            "zaxis": {"title": "Gravity (mGal)"}
        },
        "showlegend": False
    }
    
    return {
        "data": [trace],
        "layout": layout
    }

def create_norm_curve_plot(
    alphas: np.ndarray,
    c_norms: Dict[str, np.ndarray],
    optimal_alphas: Dict[str, float] = None,
    title: str = "C-Norm vs Alpha"
) -> Dict[str, Any]:
    """
    Create plot for C-norm curves used in alpha selection.
    
    Args:
        alphas: Alpha values array
        c_norms: Dictionary with c-norm arrays for each derivative
        optimal_alphas: Dictionary with optimal alpha values
        title: Plot title
        
    Returns:
        Plotly data structure
    """
    traces = []
    colors = {"x": "red", "y": "green", "z": "blue"}
    
    for deriv, norms in c_norms.items():
        trace = {
            "type": "scatter",
            "x": alphas.tolist(),
            "y": norms.tolist(),
            "mode": "lines",
            "name": f"{deriv.upper()}-derivative",
            "line": {"color": colors.get(deriv, "black"), "width": 2},
            "xaxis": "x",
            "yaxis": "y"
        }
        traces.append(trace)
        
        # Add optimal alpha marker if provided
        if optimal_alphas and deriv in optimal_alphas and optimal_alphas[deriv] is not None:
            opt_alpha = optimal_alphas[deriv]
            # Find corresponding norm value
            idx = np.argmin(np.abs(alphas - opt_alpha))
            opt_norm = norms[idx]
            
            opt_trace = {
                "type": "scatter",
                "x": [opt_alpha],
                "y": [opt_norm],
                "mode": "markers",
                "name": f"Optimal α ({deriv})",
                "marker": {
                    "color": colors.get(deriv, "black"),
                    "size": 12,
                    "symbol": "diamond",
                    "line": {"color": "white", "width": 2}
                },
                "showlegend": True
            }
            traces.append(opt_trace)
    
    layout = {
        "title": title,
        "xaxis": {
            "title": "Alpha",
            "type": "log",
            "showgrid": True
        },
        "yaxis": {
            "title": "C-Norm",
            "type": "log",
            "showgrid": True
        },
        "showlegend": True,
        "width": 800,
        "height": 500
    }
    
    return {
        "data": traces,
        "layout": layout
    }

def create_statistics_histograms(
    df: pd.DataFrame,
    columns: List[str] = None,
    title: str = "Solution Statistics"
) -> Dict[str, Any]:
    """
    Create histograms for solution statistics.
    
    Args:
        df: DataFrame with Euler solutions
        columns: Columns to plot histograms for
        title: Plot title
        
    Returns:
        Plotly data structure with subplots
    """
    if columns is None:
        columns = ["SD", "CN", "Cerr"]
    
    # Filter columns that exist in DataFrame
    columns = [col for col in columns if col in df.columns]
    
    if not columns:
        raise ValueError("No valid columns found for histograms")
    
    traces = []
    
    for i, col in enumerate(columns):
        trace = {
            "type": "histogram",
            "x": df[col].tolist(),
            "name": col,
            "xaxis": f"x{i+1}" if i > 0 else "x",
            "yaxis": f"y{i+1}" if i > 0 else "y",
            "nbinsx": 30
        }
        traces.append(trace)
    
    # Create subplot layout
    n_plots = len(columns)
    layout = {
        "title": title,
        "showlegend": False,
        "width": 1200,
        "height": 400 * ((n_plots + 2) // 3)  # Arrange in rows of 3
    }
    
    # Add subplot axes
    for i, col in enumerate(columns):
        row = i // 3
        col_pos = i % 3
        
        x_domain = [col_pos * 0.33 + 0.02, (col_pos + 1) * 0.33 - 0.02]
        y_domain = [1 - (row + 1) * (1/((n_plots + 2) // 3)) + 0.02, 
                   1 - row * (1/((n_plots + 2) // 3)) - 0.02]
        
        if i == 0:
            layout["xaxis"] = {"domain": x_domain, "title": col}
            layout["yaxis"] = {"domain": y_domain, "title": "Count"}
        else:
            layout[f"xaxis{i+1}"] = {"domain": x_domain, "title": col}
            layout[f"yaxis{i+1}"] = {"domain": y_domain, "title": "Count"}
    
    return {
        "data": traces,
        "layout": layout
    }

def create_comparison_plot(
    original_data: Dict[str, Any],
    derivative_data: Dict[str, Any],
    title: str = "Original vs Derivative"
) -> Dict[str, Any]:
    """
    Create side-by-side comparison plot.
    
    Args:
        original_data: Original field data
        derivative_data: Derivative data
        title: Plot title
        
    Returns:
        Plotly subplot data structure
    """
    # Create two contour plots side by side
    traces = []
    
    # Original data
    g_orig = original_data["grid"]
    x_orig = np.linspace(original_data["minx"], original_data["maxx"], original_data["cols"])
    y_orig = np.linspace(original_data["miny"], original_data["maxy"], original_data["rows"])
    
    trace1 = {
        "type": "contour",
        "x": x_orig.tolist(),
        "y": y_orig.tolist(),
        "z": g_orig.tolist(),
        "colorscale": "RdBu",
        "xaxis": "x",
        "yaxis": "y",
        "showscale": False
    }
    traces.append(trace1)
    
    # Derivative data
    g_deriv = derivative_data["grid"]
    x_deriv = np.linspace(derivative_data["minx"], derivative_data["maxx"], derivative_data["cols"])
    y_deriv = np.linspace(derivative_data["miny"], derivative_data["maxy"], derivative_data["rows"])
    
    trace2 = {
        "type": "contour",
        "x": x_deriv.tolist(),
        "y": y_deriv.tolist(),
        "z": g_deriv.tolist(),
        "colorscale": "RdBu",
        "xaxis": "x2",
        "yaxis": "y2",
        "colorbar": {"title": "mGal/m"}
    }
    traces.append(trace2)
    
    layout = {
        "title": title,
        "xaxis": {
            "domain": [0, 0.45],
            "title": "X (m)",
            "anchor": "y"
        },
        "yaxis": {
            "domain": [0, 1],
            "title": "Y (m)",
            "anchor": "x"
        },
        "xaxis2": {
            "domain": [0.55, 1],
            "title": "X (m)",
            "anchor": "y2"
        },
        "yaxis2": {
            "domain": [0, 1],
            "title": "Y (m)",
            "anchor": "x2"
        },
        "showlegend": False,
        "width": 1000,
        "height": 500
    }
    
    return {
        "data": traces,
        "layout": layout
    }