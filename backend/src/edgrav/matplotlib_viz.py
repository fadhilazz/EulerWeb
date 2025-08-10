"""
Matplotlib-based visualizations for terminal interface.
Creates static plots for gravity data, derivatives, and Euler deconvolution results.
"""

from __future__ import annotations
import numpy as np
import pandas as pd
from typing import Dict, Any, List, Optional, Union, Tuple
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from matplotlib.patches import Rectangle
import os

def plot_gravity_map(
    grid_data: Dict[str, Any], 
    title: str = "Gravity Anomaly Map",
    save_path: str = None,
    show: bool = True,
    figsize: Tuple[int, int] = (12, 10)
) -> str:
    """
    Create gravity anomaly contour map using matplotlib.
    
    Args:
        grid_data: Dictionary with grid data
        title: Plot title
        save_path: Path to save figure (optional)
        show: Whether to display the plot
        figsize: Figure size tuple
        
    Returns:
        Path to saved figure or None
    """
    fig, ax = plt.subplots(figsize=figsize)
    
    # Extract data
    g = grid_data["grid"]
    nx, ny = grid_data["cols"], grid_data["rows"]
    
    # Create coordinate arrays
    x = np.linspace(grid_data["minx"], grid_data["maxx"], nx)
    y = np.linspace(grid_data["miny"], grid_data["maxy"], ny)
    X, Y = np.meshgrid(x, y)
    
    # Create contour plot
    levels = 20
    contour_filled = ax.contourf(X, Y, g, levels=levels, cmap='RdBu_r', extend='both')
    contour_lines = ax.contour(X, Y, g, levels=levels, colors='black', alpha=0.3, linewidths=0.5)
    
    # Add colorbar
    cbar = plt.colorbar(contour_filled, ax=ax, shrink=0.8)
    cbar.set_label('Gravity Anomaly (mGal)', rotation=270, labelpad=20)
    
    # Add contour labels
    ax.clabel(contour_lines, inline=True, fontsize=8, fmt='%.1f')
    
    # Formatting
    ax.set_xlabel('Easting (m)')
    ax.set_ylabel('Northing (m)')
    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.grid(True, alpha=0.3)
    ax.set_aspect('equal', adjustable='box')
    
    # Add statistics text
    stats_text = f"Min: {g.min():.2f} mGal\nMax: {g.max():.2f} mGal\nMean: {g.mean():.2f} mGal"
    ax.text(0.02, 0.98, stats_text, transform=ax.transAxes, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    
    plt.tight_layout()
    
    # Save if requested
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"💾 Gravity map saved to: {save_path}")
    
    if show:
        plt.show()
    else:
        plt.close()
    
    return save_path

def plot_euler_solutions_map(
    df: pd.DataFrame,
    grid_data: Dict[str, Any] = None,
    color_by: str = "Z",
    title: str = "Euler Deconvolution Solutions",
    save_path: str = None,
    show: bool = True,
    figsize: Tuple[int, int] = (12, 10)
) -> str:
    """
    Plot Euler deconvolution solutions on a map.
    
    Args:
        df: DataFrame with Euler solutions
        grid_data: Optional background gravity data
        color_by: Column to color points by
        title: Plot title
        save_path: Path to save figure
        show: Whether to display the plot
        figsize: Figure size
        
    Returns:
        Path to saved figure
    """
    fig, ax = plt.subplots(figsize=figsize)
    
    # Plot background gravity if provided
    if grid_data is not None:
        g = grid_data["grid"]
        nx, ny = grid_data["cols"], grid_data["rows"]
        x = np.linspace(grid_data["minx"], grid_data["maxx"], nx)
        y = np.linspace(grid_data["miny"], grid_data["maxy"], ny)
        X, Y = np.meshgrid(x, y)
        
        # Background contours
        contour = ax.contourf(X, Y, g, levels=15, cmap='gray', alpha=0.3)
        ax.contour(X, Y, g, levels=15, colors='gray', alpha=0.5, linewidths=0.3)
    
    # Plot Euler solutions
    if color_by in df.columns:
        scatter = ax.scatter(df['X'], df['Y'], c=df[color_by], cmap='viridis', 
                           s=30, alpha=0.7, edgecolors='black', linewidth=0.5)
        cbar = plt.colorbar(scatter, ax=ax, shrink=0.8)
        
        if color_by == 'Z':
            cbar.set_label('Depth (m)', rotation=270, labelpad=20)
        elif color_by == 'SD':
            cbar.set_label('Standard Deviation', rotation=270, labelpad=20)
        elif color_by == 'CN':
            cbar.set_label('Condition Number', rotation=270, labelpad=20)
        else:
            cbar.set_label(color_by, rotation=270, labelpad=20)
    else:
        ax.scatter(df['X'], df['Y'], c='red', s=30, alpha=0.7, 
                  edgecolors='black', linewidth=0.5)
    
    # Formatting
    ax.set_xlabel('Easting (m)')
    ax.set_ylabel('Northing (m)')
    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.grid(True, alpha=0.3)
    ax.set_aspect('equal', adjustable='box')
    
    # Add statistics
    if len(df) > 0:
        stats_text = f"Solutions: {len(df)}\n"
        if 'Z' in df.columns:
            stats_text += f"Depth range: {df['Z'].min():.0f} to {df['Z'].max():.0f} m\n"
            stats_text += f"Mean depth: {df['Z'].mean():.0f} m"
        
        ax.text(0.02, 0.98, stats_text, transform=ax.transAxes, verticalalignment='top',
                bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    
    plt.tight_layout()
    
    # Save if requested
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"💾 Euler solutions map saved to: {save_path}")
    
    if show:
        plt.show()
    else:
        plt.close()
    
    return save_path

def plot_derivatives_maps(
    dx: np.ndarray, dy: np.ndarray, dz: np.ndarray,
    meta: Dict[str, Any],
    title_prefix: str = "Gravity Derivatives",
    save_prefix: str = None,
    show: bool = True,
    figsize: Tuple[int, int] = (15, 5)
) -> List[str]:
    """
    Plot X, Y, Z derivatives as separate subplots.
    
    Args:
        dx, dy, dz: Derivative arrays
        meta: Metadata with coordinate info
        title_prefix: Prefix for plot titles
        save_prefix: Prefix for saved filenames
        show: Whether to display plots
        figsize: Figure size
        
    Returns:
        List of saved file paths
    """
    fig, axes = plt.subplots(1, 3, figsize=figsize)
    derivatives = [dx, dy, dz]
    labels = ['X-derivative', 'Y-derivative', 'Z-derivative']
    cmaps = ['seismic', 'seismic', 'plasma']
    saved_paths = []
    
    # Create coordinate arrays
    x = np.linspace(meta["minx"], meta["maxx"], meta["cols"])
    y = np.linspace(meta["miny"], meta["maxy"], meta["rows"])
    X, Y = np.meshgrid(x, y)
    
    for i, (deriv, label, cmap) in enumerate(zip(derivatives, labels, cmaps)):
        ax = axes[i]
        
        # Plot derivative
        im = ax.contourf(X, Y, deriv, levels=20, cmap=cmap)
        ax.contour(X, Y, deriv, levels=20, colors='black', alpha=0.3, linewidths=0.3)
        
        # Colorbar
        cbar = plt.colorbar(im, ax=ax, shrink=0.8)
        cbar.set_label('mGal/m', rotation=270, labelpad=15)
        
        # Formatting
        ax.set_xlabel('Easting (m)')
        ax.set_ylabel('Northing (m)')
        ax.set_title(f'{title_prefix} - {label}')
        ax.grid(True, alpha=0.3)
        ax.set_aspect('equal', adjustable='box')
        
        # Add statistics
        stats_text = f"Min: {deriv.min():.6f}\nMax: {deriv.max():.6f}"
        ax.text(0.02, 0.98, stats_text, transform=ax.transAxes, verticalalignment='top',
                bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    
    plt.tight_layout()
    
    # Save if requested
    if save_prefix:
        save_path = f"{save_prefix}_derivatives.png"
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        saved_paths.append(save_path)
        print(f"💾 Derivatives plot saved to: {save_path}")
    
    if show:
        plt.show()
    else:
        plt.close()
    
    return saved_paths

def plot_depth_histogram(
    df: pd.DataFrame,
    title: str = "Depth Distribution",
    save_path: str = None,
    show: bool = True,
    figsize: Tuple[int, int] = (10, 6)
) -> str:
    """
    Plot histogram of depth values.
    
    Args:
        df: DataFrame with Euler solutions
        title: Plot title
        save_path: Path to save figure
        show: Whether to display plot
        figsize: Figure size
        
    Returns:
        Path to saved figure
    """
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=figsize)
    
    # Depth histogram
    depths = df['Z']
    ax1.hist(depths, bins=30, alpha=0.7, color='skyblue', edgecolor='black')
    ax1.set_xlabel('Depth (m)')
    ax1.set_ylabel('Frequency')
    ax1.set_title('Depth Distribution')
    ax1.grid(True, alpha=0.3)
    
    # Add statistics
    stats_text = f"Count: {len(depths)}\nMean: {depths.mean():.1f} m\nStd: {depths.std():.1f} m"
    ax1.text(0.02, 0.98, stats_text, transform=ax1.transAxes, verticalalignment='top',
             bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    
    # Standard deviation histogram
    if 'SD' in df.columns:
        sds = df['SD']
        ax2.hist(sds, bins=30, alpha=0.7, color='lightcoral', edgecolor='black')
        ax2.set_xlabel('Standard Deviation')
        ax2.set_ylabel('Frequency')
        ax2.set_title('Standard Deviation Distribution')
        ax2.grid(True, alpha=0.3)
        
        stats_text = f"Count: {len(sds)}\nMean: {sds.mean():.2f}\nStd: {sds.std():.2f}"
        ax2.text(0.02, 0.98, stats_text, transform=ax2.transAxes, verticalalignment='top',
                 bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    
    plt.tight_layout()
    
    # Save if requested
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"💾 Histogram saved to: {save_path}")
    
    if show:
        plt.show()
    else:
        plt.close()
    
    return save_path

def plot_profile_data(
    x: np.ndarray,
    g: np.ndarray,
    title: str = "Gravity Profile",
    save_path: str = None,
    show: bool = True,
    figsize: Tuple[int, int] = (12, 6)
) -> str:
    """
    Plot 1D gravity profile data.
    
    Args:
        x: Distance array
        g: Gravity array
        title: Plot title
        save_path: Path to save figure
        show: Whether to display plot
        figsize: Figure size
        
    Returns:
        Path to saved figure
    """
    fig, ax = plt.subplots(figsize=figsize)
    
    # Plot profile
    ax.plot(x, g, 'b-', linewidth=2, label='Gravity')
    ax.scatter(x[::5], g[::5], c='red', s=20, alpha=0.7, zorder=5)
    
    # Formatting
    ax.set_xlabel('Distance (m)')
    ax.set_ylabel('Gravity (mGal)')
    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.grid(True, alpha=0.3)
    ax.legend()
    
    # Add statistics
    stats_text = f"Points: {len(x)}\nMin: {g.min():.3f} mGal\nMax: {g.max():.3f} mGal\nMean: {g.mean():.3f} mGal"
    ax.text(0.02, 0.98, stats_text, transform=ax.transAxes, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    
    plt.tight_layout()
    
    # Save if requested
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"💾 Profile plot saved to: {save_path}")
    
    if show:
        plt.show()
    else:
        plt.close()
    
    return save_path

def plot_2d_euler_solutions(
    df: pd.DataFrame,
    x_profile: np.ndarray = None,
    g_profile: np.ndarray = None,
    title: str = "2D Euler Deconvolution Results",
    save_path: str = None,
    show: bool = True,
    figsize: Tuple[int, int] = (12, 8)
) -> str:
    """
    Plot 2D Euler solutions with optional background profile.
    
    Args:
        df: DataFrame with 2D Euler solutions
        x_profile: Optional X coordinates for background profile
        g_profile: Optional gravity values for background profile
        title: Plot title
        save_path: Path to save figure
        show: Whether to display plot
        figsize: Figure size
        
    Returns:
        Path to saved figure
    """
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=figsize, height_ratios=[2, 1])
    
    # Top plot: Profile with solutions
    if x_profile is not None and g_profile is not None:
        ax1.plot(x_profile, g_profile, 'b-', linewidth=2, alpha=0.7, label='Gravity Profile')
        ax1.set_ylabel('Gravity (mGal)')
        ax1.legend()
    
    # Plot solution locations as vertical lines
    for _, sol in df.iterrows():
        ax1.axvline(x=sol['X'], color='red', alpha=0.6, linestyle='--', linewidth=1)
    
    ax1.set_title(title)
    ax1.grid(True, alpha=0.3)
    
    # Bottom plot: Depth vs X position
    colors_by_sd = ax2.scatter(df['X'], df['Z'], c=df['SD'], cmap='viridis', 
                              s=50, alpha=0.8, edgecolors='black', linewidth=0.5)
    
    ax2.set_xlabel('Distance (m)')
    ax2.set_ylabel('Depth (m)')
    ax2.set_title('Solution Depths (colored by Standard Deviation)')
    ax2.grid(True, alpha=0.3)
    ax2.invert_yaxis()  # Depth increases downward
    
    # Colorbar
    cbar = plt.colorbar(colors_by_sd, ax=ax2)
    cbar.set_label('Standard Deviation', rotation=270, labelpad=15)
    
    # Add statistics
    stats_text = f"Solutions: {len(df)}\nDepth range: {df['Z'].min():.1f} to {df['Z'].max():.1f} m"
    ax2.text(0.02, 0.02, stats_text, transform=ax2.transAxes, verticalalignment='bottom',
             bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    
    plt.tight_layout()
    
    # Save if requested
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"💾 2D Euler plot saved to: {save_path}")
    
    if show:
        plt.show()
    else:
        plt.close()
    
    return save_path

def create_comprehensive_report(
    grid_data: Dict[str, Any],
    euler_df: pd.DataFrame,
    derivatives: Tuple[np.ndarray, np.ndarray, np.ndarray] = None,
    meta: Dict[str, Any] = None,
    output_dir: str = "visualizations",
    show_plots: bool = False
) -> List[str]:
    """
    Create comprehensive visualization report with all plots.
    
    Args:
        grid_data: Original gravity grid data
        euler_df: DataFrame with Euler solutions
        derivatives: Tuple of (dx, dy, dz) arrays
        meta: Metadata for derivatives
        output_dir: Directory to save plots
        show_plots: Whether to display plots
        
    Returns:
        List of created file paths
    """
    # Create output directory
    os.makedirs(output_dir, exist_ok=True)
    created_files = []
    
    print(f"\n📊 Creating comprehensive visualization report in '{output_dir}'...")
    
    # 1. Gravity map
    gravity_path = os.path.join(output_dir, "gravity_map.png")
    plot_gravity_map(grid_data, save_path=gravity_path, show=show_plots)
    created_files.append(gravity_path)
    
    # 2. Euler solutions map
    euler_path = os.path.join(output_dir, "euler_solutions_map.png")
    plot_euler_solutions_map(euler_df, grid_data, save_path=euler_path, show=show_plots)
    created_files.append(euler_path)
    
    # 3. Euler solutions colored by SD
    euler_sd_path = os.path.join(output_dir, "euler_solutions_by_sd.png")
    plot_euler_solutions_map(euler_df, grid_data, color_by='SD', 
                            title="Euler Solutions (colored by Standard Deviation)",
                            save_path=euler_sd_path, show=show_plots)
    created_files.append(euler_sd_path)
    
    # 4. Derivatives maps (if provided)
    if derivatives is not None and meta is not None:
        dx, dy, dz = derivatives
        deriv_prefix = os.path.join(output_dir, "gravity")
        deriv_paths = plot_derivatives_maps(dx, dy, dz, meta, 
                                          save_prefix=deriv_prefix, show=show_plots)
        created_files.extend(deriv_paths)
    
    # 5. Histograms
    hist_path = os.path.join(output_dir, "depth_histograms.png")
    plot_depth_histogram(euler_df, save_path=hist_path, show=show_plots)
    created_files.append(hist_path)
    
    print(f"✅ Visualization report complete! Created {len(created_files)} plots.")
    return created_files