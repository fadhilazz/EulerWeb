"""
Solution Filtering and Clustering

Implements filtering methods for Euler deconvolution solutions including:
- Statistical thresholding (SD, CN, Cooper error)
- DBSCAN/HDBSCAN clustering to identify solution clusters
- Spray effect removal using RANSAC line fitting
- Outlier detection and removal
"""

from __future__ import annotations
import numpy as np
import pandas as pd
from typing import Optional, Tuple
from sklearn.cluster import DBSCAN
from sklearn.linear_model import RANSACRegressor
from sklearn.preprocessing import StandardScaler
import warnings

# Suppress sklearn warnings for cleaner output
warnings.filterwarnings("ignore", category=UserWarning, module="sklearn")

def select_solutions_3d(
    df: pd.DataFrame, 
    sd_max: float, 
    cn_max: float, 
    cerr_max: float = 1e99
) -> pd.DataFrame:
    """
    Filter 3D Euler solutions based on statistical criteria.
    
    Args:
        df: DataFrame with columns X, Y, Z, SD, CN, Cerr
        sd_max: Maximum allowed standard deviation
        cn_max: Maximum allowed condition number
        cerr_max: Maximum allowed Cooper error
        
    Returns:
        Filtered DataFrame
    """
    # Apply statistical filters
    mask = (
        (df["SD"] <= sd_max) & 
        (df["CN"] <= cn_max) & 
        (df["Cerr"].abs() <= cerr_max)
    )
    
    filtered_df = df[mask].copy()
    
    # Sort by position for better organization
    if len(filtered_df) > 0:
        filtered_df = filtered_df.sort_values(["X", "Y"]).reset_index(drop=True)
    
    return filtered_df

def select_solutions_2d(
    df: pd.DataFrame, 
    sd_max: float, 
    cn_max: float, 
    cerr_max: float = 1e99
) -> pd.DataFrame:
    """
    Filter 2D Euler solutions based on statistical criteria.
    
    Args:
        df: DataFrame with columns X, Z, SD, CN, Cerr
        sd_max: Maximum allowed standard deviation
        cn_max: Maximum allowed condition number
        cerr_max: Maximum allowed Cooper error
        
    Returns:
        Filtered DataFrame
    """
    # Apply statistical filters
    mask = (
        (df["SD"] <= sd_max) & 
        (df["CN"] <= cn_max) & 
        (df["Cerr"].abs() <= cerr_max)
    )
    
    filtered_df = df[mask].copy()
    
    # Sort by position
    if len(filtered_df) > 0:
        filtered_df = filtered_df.sort_values(["X"]).reset_index(drop=True)
    
    return filtered_df

def filter_clusters_and_spray(
    df: pd.DataFrame, 
    eps: Optional[float] = None, 
    min_samples: int = 8,
    ransac_residual: float = 0.15, 
    ransac_min_inliers: int = 8,
    use_hdbscan: bool = False
) -> pd.DataFrame:
    """
    Apply clustering and spray effect removal to Euler solutions.
    
    This implements advanced filtering to remove:
    1. Isolated noise points using DBSCAN clustering
    2. Linear spray effects using RANSAC line detection
    3. Clusters with excessive depth variation
    
    Args:
        df: DataFrame with Euler solutions
        eps: DBSCAN epsilon parameter (auto-estimated if None)
        min_samples: Minimum samples per cluster
        ransac_residual: RANSAC residual threshold
        ransac_min_inliers: Minimum inliers for RANSAC
        use_hdbscan: Use HDBSCAN instead of DBSCAN (if available)
        
    Returns:
        Filtered DataFrame with spray effects removed
    """
    if len(df) < min_samples:
        return df.copy()
    
    d = df.copy()
    
    # Determine if 2D or 3D based on columns
    is_3d = "Y" in d.columns
    
    if is_3d:
        position_cols = ["X", "Y"]
        depth_col = "Z"
    else:
        position_cols = ["X"]
        depth_col = "Z"
    
    # Auto-estimate eps if not provided
    if eps is None:
        eps = _estimate_eps(d, position_cols)
    
    # Apply clustering
    if use_hdbscan:
        try:
            import hdbscan
            clusterer = hdbscan.HDBSCAN(
                min_cluster_size=min_samples,
                min_samples=max(1, min_samples // 2)
            )
            labels = clusterer.fit_predict(d[position_cols].values)
        except ImportError:
            # Fall back to DBSCAN if HDBSCAN not available
            clusterer = DBSCAN(eps=eps, min_samples=min_samples)
            labels = clusterer.fit_predict(d[position_cols].values)
    else:
        clusterer = DBSCAN(eps=eps, min_samples=min_samples)
        labels = clusterer.fit_predict(d[position_cols].values)
    
    d["cluster"] = labels
    
    # Remove noise points (label = -1)
    d = d[d["cluster"] >= 0].copy()
    
    if len(d) == 0:
        return d
    
    # Apply spray effect removal
    keep_indices = []
    
    for cluster_id, group in d.groupby("cluster"):
        if len(group) < max(10, ransac_min_inliers):
            # Small clusters: keep all points
            keep_indices.extend(group.index.tolist())
            continue
        
        # Test for linear spray pattern
        if _is_spray_pattern(group, position_cols, depth_col, ransac_residual, ransac_min_inliers):
            # Skip this cluster (it's a spray pattern)
            continue
        else:
            # Keep this cluster
            keep_indices.extend(group.index.tolist())
    
    # Return filtered results
    result = d.loc[sorted(set(keep_indices))].copy()
    result = result.drop(columns=["cluster"]).reset_index(drop=True)
    
    return result

def _estimate_eps(df: pd.DataFrame, position_cols: list) -> float:
    """
    Estimate appropriate eps value for DBSCAN based on data spacing.
    
    Uses a heuristic based on the median distance between nearest neighbors.
    """
    try:
        if len(df) < 2:
            return 1.0
        
        # For 3D, use both X and Y; for 2D, use only X
        if len(position_cols) == 2:
            # 3D case: estimate based on grid spacing
            x_spacing = np.median(np.diff(np.sort(df["X"].unique())))
            y_spacing = np.median(np.diff(np.sort(df["Y"].unique())))
            
            if np.isfinite(x_spacing) and x_spacing > 0:
                eps = float(x_spacing)
            elif np.isfinite(y_spacing) and y_spacing > 0:
                eps = float(y_spacing)
            else:
                eps = 1.0
        else:
            # 2D case: estimate based on X spacing
            x_spacing = np.median(np.diff(np.sort(df["X"].unique())))
            eps = float(x_spacing) if np.isfinite(x_spacing) and x_spacing > 0 else 1.0
        
        return max(eps, 0.1)  # Ensure minimum reasonable value
        
    except:
        return 1.0

def _is_spray_pattern(
    group: pd.DataFrame, 
    position_cols: list, 
    depth_col: str,
    ransac_residual: float, 
    ransac_min_inliers: int
) -> bool:
    """
    Detect if a cluster represents a spray pattern.
    
    A spray pattern is characterized by:
    1. Strong linear correlation in XY plane
    2. High variability in depth (Z)
    3. Large spread in depth relative to other clusters
    
    Args:
        group: DataFrame for single cluster
        position_cols: Position column names
        depth_col: Depth column name
        ransac_residual: RANSAC threshold
        ransac_min_inliers: Minimum inliers
        
    Returns:
        True if cluster appears to be spray pattern
    """
    try:
        if len(group) < ransac_min_inliers:
            return False
        
        # Test for linearity in position space
        if len(position_cols) == 2:
            # 3D case: test X vs Y linearity
            X_pos = group[["X"]].values
            y_pos = group["Y"].values
        else:
            # 2D case: test sequential linearity
            X_pos = group[["X"]].values
            y_pos = np.arange(len(group))  # Use index as Y
        
        # Fit RANSAC line model
        ransac = RANSACRegressor(
            min_samples=ransac_min_inliers,
            residual_threshold=ransac_residual,
            random_state=42
        )
        
        try:
            ransac.fit(X_pos, y_pos)
            inlier_mask = ransac.inlier_mask_
            linearity_score = np.mean(inlier_mask)
        except:
            linearity_score = 0.0
        
        # Calculate depth variability
        depth_iqr = np.subtract(*np.percentile(group[depth_col], [75, 25]))
        depth_std = np.std(group[depth_col])
        
        # Spray pattern criteria:
        # 1. High linearity in position (>90% inliers)
        # 2. High depth variability (relative to typical values)
        is_linear = linearity_score > 0.9
        is_variable_depth = depth_iqr > 5.0 or depth_std > 10.0  # Adjust thresholds as needed
        
        return is_linear and is_variable_depth
        
    except:
        return False

def remove_outliers_iqr(
    df: pd.DataFrame, 
    columns: list, 
    iqr_factor: float = 1.5
) -> pd.DataFrame:
    """
    Remove outliers using Interquartile Range (IQR) method.
    
    Args:
        df: Input DataFrame
        columns: Columns to check for outliers
        iqr_factor: IQR multiplication factor (1.5 is standard)
        
    Returns:
        DataFrame with outliers removed
    """
    result = df.copy()
    
    for col in columns:
        if col not in result.columns:
            continue
        
        Q1 = result[col].quantile(0.25)
        Q3 = result[col].quantile(0.75)
        IQR = Q3 - Q1
        
        lower_bound = Q1 - iqr_factor * IQR
        upper_bound = Q3 + iqr_factor * IQR
        
        result = result[
            (result[col] >= lower_bound) & 
            (result[col] <= upper_bound)
        ]
    
    return result.reset_index(drop=True)

def remove_outliers_zscore(
    df: pd.DataFrame, 
    columns: list, 
    threshold: float = 3.0
) -> pd.DataFrame:
    """
    Remove outliers using Z-score method.
    
    Args:
        df: Input DataFrame
        columns: Columns to check for outliers
        threshold: Z-score threshold (3.0 is standard)
        
    Returns:
        DataFrame with outliers removed
    """
    result = df.copy()
    
    for col in columns:
        if col not in result.columns:
            continue
        
        z_scores = np.abs((result[col] - result[col].mean()) / result[col].std())
        result = result[z_scores <= threshold]
    
    return result.reset_index(drop=True)

def calculate_cluster_statistics(df: pd.DataFrame) -> pd.DataFrame:
    """
    Calculate statistics for solution clusters.
    
    Args:
        df: DataFrame with cluster labels
        
    Returns:
        DataFrame with cluster statistics
    """
    if "cluster" not in df.columns:
        # Apply clustering first
        if "Y" in df.columns:
            clusterer = DBSCAN(eps=1.0, min_samples=5)
            labels = clusterer.fit_predict(df[["X", "Y"]].values)
        else:
            clusterer = DBSCAN(eps=1.0, min_samples=5)
            labels = clusterer.fit_predict(df[["X"]].values)
        df["cluster"] = labels
    
    stats = []
    
    for cluster_id, group in df.groupby("cluster"):
        if cluster_id == -1:  # Skip noise
            continue
        
        cluster_stats = {
            "cluster_id": cluster_id,
            "count": len(group),
            "x_mean": group["X"].mean(),
            "x_std": group["X"].std(),
            "z_mean": group["Z"].mean(),
            "z_std": group["Z"].std(),
            "sd_mean": group["SD"].mean(),
            "cn_mean": group["CN"].mean()
        }
        
        if "Y" in group.columns:
            cluster_stats.update({
                "y_mean": group["Y"].mean(),
                "y_std": group["Y"].std()
            })
        
        stats.append(cluster_stats)
    
    return pd.DataFrame(stats)

def apply_depth_constraints(
    df: pd.DataFrame, 
    min_depth: Optional[float] = None,
    max_depth: Optional[float] = None
) -> pd.DataFrame:
    """
    Apply depth constraints to filter solutions.
    
    Args:
        df: Input DataFrame
        min_depth: Minimum depth (most negative Z value)
        max_depth: Maximum depth (least negative Z value, closest to surface)
        
    Returns:
        Filtered DataFrame
    """
    result = df.copy()
    
    if min_depth is not None:
        result = result[result["Z"] >= min_depth]
    
    if max_depth is not None:
        result = result[result["Z"] <= max_depth]
    
    return result.reset_index(drop=True)