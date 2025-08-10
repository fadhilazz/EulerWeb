#!/usr/bin/env python3
"""
Debug the taper issue
"""
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
from src.edgrav.io_surfer import read_surfer_grd
from src.edgrav.taper import _even_extent, cosine_extrapolate_2d

def debug_taper():
    print("🔍 Debugging Taper Issue")
    print("=" * 30)
    
    # Load grid data
    grid_data = read_surfer_grd("../bram.grd")
    g = grid_data["grid"]
    print(f"Original grid shape: {g.shape}")
    print(f"Grid data type: {g.dtype}")
    
    # Calculate spacing
    dx = (grid_data["maxx"] - grid_data["minx"]) / (grid_data["cols"] - 1)
    dy = (grid_data["maxy"] - grid_data["miny"]) / (grid_data["rows"] - 1)
    print(f"Grid spacing: dx={dx:.2f}, dy={dy:.2f}")
    
    # Test _even_extent
    ny, nx = g.shape
    print(f"Original dimensions: {ny} x {nx}")
    
    perc = 0.15
    nx_ext = _even_extent(nx, perc)
    ny_ext = _even_extent(ny, perc)
    print(f"Extended dimensions: {ny_ext} x {nx_ext}")
    
    col_ext = nx_ext - nx
    row_ext = ny_ext - ny
    print(f"Extensions: col_ext={col_ext}, row_ext={row_ext}")
    
    # Test the problematic part
    if col_ext > 0:
        print("\nTesting horizontal extension...")
        lim = col_ext
        print(f"lim = {lim}")
        
        # Test the slicing
        print(f"g[:, -1:] shape: {g[:, -1:].shape}")
        print(f"g[:, :1] shape: {g[:, :1].shape}")
        
        s = 0.5 * (g[:, -1:] + g[:, :1])
        r = 0.5 * (g[:, -1:] - g[:, :1])
        print(f"s shape: {s.shape}")
        print(f"r shape: {r.shape}")
        
        k_values = np.arange(1, lim + 1).reshape(1, -1)
        print(f"k_values shape: {k_values.shape}")
        print(f"k_values: {k_values}")
        
        # This is where the error occurs
        try:
            arg = np.pi / (lim + 1)
            right_ext = s + r * np.cos(arg * k_values)
            print(f"right_ext shape: {right_ext.shape}")
            print("✅ Horizontal extension works!")
        except Exception as e:
            print(f"❌ Error in horizontal extension: {e}")
            print(f"Broadcasting: {s.shape} + {r.shape} * cos({arg} * {k_values.shape})")
            
    try:
        # Test the full function
        print("\n🧪 Testing full cosine_extrapolate_2d...")
        result = cosine_extrapolate_2d(g, dx, dy, grid_data, perc)
        print("✅ Full function works!")
        print(f"Result shape: {result[0].shape}")
    except Exception as e:
        print(f"❌ Full function failed: {e}")
        import traceback
        traceback.print_exc()

if __name__ == "__main__":
    debug_taper()