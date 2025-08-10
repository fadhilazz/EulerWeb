from fastapi import FastAPI, UploadFile, File, Form, HTTPException
from fastapi.responses import JSONResponse, FileResponse
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel
from typing import Optional, List, Dict, Any
import numpy as np
import pandas as pd
from io import BytesIO
from pathlib import Path
import json
import tempfile
import os

from src.edgrav.io_surfer import read_surfer_grd, write_surfer_grd
from src.edgrav.regularization import regularized_derivatives_3d, c_norm_scan
from src.edgrav.euler3d import euler_decon_3d
from src.edgrav.euler2d import euler_decon_2d
from src.edgrav.filters import select_solutions_3d, filter_clusters_and_spray
from src.edgrav.synthetic import synth_cylinder_profile, grid_from_points
from src.edgrav.visualization import create_plotly_data

app = FastAPI(title="Euler Deconvolution (Gravity)", version="0.1.0")

# CORS middleware for frontend
app.add_middleware(
    CORSMiddleware,
    allow_origins=["http://localhost:5173", "http://localhost:3000"],  # Vite and other dev servers
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

UPLOAD_DIR = Path("uploads")
OUTPUT_DIR = Path("outputs")
UPLOAD_DIR.mkdir(exist_ok=True)
OUTPUT_DIR.mkdir(exist_ok=True)

class AlphaScanRequest(BaseModel):
    alpha_min: float = 1e0
    alpha_max: float = 1e20
    steps: int = 160
    perc_extrap: float = 0.15

class DerivRequest(BaseModel):
    alpha_x: float
    alpha_y: float
    alpha_z: float
    perc_extrap: float = 0.15

class Euler3DRequest(BaseModel):
    window: int = 10
    structural_index: int = 1
    poly_degree: int = 0

class Euler2DRequest(BaseModel):
    window: int = 10
    structural_index: int = 1
    poly_degree: int = 0

class SelectRequest(BaseModel):
    sd_max: float
    cn_max: float
    cerr_max: float = 1e99

class ClusterSprayRequest(BaseModel):
    dbscan_eps: Optional[float] = None
    dbscan_min_samples: int = 8
    ransac_residual: float = 0.15
    ransac_min_inliers: int = 8

@app.get("/")
async def root():
    return {"message": "Euler Deconvolution Gravity API", "version": "0.1.0"}

@app.post("/upload")
async def upload_grd(file: UploadFile = File(...)):
    try:
        data = await file.read()
        path = UPLOAD_DIR / file.filename
        path.write_bytes(data)
        
        # Validate by attempting to read
        grid_data = read_surfer_grd(BytesIO(data))
        
        return {
            "filename": file.filename,
            "cols": grid_data["cols"],
            "rows": grid_data["rows"],
            "minx": grid_data["minx"],
            "maxx": grid_data["maxx"],
            "miny": grid_data["miny"],
            "maxy": grid_data["maxy"],
            "min_value": float(np.min(grid_data["grid"])),
            "max_value": float(np.max(grid_data["grid"]))
        }
    except Exception as e:
        raise HTTPException(status_code=400, detail=f"Failed to process file: {str(e)}")

@app.post("/alpha-scan")
async def alpha_scan(filename: str = Form(...), req: AlphaScanRequest = Form(...)):
    try:
        path = UPLOAD_DIR / filename
        if not path.exists():
            raise HTTPException(status_code=404, detail="File not found")
            
        with path.open("rb") as f:
            grid = read_surfer_grd(f)
            
        alphas, cn_x, cn_y, cn_z = c_norm_scan(
            grid, req.alpha_min, req.alpha_max, req.steps, req.perc_extrap
        )
        
        # Find optimal alphas (local minima)
        def find_local_minimum(arr):
            if len(arr) < 3:
                return None
            for i in range(1, len(arr) - 1):
                if arr[i] < arr[i-1] and arr[i] < arr[i+1]:
                    return float(alphas[i])
            return None
        
        optimal_alpha_x = find_local_minimum(cn_x)
        optimal_alpha_y = find_local_minimum(cn_y)
        optimal_alpha_z = find_local_minimum(cn_z)
        
        return {
            "alphas": alphas.tolist(),
            "c_norm": {
                "x": cn_x.tolist(),
                "y": cn_y.tolist(),
                "z": cn_z.tolist()
            },
            "optimal_alphas": {
                "x": optimal_alpha_x,
                "y": optimal_alpha_y,
                "z": optimal_alpha_z
            }
        }
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Alpha scan failed: {str(e)}")

@app.post("/derive")
async def derive(filename: str = Form(...), req: DerivRequest = Form(...)):
    try:
        path = UPLOAD_DIR / filename
        if not path.exists():
            raise HTTPException(status_code=404, detail="File not found")
            
        with path.open("rb") as f:
            grid = read_surfer_grd(f)
            
        dx, dy, dz, meta = regularized_derivatives_3d(
            grid, req.alpha_x, req.alpha_y, req.alpha_z, req.perc_extrap
        )
        
        # Write outputs
        base_name = Path(filename).stem
        out_x = OUTPUT_DIR / f"x-regderiv_{base_name}.grd"
        out_y = OUTPUT_DIR / f"y-regderiv_{base_name}.grd"
        out_z = OUTPUT_DIR / f"z-regderiv_{base_name}.grd"
        
        write_surfer_grd(out_x, dx, **meta)
        write_surfer_grd(out_y, dy, **meta)
        write_surfer_grd(out_z, dz, **meta)
        
        # Also save as CSV for easier access
        csv_x = OUTPUT_DIR / f"x-regderiv_{base_name}.csv"
        csv_y = OUTPUT_DIR / f"y-regderiv_{base_name}.csv"
        csv_z = OUTPUT_DIR / f"z-regderiv_{base_name}.csv"
        
        # Create coordinate arrays
        x_coords = np.linspace(meta["minx"], meta["maxx"], meta["cols"])
        y_coords = np.linspace(meta["miny"], meta["maxy"], meta["rows"])
        X, Y = np.meshgrid(x_coords, y_coords)
        
        # Save derivatives as CSV
        df_x = pd.DataFrame({"X": X.flatten(), "Y": Y.flatten(), "dX": dx.flatten()})
        df_y = pd.DataFrame({"X": X.flatten(), "Y": Y.flatten(), "dY": dy.flatten()})
        df_z = pd.DataFrame({"X": X.flatten(), "Y": Y.flatten(), "dZ": dz.flatten()})
        
        df_x.to_csv(csv_x, index=False)
        df_y.to_csv(csv_y, index=False)
        df_z.to_csv(csv_z, index=False)
        
        return {
            "dx_grd": str(out_x.name),
            "dy_grd": str(out_y.name),
            "dz_grd": str(out_z.name),
            "dx_csv": str(csv_x.name),
            "dy_csv": str(csv_y.name),
            "dz_csv": str(csv_z.name),
            "meta": meta
        }
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Derivative calculation failed: {str(e)}")

@app.post("/euler3d")
async def euler3d(
    filename: str = Form(...), 
    dx_file: str = Form(...), 
    dy_file: str = Form(...), 
    dz_file: str = Form(...), 
    req: Euler3DRequest = Form(...)
):
    try:
        # Read original field
        field_path = UPLOAD_DIR / filename
        if not field_path.exists():
            raise HTTPException(status_code=404, detail=f"Original file {filename} not found")
            
        with field_path.open("rb") as f:
            field = read_surfer_grd(f)
        
        # Read derivatives
        dx_path = OUTPUT_DIR / dx_file
        dy_path = OUTPUT_DIR / dy_file
        dz_path = OUTPUT_DIR / dz_file
        
        if not all(p.exists() for p in [dx_path, dy_path, dz_path]):
            raise HTTPException(status_code=404, detail="Derivative files not found")
        
        with dx_path.open("rb") as f:
            Fx = read_surfer_grd(f)
        with dy_path.open("rb") as f:
            Fy = read_surfer_grd(f)
        with dz_path.open("rb") as f:
            Fz = read_surfer_grd(f)
        
        # Run Euler deconvolution
        solutions = euler_decon_3d(
            field, Fx, Fy, Fz, 
            req.window, req.structural_index, req.poly_degree
        )
        
        df_all = pd.DataFrame(solutions)
        base_name = Path(filename).stem
        out_csv = OUTPUT_DIR / f"euler_3D_sol_all_{base_name}.csv"
        df_all.to_csv(out_csv, index=False)
        
        # Also save as Parquet for better performance
        out_parquet = OUTPUT_DIR / f"euler_3D_sol_all_{base_name}.parquet"
        df_all.to_parquet(out_parquet, index=False)
        
        return {
            "solutions_csv": str(out_csv.name),
            "solutions_parquet": str(out_parquet.name),
            "count": len(df_all),
            "stats": {
                "depth_range": [float(df_all["Z"].min()), float(df_all["Z"].max())] if len(df_all) > 0 else [0, 0],
                "sd_range": [float(df_all["SD"].min()), float(df_all["SD"].max())] if len(df_all) > 0 else [0, 0],
                "cn_range": [float(df_all["CN"].min()), float(df_all["CN"].max())] if len(df_all) > 0 else [0, 0]
            }
        }
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Euler 3D failed: {str(e)}")

@app.post("/euler2d")
async def euler2d(
    filename: str = Form(...),
    req: Euler2DRequest = Form(...)
):
    try:
        # For 2D, expect a profile data file (.dat format)
        path = UPLOAD_DIR / filename
        if not path.exists():
            raise HTTPException(status_code=404, detail="Profile file not found")
        
        # Read profile data (2-column format: X, F)
        df = pd.read_csv(path, sep=r'\s+', header=None, names=['X', 'F'])
        
        solutions = euler_decon_2d(
            df['X'].values, df['F'].values,
            req.window, req.structural_index, req.poly_degree
        )
        
        df_all = pd.DataFrame(solutions)
        base_name = Path(filename).stem
        out_csv = OUTPUT_DIR / f"euler_2D_sol_all_{base_name}.csv"
        df_all.to_csv(out_csv, index=False)
        
        return {
            "solutions_csv": str(out_csv.name),
            "count": len(df_all),
            "stats": {
                "depth_range": [float(df_all["Z"].min()), float(df_all["Z"].max())] if len(df_all) > 0 else [0, 0],
                "sd_range": [float(df_all["SD"].min()), float(df_all["SD"].max())] if len(df_all) > 0 else [0, 0],
                "cn_range": [float(df_all["CN"].min()), float(df_all["CN"].max())] if len(df_all) > 0 else [0, 0]
            }
        }
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Euler 2D failed: {str(e)}")

@app.post("/select")
async def select(filename_csv: str = Form(...), req: SelectRequest = Form(...)):
    try:
        csv_path = OUTPUT_DIR / filename_csv
        if not csv_path.exists():
            raise HTTPException(status_code=404, detail="CSV file not found")
            
        df = pd.read_csv(csv_path)
        df_sel = select_solutions_3d(df, req.sd_max, req.cn_max, req.cerr_max)
        
        out_csv = OUTPUT_DIR / filename_csv.replace("_all_", "_sel_")
        df_sel.to_csv(out_csv, index=False)
        
        return {
            "selected_csv": str(out_csv.name),
            "count": len(df_sel),
            "original_count": len(df)
        }
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Selection failed: {str(e)}")

@app.post("/cluster-spray")
async def cluster_spray(filename_csv: str = Form(...), req: ClusterSprayRequest = Form(...)):
    try:
        csv_path = OUTPUT_DIR / filename_csv
        if not csv_path.exists():
            raise HTTPException(status_code=404, detail="CSV file not found")
            
        df = pd.read_csv(csv_path)
        df_filtered = filter_clusters_and_spray(
            df, eps=req.dbscan_eps, min_samples=req.dbscan_min_samples,
            ransac_residual=req.ransac_residual, ransac_min_inliers=req.ransac_min_inliers
        )
        
        out_csv = OUTPUT_DIR / filename_csv.replace(".csv", "_clustered.csv")
        df_filtered.to_csv(out_csv, index=False)
        
        return {
            "clustered_csv": str(out_csv.name),
            "count": len(df_filtered),
            "original_count": len(df)
        }
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Clustering failed: {str(e)}")

@app.post("/synthetic/profile-cylinder")
async def synthetic_profile(
    n: int = Form(501), 
    dx: float = Form(1.0), 
    radius: float = Form(10.0), 
    depth: float = Form(21.0),
    density: float = Form(500.0), 
    noise_pct: float = Form(5.0)
):
    try:
        x, g = synth_cylinder_profile(n=n, dx=dx, radius=radius, depth=depth, density=density, noise_pct=noise_pct)
        df = pd.DataFrame({"X": x, "F": g})
        
        out = OUTPUT_DIR / "cyl_profile.dat"
        # Save in space-separated format without header (compatible with MATLAB format)
        df.to_csv(out, sep=" ", index=False, header=False)
        
        return {
            "dat_file": str(out.name),
            "points": len(df),
            "x_range": [float(x.min()), float(x.max())],
            "f_range": [float(g.min()), float(g.max())]
        }
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Synthetic generation failed: {str(e)}")

@app.get("/download/{filename}")
async def download_file(filename: str):
    """Download files from outputs directory"""
    file_path = OUTPUT_DIR / filename
    if not file_path.exists():
        raise HTTPException(status_code=404, detail="File not found")
    
    return FileResponse(
        path=str(file_path),
        filename=filename,
        media_type='application/octet-stream'
    )

@app.get("/visualize/{filename}")
async def visualize_data(filename: str):
    """Generate visualization data for Plotly"""
    try:
        file_path = OUTPUT_DIR / filename
        if not file_path.exists():
            # Try uploads directory
            file_path = UPLOAD_DIR / filename
            if not file_path.exists():
                raise HTTPException(status_code=404, detail="File not found")
        
        if filename.endswith('.grd'):
            # Grid data visualization
            with file_path.open("rb") as f:
                grid_data = read_surfer_grd(f)
            
            plot_data = create_plotly_data(grid_data, plot_type="contour")
            return plot_data
            
        elif filename.endswith('.csv'):
            # CSV data visualization
            df = pd.read_csv(file_path)
            
            if 'X' in df.columns and 'Y' in df.columns and 'Z' in df.columns:
                # Euler solutions
                plot_data = create_plotly_data(df, plot_type="scatter3d")
            elif 'X' in df.columns and len(df.columns) == 2:
                # Profile data
                plot_data = create_plotly_data(df, plot_type="line")
            else:
                # Generic scatter
                plot_data = create_plotly_data(df, plot_type="scatter")
                
            return plot_data
            
        else:
            raise HTTPException(status_code=400, detail="Unsupported file format for visualization")
            
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Visualization failed: {str(e)}")

@app.get("/files")
async def list_files():
    """List available files"""
    try:
        uploads = [f.name for f in UPLOAD_DIR.glob("*") if f.is_file()]
        outputs = [f.name for f in OUTPUT_DIR.glob("*") if f.is_file()]
        
        return {
            "uploads": uploads,
            "outputs": outputs
        }
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Failed to list files: {str(e)}")

if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="0.0.0.0", port=8000)