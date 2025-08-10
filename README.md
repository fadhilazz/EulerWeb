# 🌟 Euler Deconvolution Web Application

<div align="center">

![Gravity Map](visualizations/gravity_map.png)

**Modern web application for Euler Deconvolution of gravity data**

[![Python](https://img.shields.io/badge/Python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![FastAPI](https://img.shields.io/badge/FastAPI-0.116+-green.svg)](https://fastapi.tiangolo.com/)
[![React](https://img.shields.io/badge/React-18+-61DAFB.svg)](https://reactjs.org/)
[![License](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

</div>

## 📖 Overview

This application provides a complete solution for processing gravity data using **Euler Deconvolution** techniques. It reads Golden Software Surfer ASCII Grid (.grd) files and performs advanced geophysical analysis including:

- **Regularized derivatives** calculation (X, Y, Z) using Tikhonov regularization
- **2D & 3D Euler Deconvolution** based on Thompson (1982) and Reid et al. (1990)
- **Advanced filtering** with clustering (DBSCAN) and spray effect removal (RANSAC)
- **Interactive visualizations** and comprehensive reporting

### 🎯 Key Features

✅ **Data Formats**: Surfer ASCII .grd (DSAA), profile .dat files  
✅ **Algorithms**: FFT-based derivatives, C-norm alpha optimization  
✅ **Analysis**: 2D/3D Euler deconvolution with statistical filtering  
✅ **Visualization**: Interactive maps, histograms, 3D plots  
✅ **Export**: CSV, Parquet, Surfer .grd formats  
✅ **Interface**: Both web UI and terminal interface  

## 🚀 Quick Start

### Prerequisites

- Python 3.8+
- Node.js 16+ (for web interface)
- Git

### Installation

1. **Clone the repository**
```bash
git clone https://github.com/yourusername/euler-deconvolution.git
cd euler-deconvolution
```

2. **Setup Backend**
```bash
cd backend
pip install -e .
```

3. **Setup Frontend** (optional)
```bash
npm install
```

### Terminal Interface (Recommended)

Run the complete application via terminal:

```bash
python terminal_demo.py
```

**Menu Options:**
- 📂 Process real gravity data (bram.grd)
- 🧪 Generate and process synthetic data
- 📊 View analysis results
- 🗺️ Create visualizations and maps
- 🔍 Run comprehensive tests

### Web Interface

1. **Start Backend Server**
```bash
cd backend
uvicorn src.app.main:app --reload --port 8000
```

2. **Start Frontend** (in new terminal)
```bash
npm run dev
```

3. **Access Application**
Open http://localhost:5173

## 📊 Sample Results

### Gravity Anomaly Map
![Gravity Map](visualizations/gravity_map.png)

### Euler Deconvolution Solutions
<div align="center">
<img src="visualizations/euler_solutions_depth.png" width="45%" />
<img src="visualizations/euler_solutions_sd.png" width="45%" />
</div>

*Left: Solutions colored by depth | Right: Solutions colored by standard deviation*

## 🔬 Scientific Background

This application implements the mathematical framework from:

- **Thompson, D.T. (1982)**: EULDPH - A technique for making computer-assisted depth estimates from magnetic data
- **Reid, A.B. et al. (1990)**: Magnetic interpretation in three dimensions using Euler deconvolution
- **Pasteka, R. & Kusnirak, D.**: regder2_0v5.m MATLAB implementation

### Algorithm Workflow

1. **Data Loading**: Parse Surfer ASCII .grd files (DSAA format)
2. **Preprocessing**: Cosine taper extrapolation (±15%) for edge effects
3. **Derivatives**: FFT-based Tikhonov regularized derivatives
4. **Alpha Optimization**: C-norm scanning for optimal regularization parameters
5. **Euler Deconvolution**: Least squares solution for source parameters
6. **Quality Control**: Statistical filtering (SD, CN, Cooper error)
7. **Advanced Filtering**: DBSCAN clustering + RANSAC spray removal

## 📁 Project Structure

```
euler-deconvolution/
├── backend/                 # Python FastAPI backend
│   ├── src/
│   │   ├── app/            # FastAPI application
│   │   └── edgrav/         # Core algorithms
│   │       ├── io_surfer.py       # File I/O
│   │       ├── regularization.py # Derivatives & C-norm
│   │       ├── taper.py           # Cosine extrapolation
│   │       ├── euler3d.py         # 3D Euler deconvolution
│   │       ├── euler2d.py         # 2D Euler deconvolution
│   │       ├── filters.py         # Statistical filtering
│   │       ├── synthetic.py       # Test data generation
│   │       ├── matplotlib_viz.py  # Terminal visualizations
│   │       └── visualization.py   # Web visualizations
│   └── pyproject.toml      # Dependencies
├── src/                    # React frontend
├── visualizations/         # Generated plots
├── terminal_demo.py        # Terminal interface
├── demo_application.py     # Comprehensive demo
├── bram.grd               # Sample gravity data
├── cyl5noise.dat          # Sample profile data
└── README.md              # This file
```

## 🧪 Test Data

The repository includes sample datasets:

- **`bram.grd`**: Real gravity data (64×64 grid)
- **`cyl5noise.dat`**: Synthetic 2D cylinder profile
- **Synthetic generators**: Built-in functions for testing

## 📈 Performance

**Tested Performance** (on sample data):
- **bram.grd** (64×64): ~2,725 solutions found, filtered to 1,814 high-quality solutions
- **Processing time**: < 10 seconds for complete analysis
- **Memory usage**: < 100MB for typical datasets

## 🔧 API Endpoints

The FastAPI backend provides RESTful endpoints:

- `POST /upload` - Upload .grd or .dat files
- `POST /alpha-scan` - C-norm scanning
- `POST /derive` - Calculate derivatives
- `POST /euler3d` - 3D Euler deconvolution
- `POST /euler2d` - 2D Euler deconvolution
- `POST /select` - Statistical filtering
- `POST /cluster-spray` - Advanced filtering
- `GET /visualize/{filename}` - Generate plots
- `GET /download/{filename}` - Download results

## 🎨 Visualization Features

### Terminal Interface
- Gravity contour maps with statistics
- Euler solutions maps (colored by depth/SD/CN)
- Derivative maps (X, Y, Z components)
- Distribution histograms
- 2D profile analysis
- Comprehensive reports

### Web Interface
- Interactive Plotly.js visualizations
- 3D scatter plots of solutions
- Real-time parameter adjustment
- Export capabilities

## 🔄 Workflow Example

```python
# 1. Load gravity data
grid_data = read_surfer_grd("bram.grd")

# 2. Optimize regularization parameters
alphas, cn_x, cn_y, cn_z = c_norm_scan(grid_data, 1e3, 1e8)

# 3. Calculate derivatives
dx, dy, dz, meta = regularized_derivatives_3d(
    grid_data, alpha_x=1e5, alpha_y=1e5, alpha_z=1e6
)

# 4. Euler deconvolution
solutions = euler_decon_3d(grid_data, Fx, Fy, Fz, window=10, SI=1)

# 5. Filter solutions
filtered_solutions = select_solutions_3d(solutions, sd_thresh=150, cn_thresh=3000)

# 6. Visualize results
plot_euler_solutions_map(filtered_solutions, grid_data)
```

## 🤝 Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

1. Fork the repository
2. Create your feature branch (`git checkout -b feature/AmazingFeature`)
3. Commit your changes (`git commit -m 'Add some AmazingFeature'`)
4. Push to the branch (`git push origin feature/AmazingFeature`)
5. Open a Pull Request

## 📚 References

- Thompson, D.T. (1982). EULDPH: A new technique for making computer-assisted depth estimates from magnetic data. *Geophysics*, 47(1), 31-37.
- Reid, A.B., Allsop, J.M., Granser, H., Millett, A.J., & Somerton, I.W. (1990). Magnetic interpretation in three dimensions using Euler deconvolution. *Geophysics*, 55(1), 80-91.
- Pasteka, R. & Kusnirak, D. MATLAB implementation reference: regder2_0v5.m

## 📄 License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## 🙏 Acknowledgments

- Original MATLAB implementation by R. Pasteka & D. Kusnirak
- FastAPI and React communities
- Scientific Python ecosystem (NumPy, SciPy, Matplotlib)

---

<div align="center">

**Made with ❤️ for the geophysics community**

[Report Bug](https://github.com/yourusername/euler-deconvolution/issues) · [Request Feature](https://github.com/yourusername/euler-deconvolution/issues)

</div>