@echo off
echo 🚀 Setting up Euler Deconvolution Application
echo ===============================================

echo.
echo 📦 Installing Python dependencies...
cd backend
pip install -e .
if %errorlevel% neq 0 (
    echo ❌ Failed to install Python dependencies
    pause
    exit /b 1
)

echo.
echo ✅ Python dependencies installed successfully!

echo.
echo 📦 Installing Node.js dependencies...
cd ..
npm install
if %errorlevel% neq 0 (
    echo ❌ Failed to install Node.js dependencies
    pause
    exit /b 1
)

echo.
echo ✅ Node.js dependencies installed successfully!

echo.
echo 🧪 Running quick test...
python -c "from backend.src.edgrav.io_surfer import read_surfer_grd; print('✅ Backend modules working')"
if %errorlevel% neq 0 (
    echo ❌ Backend test failed
    pause
    exit /b 1
)

echo.
echo 🎉 Setup completed successfully!
echo.
echo 🚀 To run the application:
echo    Terminal Interface: python terminal_demo.py
echo    Web Interface:      
echo      1. Backend:  cd backend && uvicorn src.app.main:app --reload --port 8000
echo      2. Frontend: npm run dev
echo      3. Open:     http://localhost:5173
echo.
pause