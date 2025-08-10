#!/usr/bin/env python3
"""
Simple test script to start the Euler Deconvolution server
"""
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

try:
    print("Starting Euler Deconvolution Server...")
    print("Python version:", sys.version)
    print("Working directory:", os.getcwd())
    
    # Test imports
    print("Testing imports...")
    from src.app.main import app
    print("✓ FastAPI app imported successfully")
    
    # Start server
    import uvicorn
    print("✓ Starting server on http://127.0.0.1:8000")
    print("✓ Press Ctrl+C to stop")
    
    uvicorn.run(
        app, 
        host="127.0.0.1", 
        port=8000,
        reload=True,
        log_level="info"
    )
    
except Exception as e:
    print(f"❌ Error: {e}")
    import traceback
    traceback.print_exc()
    sys.exit(1)