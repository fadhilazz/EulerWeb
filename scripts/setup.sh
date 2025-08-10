#!/bin/bash

echo "🚀 Setting up Euler Deconvolution Application"
echo "==============================================="

# Colors for output
GREEN='\033[0;32m'
RED='\033[0;31m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

echo
echo -e "${YELLOW}📦 Installing Python dependencies...${NC}"
cd backend
if pip install -e .; then
    echo -e "${GREEN}✅ Python dependencies installed successfully!${NC}"
else
    echo -e "${RED}❌ Failed to install Python dependencies${NC}"
    exit 1
fi

echo
echo -e "${YELLOW}📦 Installing Node.js dependencies...${NC}"
cd ..
if npm install; then
    echo -e "${GREEN}✅ Node.js dependencies installed successfully!${NC}"
else
    echo -e "${RED}❌ Failed to install Node.js dependencies${NC}"
    exit 1
fi

echo
echo -e "${YELLOW}🧪 Running quick test...${NC}"
if python -c "from backend.src.edgrav.io_surfer import read_surfer_grd; print('✅ Backend modules working')"; then
    echo -e "${GREEN}✅ Backend test passed${NC}"
else
    echo -e "${RED}❌ Backend test failed${NC}"
    exit 1
fi

echo
echo -e "${GREEN}🎉 Setup completed successfully!${NC}"
echo
echo -e "${YELLOW}🚀 To run the application:${NC}"
echo "   Terminal Interface: python terminal_demo.py"
echo "   Web Interface:"
echo "     1. Backend:  cd backend && uvicorn src.app.main:app --reload --port 8000"
echo "     2. Frontend: npm run dev"
echo "     3. Open:     http://localhost:5173"
echo