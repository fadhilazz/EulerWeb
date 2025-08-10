import React from 'react'
import { BrowserRouter as Router, Routes, Route } from 'react-router-dom'
import { Toaster } from '@/components/ui/toaster'
import { ThemeProvider } from '@/components/theme-provider'
import Header from '@/components/Header'
import Sidebar from '@/components/Sidebar'
import Dashboard from '@/pages/Dashboard'
import DataUpload from '@/pages/DataUpload'
import AlphaOptimization from '@/pages/AlphaOptimization'
import Derivatives from '@/pages/Derivatives'
import EulerDeconvolution from '@/pages/EulerDeconvolution'
import Filtering from '@/pages/Filtering'
import Visualization from '@/pages/Visualization'
import SyntheticData from '@/pages/SyntheticData'
import './App.css'

function App() {
  return (
    <ThemeProvider defaultTheme="system" storageKey="euler-decon-theme">
      <Router>
        <div className="min-h-screen bg-background">
          <Header />
          <div className="flex">
            <Sidebar />
            <main className="flex-1 p-6">
              <Routes>
                <Route path="/" element={<Dashboard />} />
                <Route path="/upload" element={<DataUpload />} />
                <Route path="/alpha" element={<AlphaOptimization />} />
                <Route path="/derivatives" element={<Derivatives />} />
                <Route path="/euler" element={<EulerDeconvolution />} />
                <Route path="/filtering" element={<Filtering />} />
                <Route path="/visualization" element={<Visualization />} />
                <Route path="/synthetic" element={<SyntheticData />} />
              </Routes>
            </main>
          </div>
          <Toaster />
        </div>
      </Router>
    </ThemeProvider>
  )
}

export default App