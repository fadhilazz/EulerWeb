import React, { useState, useEffect } from 'react'
import { Card, CardContent, CardDescription, CardHeader, CardTitle } from '@/components/ui/card'
import { Button } from '@/components/ui/button'
import { Upload, FileText, Calculator, Zap, Filter, BarChart3 } from 'lucide-react'
import { useNavigate } from 'react-router-dom'
import { listFiles } from '@/lib/api'

const Dashboard: React.FC = () => {
  const navigate = useNavigate()
  const [fileStats, setFileStats] = useState({ uploads: 0, outputs: 0 })

  useEffect(() => {
    const loadFileStats = async () => {
      try {
        const files = await listFiles()
        setFileStats({
          uploads: files.uploads.length,
          outputs: files.outputs.length
        })
      } catch (error) {
        console.error('Failed to load file stats:', error)
      }
    }
    
    loadFileStats()
  }, [])

  const workflowSteps = [
    {
      title: 'Upload Data',
      description: 'Upload Surfer ASCII .grd files or profile data',
      icon: Upload,
      path: '/upload',
      color: 'text-blue-600',
      bgColor: 'bg-blue-50 dark:bg-blue-950'
    },
    {
      title: 'Alpha Optimization',
      description: 'Scan C-norm curves to find optimal regularization parameters',
      icon: Calculator,
      path: '/alpha',
      color: 'text-green-600',
      bgColor: 'bg-green-50 dark:bg-green-950'
    },
    {
      title: 'Calculate Derivatives',
      description: 'Compute regularized derivatives using Tikhonov filtering',
      icon: FileText,
      path: '/derivatives',
      color: 'text-purple-600',
      bgColor: 'bg-purple-50 dark:bg-purple-950'
    },
    {
      title: 'Euler Deconvolution',
      description: 'Perform 2D/3D Euler deconvolution for source estimation',
      icon: Zap,
      path: '/euler',
      color: 'text-orange-600',
      bgColor: 'bg-orange-50 dark:bg-orange-950'
    },
    {
      title: 'Filter Solutions',
      description: 'Apply statistical filtering and clustering to solutions',
      icon: Filter,
      path: '/filtering',
      color: 'text-red-600',
      bgColor: 'bg-red-50 dark:bg-red-950'
    },
    {
      title: 'Visualization',
      description: 'View results with interactive plots and export data',
      icon: BarChart3,
      path: '/visualization',
      color: 'text-indigo-600',
      bgColor: 'bg-indigo-50 dark:bg-indigo-950'
    }
  ]

  return (
    <div className="space-y-6">
      <div>
        <h1 className="text-3xl font-bold tracking-tight">Euler Deconvolution Dashboard</h1>
        <p className="text-muted-foreground">
          Web application for gravity data analysis using regularized derivatives and Euler deconvolution
        </p>
      </div>

      {/* File Statistics */}
      <div className="grid gap-4 md:grid-cols-2 lg:grid-cols-4">
        <Card>
          <CardHeader className="flex flex-row items-center justify-between space-y-0 pb-2">
            <CardTitle className="text-sm font-medium">Uploaded Files</CardTitle>
            <Upload className="h-4 w-4 text-muted-foreground" />
          </CardHeader>
          <CardContent>
            <div className="text-2xl font-bold">{fileStats.uploads}</div>
            <p className="text-xs text-muted-foreground">
              .grd and .dat files
            </p>
          </CardContent>
        </Card>
        
        <Card>
          <CardHeader className="flex flex-row items-center justify-between space-y-0 pb-2">
            <CardTitle className="text-sm font-medium">Generated Files</CardTitle>
            <FileText className="h-4 w-4 text-muted-foreground" />
          </CardHeader>
          <CardContent>
            <div className="text-2xl font-bold">{fileStats.outputs}</div>
            <p className="text-xs text-muted-foreground">
              Derivatives and solutions
            </p>
          </CardContent>
        </Card>
        
        <Card>
          <CardHeader className="flex flex-row items-center justify-between space-y-0 pb-2">
            <CardTitle className="text-sm font-medium">Processing</CardTitle>
            <Calculator className="h-4 w-4 text-muted-foreground" />
          </CardHeader>
          <CardContent>
            <div className="text-2xl font-bold">FFT</div>
            <p className="text-xs text-muted-foreground">
              Tikhonov regularization
            </p>
          </CardContent>
        </Card>
        
        <Card>
          <CardHeader className="flex flex-row items-center justify-between space-y-0 pb-2">
            <CardTitle className="text-sm font-medium">Algorithm</CardTitle>
            <Zap className="h-4 w-4 text-muted-foreground" />
          </CardHeader>
          <CardContent>
            <div className="text-2xl font-bold">2D/3D</div>
            <p className="text-xs text-muted-foreground">
              Thompson & Reid methods
            </p>
          </CardContent>
        </Card>
      </div>

      {/* Workflow Steps */}
      <div>
        <h2 className="text-2xl font-semibold mb-4">Analysis Workflow</h2>
        <div className="grid gap-4 md:grid-cols-2 lg:grid-cols-3">
          {workflowSteps.map((step, index) => (
            <Card 
              key={step.title} 
              className="cursor-pointer transition-all hover:shadow-md"
              onClick={() => navigate(step.path)}
            >
              <CardHeader>
                <div className="flex items-center space-x-3">
                  <div className={`p-2 rounded-lg ${step.bgColor}`}>
                    <step.icon className={`h-6 w-6 ${step.color}`} />
                  </div>
                  <div>
                    <CardTitle className="text-lg">{index + 1}. {step.title}</CardTitle>
                  </div>
                </div>
                <CardDescription className="mt-2">
                  {step.description}
                </CardDescription>
              </CardHeader>
              <CardContent>
                <Button variant="outline" size="sm" className="w-full">
                  Go to {step.title}
                </Button>
              </CardContent>
            </Card>
          ))}
        </div>
      </div>

      {/* Quick Start */}
      <Card>
        <CardHeader>
          <CardTitle>Quick Start Guide</CardTitle>
          <CardDescription>
            Get started with Euler deconvolution analysis in a few simple steps
          </CardDescription>
        </CardHeader>
        <CardContent className="space-y-4">
          <div className="grid gap-4 md:grid-cols-2">
            <div>
              <h4 className="font-semibold mb-2">For Grid Data (.grd files):</h4>
              <ol className="list-decimal list-inside space-y-1 text-sm text-muted-foreground">
                <li>Upload your Surfer ASCII .grd file</li>
                <li>Scan for optimal alpha parameters</li>
                <li>Calculate X, Y, Z derivatives</li>
                <li>Run 3D Euler deconvolution</li>
                <li>Filter and visualize results</li>
              </ol>
            </div>
            <div>
              <h4 className="font-semibold mb-2">For Profile Data (.dat files):</h4>
              <ol className="list-decimal list-inside space-y-1 text-sm text-muted-foreground">
                <li>Upload your 2-column profile data</li>
                <li>Optimize alpha for X and Z derivatives</li>
                <li>Run 2D Euler deconvolution</li>
                <li>Apply statistical filtering</li>
                <li>Export and visualize solutions</li>
              </ol>
            </div>
          </div>
          
          <div className="flex space-x-2">
            <Button onClick={() => navigate('/upload')}>
              <Upload className="h-4 w-4 mr-2" />
              Upload Data
            </Button>
            <Button variant="outline" onClick={() => navigate('/synthetic')}>
              <Calculator className="h-4 w-4 mr-2" />
              Try with Synthetic Data
            </Button>
          </div>
        </CardContent>
      </Card>
    </div>
  )
}

export default Dashboard