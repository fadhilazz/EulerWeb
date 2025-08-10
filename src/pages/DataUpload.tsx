import React, { useState, useCallback } from 'react'
import { Card, CardContent, CardDescription, CardHeader, CardTitle } from '@/components/ui/card'
import { Button } from '@/components/ui/button'
import { Input } from '@/components/ui/input'
import { Label } from '@/components/ui/label'
import { useToast } from '@/components/ui/use-toast'
import { Upload, File, CheckCircle, AlertCircle, FileText, Grid3X3 } from 'lucide-react'
import { uploadFile, GridInfo } from '@/lib/api'
import { formatFileSize } from '@/lib/utils'

const DataUpload: React.FC = () => {
  const [dragOver, setDragOver] = useState(false)
  const [uploading, setUploading] = useState(false)
  const [uploadedFiles, setUploadedFiles] = useState<GridInfo[]>([])
  const { toast } = useToast()

  const handleDragOver = useCallback((e: React.DragEvent) => {
    e.preventDefault()
    setDragOver(true)
  }, [])

  const handleDragLeave = useCallback((e: React.DragEvent) => {
    e.preventDefault()
    setDragOver(false)
  }, [])

  const handleDrop = useCallback((e: React.DragEvent) => {
    e.preventDefault()
    setDragOver(false)
    
    const files = Array.from(e.dataTransfer.files)
    handleFiles(files)
  }, [])

  const handleFileInput = useCallback((e: React.ChangeEvent<HTMLInputElement>) => {
    if (e.target.files) {
      const files = Array.from(e.target.files)
      handleFiles(files)
    }
  }, [])

  const handleFiles = async (files: File[]) => {
    const validFiles = files.filter(file => 
      file.name.endsWith('.grd') || file.name.endsWith('.dat')
    )

    if (validFiles.length === 0) {
      toast({
        title: "Invalid file format",
        description: "Please upload .grd or .dat files only",
        variant: "destructive"
      })
      return
    }

    setUploading(true)

    for (const file of validFiles) {
      try {
        const result = await uploadFile(file)
        setUploadedFiles(prev => [...prev, result])
        
        toast({
          title: "File uploaded successfully",
          description: `${file.name} has been processed`,
        })
      } catch (error) {
        toast({
          title: "Upload failed",
          description: `Failed to upload ${file.name}: ${error instanceof Error ? error.message : 'Unknown error'}`,
          variant: "destructive"
        })
      }
    }

    setUploading(false)
  }

  const getFileTypeIcon = (filename: string) => {
    if (filename.endsWith('.grd')) {
      return <Grid3X3 className="h-5 w-5 text-blue-600" />
    } else if (filename.endsWith('.dat')) {
      return <FileText className="h-5 w-5 text-green-600" />
    }
    return <File className="h-5 w-5 text-gray-600" />
  }

  return (
    <div className="space-y-6">
      <div>
        <h1 className="text-3xl font-bold tracking-tight">Data Upload</h1>
        <p className="text-muted-foreground">
          Upload Surfer ASCII grid files (.grd) or profile data files (.dat)
        </p>
      </div>

      {/* Upload Area */}
      <Card>
        <CardHeader>
          <CardTitle>Upload Files</CardTitle>
          <CardDescription>
            Drag and drop files here or click to browse. Supported formats: .grd (Surfer ASCII), .dat (2-column profile)
          </CardDescription>
        </CardHeader>
        <CardContent>
          <div
            className={`upload-area ${dragOver ? 'dragover' : ''}`}
            onDragOver={handleDragOver}
            onDragLeave={handleDragLeave}
            onDrop={handleDrop}
            onClick={() => document.getElementById('file-input')?.click()}
          >
            <div className="flex flex-col items-center space-y-4">
              <Upload className="h-12 w-12 text-muted-foreground" />
              <div className="text-center">
                <p className="text-lg font-medium">
                  {dragOver ? 'Drop files here' : 'Click to upload or drag and drop'}
                </p>
                <p className="text-sm text-muted-foreground">
                  .grd and .dat files up to 50MB each
                </p>
              </div>
              <Input
                id="file-input"
                type="file"
                multiple
                accept=".grd,.dat"
                onChange={handleFileInput}
                className="hidden"
              />
              <Button variant="outline" disabled={uploading}>
                {uploading ? 'Uploading...' : 'Browse Files'}
              </Button>
            </div>
          </div>
        </CardContent>
      </Card>

      {/* File Format Information */}
      <div className="grid gap-4 md:grid-cols-2">
        <Card>
          <CardHeader>
            <CardTitle className="flex items-center space-x-2">
              <Grid3X3 className="h-5 w-5 text-blue-600" />
              <span>Surfer ASCII Grid (.grd)</span>
            </CardTitle>
            <CardDescription>
              Golden Software Surfer ASCII grid format (DSAA)
            </CardDescription>
          </CardHeader>
          <CardContent>
            <div className="space-y-2 text-sm">
              <p><strong>Format:</strong> DSAA header + grid values</p>
              <p><strong>Use case:</strong> 2D gravity/magnetic grids</p>
              <p><strong>Processing:</strong> 3D Euler deconvolution</p>
              <div className="bg-muted p-3 rounded text-xs font-mono">
                DSAA<br/>
                64 64<br/>
                3370306.5 3520576.2<br/>
                5698489.5 5851003.1<br/>
                -21.024 33.638<br/>
                [grid values...]
              </div>
            </div>
          </CardContent>
        </Card>

        <Card>
          <CardHeader>
            <CardTitle className="flex items-center space-x-2">
              <FileText className="h-5 w-5 text-green-600" />
              <span>Profile Data (.dat)</span>
            </CardTitle>
            <CardDescription>
              2-column ASCII format for profile analysis
            </CardDescription>
          </CardHeader>
          <CardContent>
            <div className="space-y-2 text-sm">
              <p><strong>Format:</strong> X F (space/tab separated)</p>
              <p><strong>Use case:</strong> 1D profile data</p>
              <p><strong>Processing:</strong> 2D Euler deconvolution</p>
              <div className="bg-muted p-3 rounded text-xs font-mono">
                -127 0.0120333<br/>
                -126 0.0128293<br/>
                -125 0.0095028<br/>
                [more data points...]
              </div>
            </div>
          </CardContent>
        </Card>
      </div>

      {/* Uploaded Files */}
      {uploadedFiles.length > 0 && (
        <Card>
          <CardHeader>
            <CardTitle className="flex items-center space-x-2">
              <CheckCircle className="h-5 w-5 text-green-600" />
              <span>Uploaded Files</span>
            </CardTitle>
            <CardDescription>
              Successfully uploaded and validated files
            </CardDescription>
          </CardHeader>
          <CardContent>
            <div className="space-y-4">
              {uploadedFiles.map((file, index) => (
                <div key={index} className="flex items-center justify-between p-4 border rounded-lg">
                  <div className="flex items-center space-x-3">
                    {getFileTypeIcon(file.filename)}
                    <div>
                      <p className="font-medium">{file.filename}</p>
                      <div className="flex items-center space-x-4 text-sm text-muted-foreground">
                        <span>{file.cols} × {file.rows} grid</span>
                        <span>X: {file.minx.toFixed(1)} to {file.maxx.toFixed(1)}</span>
                        <span>Y: {file.miny.toFixed(1)} to {file.maxy.toFixed(1)}</span>
                      </div>
                    </div>
                  </div>
                  <div className="text-right text-sm text-muted-foreground">
                    <p>Range: {file.min_value.toFixed(3)} to {file.max_value.toFixed(3)}</p>
                    <p>Ready for processing</p>
                  </div>
                </div>
              ))}
            </div>
          </CardContent>
        </Card>
      )}

      {/* Tips */}
      <Card>
        <CardHeader>
          <CardTitle className="flex items-center space-x-2">
            <AlertCircle className="h-5 w-5 text-blue-600" />
            <span>Tips for Best Results</span>
          </CardTitle>
        </CardHeader>
        <CardContent>
          <div className="grid gap-4 md:grid-cols-2">
            <div>
              <h4 className="font-semibold mb-2">Grid Data (.grd)</h4>
              <ul className="space-y-1 text-sm text-muted-foreground">
                <li>• Ensure regular grid spacing</li>
                <li>• Remove regional trends if needed</li>
                <li>• Check for data gaps or outliers</li>
                <li>• Minimum recommended: 32×32 grid</li>
              </ul>
            </div>
            <div>
              <h4 className="font-semibold mb-2">Profile Data (.dat)</h4>
              <ul className="space-y-1 text-sm text-muted-foreground">
                <li>• Use consistent spacing when possible</li>
                <li>• Include sufficient data points (>50)</li>
                <li>• Remove obvious outliers</li>
                <li>• Units should be consistent (m, mGal)</li>
              </ul>
            </div>
          </div>
        </CardContent>
      </Card>
    </div>
  )
}

export default DataUpload