import React from 'react'
import { NavLink } from 'react-router-dom'
import { 
  Upload, 
  Settings, 
  Calculator, 
  Zap, 
  Filter, 
  BarChart3, 
  Beaker,
  Home
} from 'lucide-react'
import { cn } from '@/lib/utils'

const navigation = [
  { name: 'Dashboard', href: '/', icon: Home },
  { name: 'Data Upload', href: '/upload', icon: Upload },
  { name: 'Alpha Optimization', href: '/alpha', icon: Settings },
  { name: 'Derivatives', href: '/derivatives', icon: Calculator },
  { name: 'Euler Deconvolution', href: '/euler', icon: Zap },
  { name: 'Filtering', href: '/filtering', icon: Filter },
  { name: 'Visualization', href: '/visualization', icon: BarChart3 },
  { name: 'Synthetic Data', href: '/synthetic', icon: Beaker },
]

const Sidebar: React.FC = () => {
  return (
    <div className="w-64 border-r bg-background/95 backdrop-blur supports-[backdrop-filter]:bg-background/60">
      <nav className="flex flex-col space-y-1 p-4">
        {navigation.map((item) => (
          <NavLink
            key={item.name}
            to={item.href}
            className={({ isActive }) =>
              cn(
                'flex items-center space-x-3 rounded-md px-3 py-2 text-sm font-medium transition-colors hover:bg-accent hover:text-accent-foreground',
                isActive
                  ? 'bg-accent text-accent-foreground'
                  : 'text-muted-foreground'
              )
            }
          >
            <item.icon className="h-5 w-5" />
            <span>{item.name}</span>
          </NavLink>
        ))}
      </nav>
    </div>
  )
}

export default Sidebar