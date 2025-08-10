#!/usr/bin/env python3
"""
Demo Aplikasi Euler Deconvolution via Terminal
Menjalankan semua fitur utama tanpa perlu web interface
"""
import sys
import os
from pathlib import Path
import pandas as pd
import numpy as np

# Add backend to path
backend_path = Path(__file__).parent / "backend"
sys.path.insert(0, str(backend_path))

def main_menu():
    """Menu utama aplikasi"""
    print("\n" + "="*60)
    print("🌟 EULER DECONVOLUTION - TERMINAL INTERFACE")
    print("="*60)
    print("1. 📂 Proses file bram.grd (data real)")
    print("2. 🧪 Generate dan proses data sintetik") 
    print("3. 📊 Lihat hasil yang sudah ada")
    print("4. 🗺️  Buat visualisasi peta dan grafik")
    print("5. 🔍 Test semua fungsi (comprehensive)")
    print("6. ❌ Keluar")
    print("="*60)
    
    while True:
        try:
            choice = input("\n🎯 Pilih menu (1-6): ").strip()
            if choice in ['1', '2', '3', '4', '5', '6']:
                return int(choice)
            else:
                print("❌ Pilihan tidak valid. Masukkan angka 1-6.")
        except KeyboardInterrupt:
            print("\n\n👋 Aplikasi dihentikan oleh user.")
            return 6

def process_bram_grd():
    """Proses file bram.grd"""
    print("\n🗂️  MEMPROSES FILE BRAM.GRD")
    print("-" * 40)
    
    try:
        from src.edgrav.io_surfer import read_surfer_grd
        from src.edgrav.regularization import c_norm_scan, regularized_derivatives_3d
        from src.edgrav.euler3d import euler_decon_3d
        from src.edgrav.filters import select_solutions_3d, filter_clusters_and_spray
        
        # Load data
        print("📥 Loading bram.grd...")
        grid_data = read_surfer_grd("bram.grd")
        print(f"✅ Data loaded: {grid_data['cols']}×{grid_data['rows']} grid")
        print(f"📊 Range: X({grid_data['minx']:.0f} to {grid_data['maxx']:.0f}), Y({grid_data['miny']:.0f} to {grid_data['maxy']:.0f})")
        print(f"📈 Gravity: {grid_data['grid'].min():.3f} to {grid_data['grid'].max():.3f} mGal")
        
        # Alpha scanning
        print("\n🔍 C-norm scanning untuk optimasi alpha...")
        alphas, cn_x, cn_y, cn_z = c_norm_scan(grid_data, 1e3, 1e8, steps=30)
        
        # Pilih alpha optimal atau default
        alpha_x, alpha_y, alpha_z = 1e5, 1e5, 1e6
        print(f"🎯 Menggunakan alpha: X={alpha_x:.0e}, Y={alpha_y:.0e}, Z={alpha_z:.0e}")
        
        # Hitung turunan
        print("\n📐 Menghitung turunan regularized...")
        dx, dy, dz, meta = regularized_derivatives_3d(
            grid_data, alpha_x=alpha_x, alpha_y=alpha_y, alpha_z=alpha_z
        )
        print(f"✅ Turunan dihitung: dX({dx.min():.6f} to {dx.max():.6f})")
        
        # Euler deconvolution
        print("\n⚡ Menjalankan 3D Euler Deconvolution...")
        Fx = {"grid": dx, **meta}
        Fy = {"grid": dy, **meta}  
        Fz = {"grid": dz, **meta}
        
        solutions = euler_decon_3d(grid_data, Fx, Fy, Fz, window=10, SI=1)
        print(f"🎯 Ditemukan {len(solutions['X'])} solusi")
        
        if len(solutions['X']) > 0:
            df = pd.DataFrame(solutions)
            print(f"📊 Kedalaman: {df['Z'].min():.1f} to {df['Z'].max():.1f} m")
            print(f"📊 SD: {df['SD'].min():.1f} to {df['SD'].max():.1f}")
            
            # Filter solusi
            print("\n🔧 Filtering solusi...")
            sd_thresh = np.percentile(df['SD'], 75)
            cn_thresh = np.percentile(df['CN'], 75)
            df_filtered = select_solutions_3d(df, sd_thresh, cn_thresh)
            print(f"✅ Setelah filter: {len(df)} → {len(df_filtered)} solusi")
            
            # Simpan hasil
            output_file = "hasil_bram_euler.csv"
            df_filtered.to_csv(output_file, index=False)
            print(f"💾 Hasil disimpan ke: {output_file}")
            
            # Tampilkan statistik
            print(f"\n📈 STATISTIK HASIL:")
            print(f"   • Total solusi: {len(df_filtered)}")
            print(f"   • Kedalaman rata-rata: {df_filtered['Z'].mean():.1f} m")
            print(f"   • SD rata-rata: {df_filtered['SD'].mean():.2f}")
            print(f"   • Range X: {df_filtered['X'].min():.0f} to {df_filtered['X'].max():.0f}")
            print(f"   • Range Y: {df_filtered['Y'].min():.0f} to {df_filtered['Y'].max():.0f}")
        
        print("\n✅ Proses bram.grd selesai!")
        
    except FileNotFoundError:
        print("❌ File bram.grd tidak ditemukan!")
    except Exception as e:
        print(f"❌ Error: {e}")

def process_synthetic_data():
    """Generate dan proses data sintetik"""
    print("\n🧪 GENERATE DAN PROSES DATA SINTETIK")
    print("-" * 40)
    
    try:
        from src.edgrav.synthetic import synth_cylinder_profile, synth_cylinder_grid
        from src.edgrav.euler2d import euler_decon_2d
        from src.edgrav.io_surfer import write_surfer_grd
        
        # Generate profile 2D
        print("📈 Generating synthetic cylinder profile...")
        x, g = synth_cylinder_profile(n=101, dx=2.0, radius=15.0, depth=25.0, density=600.0, noise_pct=5.0)
        print(f"✅ Profile generated: {len(x)} points")
        print(f"📊 X range: {x.min():.1f} to {x.max():.1f} m")
        print(f"📊 Gravity range: {g.min():.6f} to {g.max():.6f} mGal")
        
        # Simpan profile
        df_profile = pd.DataFrame({"X": x, "Gravity": g})
        profile_file = "synthetic_profile.csv"
        df_profile.to_csv(profile_file, index=False)
        print(f"💾 Profile saved to: {profile_file}")
        
        # 2D Euler deconvolution
        print("\n⚡ Running 2D Euler Deconvolution...")
        solutions_2d = euler_decon_2d(x, g, window=8, SI=1)
        print(f"🎯 Found {len(solutions_2d['X'])} solutions")
        
        if len(solutions_2d['X']) > 0:
            df_2d = pd.DataFrame(solutions_2d)
            print(f"📊 Depth range: {df_2d['Z'].min():.1f} to {df_2d['Z'].max():.1f} m")
            print(f"📊 Expected depth: ~25 m (synthetic cylinder)")
            
            # Simpan hasil 2D
            results_2d_file = "hasil_2d_euler.csv"
            df_2d.to_csv(results_2d_file, index=False)
            print(f"💾 2D results saved to: {results_2d_file}")
            
            # Tampilkan solusi terbaik
            best_solutions = df_2d.nsmallest(5, 'SD')
            print(f"\n🏆 TOP 5 SOLUSI TERBAIK:")
            for i, (_, row) in enumerate(best_solutions.iterrows(), 1):
                print(f"   {i}. X={row['X']:.1f}m, Z={row['Z']:.1f}m, SD={row['SD']:.2f}")
        
        # Generate grid 3D
        print(f"\n🗂️  Generating synthetic 3D grid...")
        grid_3d = synth_cylinder_grid(nx=24, ny=24, dx=2000, dy=2000, 
                                     radius=8000, depth=12000, density=500)
        print(f"✅ 3D grid generated: {grid_3d['cols']}×{grid_3d['rows']}")
        
        # Simpan grid
        grid_file = "synthetic_3d_grid.grd"
        grid_data = grid_3d.copy()
        grid_array = grid_data.pop("grid")
        write_surfer_grd(grid_file, grid_array, **grid_data)
        print(f"💾 3D grid saved to: {grid_file}")
        
        print("\n✅ Proses data sintetik selesai!")
        
    except Exception as e:
        print(f"❌ Error: {e}")
        import traceback
        traceback.print_exc()

def view_results():
    """Lihat hasil yang sudah ada"""
    print("\n📊 MELIHAT HASIL YANG ADA")
    print("-" * 40)
    
    # Cari file hasil
    result_files = []
    for pattern in ["*.csv", "*.grd", "*.dat"]:
        result_files.extend(Path(".").glob(pattern))
    
    if not result_files:
        print("❌ Tidak ada file hasil ditemukan.")
        return
    
    print("📄 File hasil yang tersedia:")
    for i, file in enumerate(result_files, 1):
        size = file.stat().st_size
        print(f"   {i}. {file.name} ({size:,} bytes)")
    
    try:
        choice = input(f"\n🔍 Pilih file untuk dilihat (1-{len(result_files)}) atau Enter untuk kembali: ").strip()
        if not choice:
            return
            
        file_idx = int(choice) - 1
        selected_file = result_files[file_idx]
        
        print(f"\n📖 Membaca {selected_file.name}...")
        
        if selected_file.suffix == '.csv':
            df = pd.read_csv(selected_file)
            print(f"✅ Data loaded: {len(df)} rows, {len(df.columns)} columns")
            print(f"\n📊 Kolom: {', '.join(df.columns.tolist())}")
            print(f"\n🔍 Preview (5 baris pertama):")
            print(df.head().to_string(index=False))
            
            if len(df) > 5:
                print(f"\n📈 Statistik:")
                print(df.describe().round(3).to_string())
                
        elif selected_file.suffix == '.grd':
            from src.edgrav.io_surfer import read_surfer_grd
            grid_data = read_surfer_grd(str(selected_file))
            print(f"✅ Grid loaded: {grid_data['cols']}×{grid_data['rows']}")
            print(f"📊 X range: {grid_data['minx']:.3f} to {grid_data['maxx']:.3f}")
            print(f"📊 Y range: {grid_data['miny']:.3f} to {grid_data['maxy']:.3f}")
            print(f"📈 Value range: {grid_data['grid'].min():.6f} to {grid_data['grid'].max():.6f}")
            
        else:
            # Text file
            with open(selected_file, 'r') as f:
                content = f.read()
                lines = content.split('\n')
                print(f"✅ File loaded: {len(lines)} lines")
                print(f"\n🔍 Preview (10 baris pertama):")
                for i, line in enumerate(lines[:10], 1):
                    print(f"   {i:2d}: {line}")
                    
    except (ValueError, IndexError):
        print("❌ Pilihan tidak valid.")
    except Exception as e:
        print(f"❌ Error reading file: {e}")

def create_visualizations():
    """Buat visualisasi peta dan grafik"""
    print("\n🗺️  MEMBUAT VISUALISASI PETA DAN GRAFIK")
    print("-" * 40)
    
    try:
        from src.edgrav.matplotlib_viz import (
            plot_gravity_map, plot_euler_solutions_map, 
            plot_derivatives_maps, plot_depth_histogram,
            plot_profile_data, plot_2d_euler_solutions,
            create_comprehensive_report
        )
        from src.edgrav.io_surfer import read_surfer_grd
        from src.edgrav.regularization import regularized_derivatives_3d
        from src.edgrav.synthetic import synth_cylinder_profile
        import pandas as pd
        import os
        
        # Buat direktori visualisasi
        viz_dir = "visualizations"
        os.makedirs(viz_dir, exist_ok=True)
        
        print("📊 Pilih jenis visualisasi:")
        print("1. 🗺️  Peta gravitasi bram.grd")
        print("2. 📈 Peta solusi Euler dari hasil yang ada")
        print("3. 📊 Histogram distribusi kedalaman")
        print("4. 🧪 Profil data sintetik")
        print("5. 📋 Laporan lengkap (semua visualisasi)")
        
        choice = input("\n🎯 Pilih visualisasi (1-5): ").strip()
        
        if choice == "1":
            # Gravity map
            print("\n🗺️  Membuat peta gravitasi...")
            try:
                grid_data = read_surfer_grd("bram.grd")
                save_path = os.path.join(viz_dir, "gravity_map.png")
                plot_gravity_map(grid_data, save_path=save_path, show=True)
                print(f"✅ Peta gravitasi berhasil dibuat!")
            except FileNotFoundError:
                print("❌ File bram.grd tidak ditemukan!")
            
        elif choice == "2":
            # Euler solutions map
            print("\n📈 Membuat peta solusi Euler...")
            try:
                # Cari file hasil Euler
                result_files = [f for f in os.listdir(".") if f.startswith("hasil_") and f.endswith(".csv")]
                if not result_files:
                    print("❌ Tidak ada file hasil Euler ditemukan. Jalankan analisis terlebih dahulu.")
                    return
                
                # Ambil file terbaru
                latest_file = max(result_files, key=os.path.getmtime)
                print(f"📄 Menggunakan file: {latest_file}")
                
                df = pd.read_csv(latest_file)
                
                # Load background gravity jika ada
                try:
                    grid_data = read_surfer_grd("bram.grd")
                except:
                    grid_data = None
                
                # Plot dengan warna berdasarkan kedalaman
                save_path = os.path.join(viz_dir, "euler_solutions_depth.png")
                plot_euler_solutions_map(df, grid_data, color_by='Z', 
                                       title="Euler Solutions (colored by Depth)",
                                       save_path=save_path, show=True)
                
                # Plot dengan warna berdasarkan SD
                save_path_sd = os.path.join(viz_dir, "euler_solutions_sd.png")
                plot_euler_solutions_map(df, grid_data, color_by='SD',
                                       title="Euler Solutions (colored by Standard Deviation)",
                                       save_path=save_path_sd, show=True)
                
                print(f"✅ Peta solusi Euler berhasil dibuat!")
                
            except Exception as e:
                print(f"❌ Error: {e}")
        
        elif choice == "3":
            # Histogram
            print("\n📊 Membuat histogram distribusi...")
            try:
                result_files = [f for f in os.listdir(".") if f.startswith("hasil_") and f.endswith(".csv")]
                if not result_files:
                    print("❌ Tidak ada file hasil ditemukan.")
                    return
                
                latest_file = max(result_files, key=os.path.getmtime)
                df = pd.read_csv(latest_file)
                
                save_path = os.path.join(viz_dir, "depth_histogram.png")
                plot_depth_histogram(df, save_path=save_path, show=True)
                print(f"✅ Histogram berhasil dibuat!")
                
            except Exception as e:
                print(f"❌ Error: {e}")
        
        elif choice == "4":
            # Synthetic profile
            print("\n🧪 Membuat visualisasi profil sintetik...")
            try:
                # Generate synthetic profile
                x, g = synth_cylinder_profile(n=101, dx=2.0, radius=12.0, depth=20.0, 
                                            density=500.0, noise_pct=3.0)
                
                save_path = os.path.join(viz_dir, "synthetic_profile.png")
                plot_profile_data(x, g, title="Synthetic Cylinder Profile", 
                                save_path=save_path, show=True)
                
                # Also create 2D Euler analysis
                from src.edgrav.euler2d import euler_decon_2d
                solutions_2d = euler_decon_2d(x, g, window=8, SI=1)
                
                if len(solutions_2d['X']) > 0:
                    df_2d = pd.DataFrame(solutions_2d)
                    save_path_2d = os.path.join(viz_dir, "synthetic_2d_euler.png")
                    plot_2d_euler_solutions(df_2d, x, g, save_path=save_path_2d, show=True)
                
                print(f"✅ Visualisasi profil sintetik berhasil dibuat!")
                
            except Exception as e:
                print(f"❌ Error: {e}")
                import traceback
                traceback.print_exc()
        
        elif choice == "5":
            # Comprehensive report
            print("\n📋 Membuat laporan visualisasi lengkap...")
            try:
                # Load gravity data
                try:
                    grid_data = read_surfer_grd("bram.grd")
                    print("✅ Data gravitasi loaded")
                except:
                    print("⚠️  bram.grd tidak ditemukan, membuat data sintetik...")
                    from src.edgrav.synthetic import synth_cylinder_grid
                    grid_data = synth_cylinder_grid(nx=32, ny=32, dx=1000, dy=1000,
                                                  radius=8000, depth=12000, density=400)
                
                # Load Euler results
                result_files = [f for f in os.listdir(".") if f.startswith("hasil_") and f.endswith(".csv")]
                if result_files:
                    latest_file = max(result_files, key=os.path.getmtime)
                    euler_df = pd.read_csv(latest_file)
                    print(f"✅ Hasil Euler loaded: {len(euler_df)} solusi")
                else:
                    print("⚠️  Tidak ada hasil Euler, membuat analisis cepat...")
                    from src.edgrav.regularization import regularized_derivatives_3d
                    from src.edgrav.euler3d import euler_decon_3d
                    
                    dx, dy, dz, meta = regularized_derivatives_3d(grid_data, 1e5, 1e5, 1e6)
                    Fx = {"grid": dx, **meta}
                    Fy = {"grid": dy, **meta}
                    Fz = {"grid": dz, **meta}
                    
                    solutions = euler_decon_3d(grid_data, Fx, Fy, Fz, window=8, SI=1)
                    euler_df = pd.DataFrame(solutions)
                    derivatives = (dx, dy, dz)
                
                # Create comprehensive report
                if 'derivatives' not in locals():
                    derivatives = None
                    meta = None
                
                created_files = create_comprehensive_report(
                    grid_data, euler_df, derivatives, meta, 
                    output_dir=viz_dir, show_plots=True
                )
                
                print(f"\n🎉 Laporan lengkap berhasil dibuat!")
                print(f"📁 Lokasi: {viz_dir}/")
                print(f"📄 File yang dibuat: {len(created_files)}")
                for file in created_files:
                    print(f"   • {os.path.basename(file)}")
                
            except Exception as e:
                print(f"❌ Error: {e}")
                import traceback
                traceback.print_exc()
        
        else:
            print("❌ Pilihan tidak valid.")
            
    except Exception as e:
        print(f"❌ Error importing visualization modules: {e}")
        print("💡 Pastikan matplotlib sudah terinstall: pip install matplotlib")

def comprehensive_test():
    """Test komprehensif semua fungsi"""
    print("\n🔍 COMPREHENSIVE TEST - SEMUA FUNGSI")
    print("-" * 40)
    
    # Jalankan demo yang sudah ada
    try:
        exec(open("demo_application.py").read())
    except Exception as e:
        print(f"❌ Error running comprehensive test: {e}")

def main():
    """Fungsi utama"""
    print("🚀 Memulai Euler Deconvolution Terminal Interface...")
    
    while True:
        choice = main_menu()
        
        if choice == 1:
            process_bram_grd()
        elif choice == 2:
            process_synthetic_data()
        elif choice == 3:
            view_results()
        elif choice == 4:
            create_visualizations()
        elif choice == 5:
            comprehensive_test()
        elif choice == 6:
            print("\n👋 Terima kasih telah menggunakan Euler Deconvolution!")
            break
            
        input("\n⏸️  Tekan Enter untuk kembali ke menu utama...")

if __name__ == "__main__":
    main()