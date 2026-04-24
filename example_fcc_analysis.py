#!/usr/bin/env python3
"""
Script de ejemplo: Genera una estructura FCC sintética y crea dataset completo con todos los algoritmos
"""

import numpy as np
from lammps_to_ovito import LAMMPSAnalyzer
from graph_analyzer import GraphDatasetAnalyzer


def create_fcc_lattice(lattice_constant=4.05, nx=5, ny=5, nz=5):
    """
    Crear una estructura FCC sintética (ej: Aluminio)
    
    Parameters:
    -----------
    lattice_constant : float
        Constante de red en Angstroms
    nx, ny, nz : int
        Número de celdas unitarias en cada dirección
    """
    # Posiciones base de FCC en una celda unitaria
    fcc_base = np.array([
        [0.0, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.5, 0.0, 0.5],
        [0.0, 0.5, 0.5]
    ])
    
    positions = []
    
    # Replicar celda unitaria
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                offset = np.array([i, j, k])
                for base_pos in fcc_base:
                    pos = (base_pos + offset) * lattice_constant
                    positions.append(pos)
    
    positions = np.array(positions)
    
    # Dimensiones de la caja
    box = np.array([
        [0, nx * lattice_constant],
        [0, ny * lattice_constant],
        [0, nz * lattice_constant]
    ])
    
    return positions, box


def write_lammps_data(filename, positions, box, atom_type=1):
    """
    Escribir archivo LAMMPS data
    """
    num_atoms = len(positions)
    
    with open(filename, 'w') as f:
        f.write("# FCC structure generated for testing\n\n")
        f.write(f"{num_atoms} atoms\n")
        f.write("1 atom types\n\n")
        
        f.write(f"{box[0][0]:.6f} {box[0][1]:.6f} xlo xhi\n")
        f.write(f"{box[1][0]:.6f} {box[1][1]:.6f} ylo yhi\n")
        f.write(f"{box[2][0]:.6f} {box[2][1]:.6f} zlo zhi\n\n")
        
        f.write("Masses\n\n")
        f.write("1 26.982  # Al\n\n")
        
        f.write("Atoms\n\n")
        for i, pos in enumerate(positions, 1):
            f.write(f"{i} {atom_type} {pos[0]:.6f} {pos[1]:.6f} {pos[2]:.6f}\n")
    
    print(f"✓ Archivo LAMMPS creado: {filename}")
    print(f"  • Átomos: {num_atoms}")
    print(f"  • Caja: {box[0][1]:.2f} x {box[1][1]:.2f} x {box[2][1]:.2f} Å³")


def main():
    print("="*70)
    print("EJEMPLO: Dataset Completo de Estructura FCC con Todos los Algoritmos")
    print("="*70)
    
    # Parámetros
    lattice_constant = 4.05  # Aluminio
    nx, ny, nz = 5, 5, 5
    edge_threshold = 0.0
    csp_neighbors = 12
    
    print(f"\nParámetros:")
    print(f"  • Constante de red: {lattice_constant} Å")
    print(f"  • Celdas unitarias: {nx} x {ny} x {nz}")
    print(f"  • Edge threshold (Voronoi): {edge_threshold}")
    print(f"  • Vecinos CSP: {csp_neighbors}")
    
    # 1. Generar estructura FCC
    print("\n" + "-"*70)
    print("PASO 1: Generando estructura FCC")
    print("-"*70)
    positions, box = create_fcc_lattice(lattice_constant, nx, ny, nz)
    
    # 2. Escribir archivo LAMMPS
    print("\n" + "-"*70)
    print("PASO 2: Escribiendo archivo LAMMPS")
    print("-"*70)
    filename = "fcc_example.data"
    write_lammps_data(filename, positions, box)
    
    # 3. Generar dataset completo con todos los algoritmos
    print("\n" + "-"*70)
    print("PASO 3: Generando Dataset con Todos los Algoritmos")
    print("-"*70)
    print("Algoritmos que se aplicarán:")
    print("  • CNA - Common Neighbor Analysis")
    print("  • PTM - Polyhedral Template Matching")
    print("  • CSP - Centro-Symmetry Parameter")
    print("  • DXA - Dislocation Extraction Algorithm")
    print("  • Voronoi Analysis (genera aristas del grafo)")
    
    analyzer = LAMMPSAnalyzer(filename)
    dataset = analyzer.generate_complete_dataset(
        edge_threshold=edge_threshold,
        csp_neighbors=csp_neighbors
    )
    
    # 4. Exportar dataset
    print("\n" + "-"*70)
    print("PASO 4: Exportando Dataset")
    print("-"*70)
    json_file = 'fcc_dataset.json'
    analyzer.export_dataset_to_json(dataset, json_file)
    analyzer.export_graph_to_gml('fcc_graph.gml')
    analyzer.export_graph_to_edgelist('fcc_graph.edgelist')
    
    # 5. Analizar grafo generado
    print("\n" + "-"*70)
    print("PASO 5: Analizando Grafo Generado")
    print("-"*70)
    graph_analyzer = GraphDatasetAnalyzer(json_file)
    graph_analyzer.generate_complete_report('fcc_analysis')
    
    # 6. Validación: Una estructura FCC perfecta debería tener:
    print("\n" + "-"*70)
    print("PASO 6: Validación de Resultados FCC")
    print("-"*70)
    print("\nEsperado para FCC perfecto:")
    print("  • Estructura CNA = 100% FCC")
    print("  • Estructura PTM = 100% FCC")
    print("  • Coordinación Voronoi = 12")
    print(f"  • Primera distancia vecino = {lattice_constant/np.sqrt(2):.3f} Å")
    print("  • CSP muy bajo (estructura perfecta, sin defectos)")
    
    print("\nObtenido:")
    
    # CNA
    if 'FCC' in dataset['cna']['distribution']:
        fcc_percentage = (dataset['cna']['distribution']['FCC'] / 
                         dataset['basic_info']['num_particles']) * 100
        print(f"  • CNA - FCC: {fcc_percentage:.2f}%")
    
    # PTM
    if 'FCC' in dataset['ptm']['distribution']:
        fcc_percentage = (dataset['ptm']['distribution']['FCC'] / 
                         dataset['basic_info']['num_particles']) * 100
        print(f"  • PTM - FCC: {fcc_percentage:.2f}%")
    
    # Coordinación Voronoi
    voronoi_coords = [node.get('voronoi_coordination', 0) 
                      for node in dataset['graph']['nodes']]
    if voronoi_coords:
        print(f"  • Coordinación Voronoi promedio: {np.mean(voronoi_coords):.3f}")
    
    # CSP
    print(f"  • CSP promedio: {dataset['centrosymmetry']['mean']:.6f}")
    print(f"  • Defectos detectados: {dataset['centrosymmetry']['num_defects']}")
    
    # Distancias
    first_neighbor_distance = lattice_constant / np.sqrt(2)
    print(f"  • Primera distancia teórica: {first_neighbor_distance:.3f} Å")
    
    if len(dataset['graph']['edges']) > 0:
        edge_lengths = [edge['distance'] for edge in dataset['graph']['edges']]
        min_edge = np.min(edge_lengths)
        print(f"  • Primera distancia medida: {min_edge:.3f} Å")
        error = abs(min_edge - first_neighbor_distance) / first_neighbor_distance * 100
        print(f"  • Error relativo: {error:.2f}%")
    
    print("\n" + "="*70)
    print("EJEMPLO COMPLETADO")
    print("="*70)
    print("\nArchivos generados:")
    print("  • fcc_example.data - Estructura LAMMPS")
    print("  • fcc_dataset.json - Dataset completo con todos los algoritmos")
    print("  • fcc_graph.gml - Grafo en formato GML")
    print("  • fcc_graph.edgelist - Lista de aristas")
    print("  • fcc_analysis_degree_dist.png - Distribución de grados")
    print("  • fcc_analysis_structures.png - Distribución de estructuras (CNA/PTM)")
    print("  • fcc_analysis_csp.png - Distribución de centrosimetría")
    print("  • fcc_analysis_voronoi_vol.png - Volúmenes de Voronoi")
    print("  • fcc_analysis_edge_lengths.png - Longitudes de aristas")
    print("\n")


if __name__ == "__main__":
    main()
