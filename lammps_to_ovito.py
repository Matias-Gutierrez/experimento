#!/usr/bin/env python3

import numpy as np
from ovito.io import import_file, export_file
from ovito.modifiers import *
from ovito.pipeline import Pipeline
import argparse
import sys
import json


class LAMMPSAnalyzer:
       
    def __init__(self, filename):
        self.filename = filename
        self.pipeline = None
        self.graph_data = {
            'nodes': [],
            'edges': [],
            'node_features': {},
            'edge_features': {}
        }
        self.load_file()
    
    def load_file(self):
        try:
            self.pipeline = import_file(self.filename)
            print(f" = Archivo cargado exitosamente: {self.filename}")
        except Exception as e:
            print(f" ! Error al cargar archivo: {e}")
            sys.exit(1)
    
    def get_basic_info(self):
        data = self.pipeline.compute()
        
        info = {
            'num_particles': data.particles.count,
            'num_particle_types': len(np.unique(data.particles.particle_types)),
            'simulation_cell': data.cell[:, :],
            'cell_volume': data.cell.volume,
            'is_periodic': data.cell.pbc,
        }
        
        info['available_properties'] = list(data.particles.keys())
        
        return info
    
    def apply_cna_analysis(self):

        print("\n[Aplicando CNA - Common Neighbor Analysis]")
        
        # Crear nuevo pipeline desde el archivo
        cna_pipeline = import_file(self.filename)
        cna_pipeline.modifiers.append(CommonNeighborAnalysisModifier(mode=CommonNeighborAnalysisModifier.Mode.AdaptiveCutoff))
        
        data = cna_pipeline.compute()
        structure_types = data.particles['Structure Type']
        
        structure_names = {0: 'Other', 1: 'FCC', 2: 'HCP', 3: 'BCC', 4: 'ICO'}
        
        unique, counts = np.unique(structure_types, return_counts=True)
        distribution = {
            structure_names.get(int(t), f'Type{t}'): int(c) 
            for t, c in zip(unique, counts)
        }
        
        print(f"  = CNA completado: {distribution}")
        
        return {
            'structure_types': structure_types,
            'distribution': distribution
        }
    
    def apply_ptm_analysis(self):
        
        print("\n[Aplicando PTM - Polyhedral Template Matching]")
        
        ptm_pipeline = import_file(self.filename)
        ptm_pipeline.modifiers.append(PolyhedralTemplateMatchingModifier(
            rmsd_cutoff=0.1,
            output_orientation=True,
            output_rmsd=True,
            output_interatomic_distance=True,
            output_ordering=True
        ))
        
        data = ptm_pipeline.compute()
        
        structure_names = {
            0: 'Other', 1: 'FCC', 2: 'HCP', 3: 'BCC', 
            4: 'ICO', 5: 'SC', 6: 'Cubic-diamond', 
            7: 'Hex-diamond', 8: 'Graphene'
        }
        
        structure_types = data.particles['Structure Type']
        unique, counts = np.unique(structure_types, return_counts=True)
        distribution = {
            structure_names.get(int(t), f'Type{t}'): int(c) 
            for t, c in zip(unique, counts)
        }
        
        ptm_data = {
            'structure_types': structure_types,
            'distribution': distribution
        }
        
        # Propiedades adicionales si están disponibles
        if 'RMSD' in data.particles.keys():
            ptm_data['rmsd'] = data.particles['RMSD']
            ptm_data['rmsd_stats'] = {
                'mean': float(np.mean(data.particles['RMSD'])),
                'std': float(np.std(data.particles['RMSD'])),
                'max': float(np.max(data.particles['RMSD']))
            }
        
        if 'Interatomic Distance' in data.particles.keys():
            ptm_data['interatomic_distance'] = data.particles['Interatomic Distance']
        
        print(f"  + PTM completado: {distribution}")
        
        return ptm_data
    
    def apply_centrosymmetry_analysis(self, num_neighbors=12):

        print(f"\n[Aplicando Centro-Symmetry Parameter - {num_neighbors} vecinos]")
        
        csp_pipeline = import_file(self.filename)
        csp_pipeline.modifiers.append(CentroSymmetryModifier(num_neighbors=num_neighbors))
        
        data = csp_pipeline.compute()
        csp_values = data.particles['Centrosymmetry']
        
        stats = {
            'csp_values': csp_values,
            'mean': float(np.mean(csp_values)),
            'std': float(np.std(csp_values)),
            'min': float(np.min(csp_values)),
            'max': float(np.max(csp_values)),
            'median': float(np.median(csp_values))
        }
        
        threshold = np.mean(csp_values) + 2 * np.std(csp_values)
        num_defects = np.sum(csp_values > threshold)
        stats['defect_threshold'] = float(threshold)
        stats['num_defects'] = int(num_defects)
        stats['defect_fraction'] = float(num_defects / len(csp_values))
        
        print(f"  ✓ CSP completado: {num_defects} defectos detectados ({stats['defect_fraction']*100:.2f}%)")
        
        return stats
    
    def apply_dxa_analysis(self):

        print("\n[Aplicando DXA - Dislocation Extraction Algorithm]")
        
        try:
            dxa_pipeline = import_file(self.filename)
            dxa_pipeline.modifiers.append(DislocationAnalysisModifier(
                input_crystal_structure=DislocationAnalysisModifier.Lattice.FCC
            ))
            
            data = dxa_pipeline.compute()
            
            dxa_data = {
                'applied': True,
                'dislocation_length': 0,
                'num_segments': 0
            }
            
            # Obtener información de dislocaciones si existe
            if 'dislocation-segments' in data.tables.keys():
                segments_table = data.tables['dislocation-segments']
                dxa_data['num_segments'] = len(segments_table)
                
                if 'Length' in segments_table.keys():
                    lengths = segments_table['Length']
                    dxa_data['dislocation_length'] = float(np.sum(lengths))
                    dxa_data['avg_segment_length'] = float(np.mean(lengths))
            
            print(f"  ✓ DXA completado: {dxa_data['num_segments']} segmentos, longitud total: {dxa_data['dislocation_length']:.2f} Å")
            
            return dxa_data
            
        except Exception as e:
            print(f"  ⚠ DXA no aplicable a esta estructura: {e}")
            return {'applied': False, 'error': str(e)}
    
    def apply_voronoi_analysis(self):
        """
        Análisis de Voronoi
        CLAVE: Genera las aristas del grafo basadas en vecindad de Voronoi
        """
        print("\n[Aplicando Análisis de Voronoi - Generando aristas del grafo]")
        
        voronoi_pipeline = import_file(self.filename)
        voronoi_pipeline.modifiers.append(VoronoiAnalysisModifier(
            compute_indices=True,
            use_radii=False,
            edge_threshold=0.0
        ))
        
        data = voronoi_pipeline.compute()
        
        # Obtener índices de Voronoi
        voronoi_indices = data.particles['Voronoi Index']
        
        # Información sobre poliedros de Voronoi
        voronoi_data = {
            'voronoi_indices': voronoi_indices,
            'num_particles': data.particles.count
        }
        
        # Extraer coordenadas de adyacencia (vecinos de Voronoi)
        # Esto genera las ARISTAS del grafo
        if 'Atomic Volume' in data.particles.keys():
            voronoi_data['atomic_volumes'] = data.particles['Atomic Volume']
            voronoi_data['volume_stats'] = {
                'mean': float(np.mean(data.particles['Atomic Volume'])),
                'std': float(np.std(data.particles['Atomic Volume'])),
                'min': float(np.min(data.particles['Atomic Volume'])),
                'max': float(np.max(data.particles['Atomic Volume']))
            }
        
        # Número de caras de Voronoi (vecinos)
        if 'Coordination' in data.particles.keys():
            voronoi_data['voronoi_coordination'] = data.particles['Coordination']
        
        print(f"  ✓ Voronoi completado")
        
        return voronoi_data
    
    def generate_graph_from_voronoi(self, edge_threshold=0.0):
        """
        Generar grafo usando poliedros de Voronoi
        Los vecinos de Voronoi definen las aristas del grafo
        """
        print("\n[Generando Grafo desde Voronoi]")
        
        # Pipeline con Voronoi
        graph_pipeline = import_file(self.filename)
        graph_pipeline.modifiers.append(VoronoiAnalysisModifier(
            compute_indices=True,
            use_radii=False,
            edge_threshold=edge_threshold,
            generate_bonds=True  # IMPORTANTE: genera enlaces basados en Voronoi
        ))
        
        data = graph_pipeline.compute()
        positions = data.particles.positions
        
        # NODOS: cada átomo es un nodo
        self.graph_data['nodes'] = [
            {
                'id': int(i),
                'position': positions[i].tolist(),
                'type': int(data.particles.particle_types[i])
            }
            for i in range(data.particles.count)
        ]
        
        # ARISTAS: basadas en vecindad de Voronoi
        if data.particles.bonds and data.particles.bonds.count > 0:
            bond_topology = data.particles.bonds.topology
            
            # Calcular propiedades de aristas
            for bond in bond_topology:
                i, j = int(bond[0]), int(bond[1])
                
                # Vector de enlace
                vec = data.cell.delta_vector(positions[i], positions[j])
                distance = float(np.linalg.norm(vec))
                
                self.graph_data['edges'].append({
                    'source': i,
                    'target': j,
                    'distance': distance,
                    'vector': vec.tolist()
                })
        
        print(f"  ✓ Grafo generado:")
        print(f"    - Nodos (átomos): {len(self.graph_data['nodes'])}")
        print(f"    - Aristas (vecinos Voronoi): {len(self.graph_data['edges'])}")
        
        return self.graph_data
    
    def calculate_coordination_numbers(self, cutoff=3.5):
        """Calcular números de coordinación"""
        coord_pipeline = import_file(self.filename)
        coord_pipeline.modifiers.append(CoordinationAnalysisModifier(
            cutoff=cutoff,
            number_of_bins=200
        ))
        
        data = coord_pipeline.compute()
        coord_numbers = data.particles['Coordination']
        
        stats = {
            'mean_coordination': np.mean(coord_numbers),
            'std_coordination': np.std(coord_numbers),
            'min_coordination': np.min(coord_numbers),
            'max_coordination': np.max(coord_numbers),
        }
        
        return stats
    
    def generate_complete_dataset(self, edge_threshold=0.0, csp_neighbors=12):
        """
        Generar dataset completo usando todos los algoritmos:
        - CNA (Common Neighbor Analysis)
        - PTM (Polyhedral Template Matching)
        - CSP (Centro-Symmetry Parameter)
        - DXA (Dislocation Extraction Algorithm)
        - Voronoi Analysis (para generar aristas del grafo)
        """
        print("\n" + "="*70)
        print("GENERANDO DATASET COMPLETO CON MÚLTIPLES ALGORITMOS")
        print("="*70)
        
        dataset = {
            'metadata': {
                'filename': self.filename,
                'edge_threshold': edge_threshold,
                'csp_neighbors': csp_neighbors
            }
        }
        
        # 1. Información básica
        print("\n[1] Información Básica")
        dataset['basic_info'] = self.get_basic_info()
        print(f"  ✓ {dataset['basic_info']['num_particles']} átomos")
        
        # 2. CNA - Common Neighbor Analysis
        dataset['cna'] = self.apply_cna_analysis()
        
        # 3. PTM - Polyhedral Template Matching
        dataset['ptm'] = self.apply_ptm_analysis()
        
        # 4. Centro-Symmetry Parameter
        dataset['centrosymmetry'] = self.apply_centrosymmetry_analysis(csp_neighbors)
        
        # 5. DXA - Dislocation Analysis
        dataset['dxa'] = self.apply_dxa_analysis()
        
        # 6. Voronoi Analysis
        dataset['voronoi'] = self.apply_voronoi_analysis()
        
        # 7. Generar grafo desde Voronoi
        dataset['graph'] = self.generate_graph_from_voronoi(edge_threshold)
        
        # 8. Agregar features a los nodos del grafo
        self.add_node_features(dataset)
        
        print("\n" + "="*70)
        print("DATASET COMPLETADO")
        print("="*70)
        
        return dataset
    
    def add_node_features(self, dataset):
        """
        Agregar features de los diferentes algoritmos a cada nodo del grafo
        """
        print("\n[Agregando features a nodos del grafo]")
        
        num_nodes = len(dataset['graph']['nodes'])
        
        # Features de CNA
        if 'cna' in dataset and 'structure_types' in dataset['cna']:
            cna_types = dataset['cna']['structure_types']
            for i in range(num_nodes):
                if 'cna_structure' not in dataset['graph']['nodes'][i]:
                    dataset['graph']['nodes'][i]['cna_structure'] = int(cna_types[i])
        
        # Features de PTM
        if 'ptm' in dataset and 'structure_types' in dataset['ptm']:
            ptm_types = dataset['ptm']['structure_types']
            for i in range(num_nodes):
                if 'ptm_structure' not in dataset['graph']['nodes'][i]:
                    dataset['graph']['nodes'][i]['ptm_structure'] = int(ptm_types[i])
        
        # Features de CSP
        if 'centrosymmetry' in dataset and 'csp_values' in dataset['centrosymmetry']:
            csp_values = dataset['centrosymmetry']['csp_values']
            for i in range(num_nodes):
                if 'centrosymmetry' not in dataset['graph']['nodes'][i]:
                    dataset['graph']['nodes'][i]['centrosymmetry'] = float(csp_values[i])
        
        # Features de Voronoi
        if 'voronoi' in dataset:
            if 'atomic_volumes' in dataset['voronoi']:
                volumes = dataset['voronoi']['atomic_volumes']
                for i in range(num_nodes):
                    dataset['graph']['nodes'][i]['voronoi_volume'] = float(volumes[i])
            
            if 'voronoi_coordination' in dataset['voronoi']:
                coords = dataset['voronoi']['voronoi_coordination']
                for i in range(num_nodes):
                    dataset['graph']['nodes'][i]['voronoi_coordination'] = int(coords[i])
        
        print(f"  ✓ Features agregadas a {num_nodes} nodos")
    
    def export_dataset_to_json(self, dataset, output_file):
        """
        Exportar dataset a JSON para machine learning
        """
        # Convertir arrays de numpy y objetos de OVITO a tipos serializables
        def convert_to_serializable(obj):
            if isinstance(obj, np.ndarray):
                return obj.tolist()
            elif isinstance(obj, (np.integer, np.int32, np.int64)):
                return int(obj)
            elif isinstance(obj, (np.floating, np.float32, np.float64)):
                return float(obj)
            elif isinstance(obj, dict):
                return {key: convert_to_serializable(value) for key, value in obj.items()}
            elif isinstance(obj, (list, tuple)):
                return [convert_to_serializable(item) for item in obj]
            elif hasattr(obj, '__array__'):  # Objetos tipo Property de OVITO
                return convert_to_serializable(np.array(obj))
            elif hasattr(obj, 'tolist'):  # Otros objetos con método tolist
                return obj.tolist()
            else:
                return obj
        
        # Crear copia del dataset sin objetos Property
        clean_dataset = {}
        
        for key, value in dataset.items():
            if key in ['metadata', 'basic_info']:
                # Estas secciones son simples
                clean_dataset[key] = convert_to_serializable(value)
            elif key == 'cna':
                clean_dataset[key] = {
                    'distribution': value.get('distribution', {}),
                    # NO incluir structure_types (es muy grande)
                }
            elif key == 'ptm':
                clean_dataset[key] = {
                    'distribution': value.get('distribution', {}),
                    'rmsd_stats': value.get('rmsd_stats', {}),
                    # NO incluir arrays grandes
                }
            elif key == 'centrosymmetry':
                clean_dataset[key] = {
                    'mean': float(value.get('mean', 0)),
                    'std': float(value.get('std', 0)),
                    'min': float(value.get('min', 0)),
                    'max': float(value.get('max', 0)),
                    'median': float(value.get('median', 0)),
                    'defect_threshold': float(value.get('defect_threshold', 0)),
                    'num_defects': int(value.get('num_defects', 0)),
                    'defect_fraction': float(value.get('defect_fraction', 0))
                    # NO incluir csp_values (es muy grande)
                }
            elif key == 'voronoi':
                clean_dataset[key] = {
                    'num_particles': int(value.get('num_particles', 0)),
                    'volume_stats': value.get('volume_stats', {}),
                    # NO incluir arrays grandes
                }
            elif key == 'dxa':
                clean_dataset[key] = convert_to_serializable(value)
            elif key == 'graph':
                clean_dataset[key] = convert_to_serializable(value)
            else:
                clean_dataset[key] = convert_to_serializable(value)
        
        with open(output_file, 'w') as f:
            json.dump(clean_dataset, f, indent=2)
        
        print(f"\n✓ Dataset exportado a: {output_file}")
        
        # Mostrar estadísticas del archivo
        import os
        file_size = os.path.getsize(output_file) / (1024 * 1024)  # MB
        print(f"  Tamaño del archivo: {file_size:.2f} MB")
    
    def export_graph_to_gml(self, output_file):
        """
        Exportar grafo a formato GML (Graph Modeling Language)
        Compatible con NetworkX, Gephi, etc.
        """
        with open(output_file, 'w') as f:
            f.write("graph [\n")
            f.write("  directed 0\n")
            
            # Escribir nodos
            for node in self.graph_data['nodes']:
                f.write("  node [\n")
                f.write(f"    id {node['id']}\n")
                f.write(f"    type {node['type']}\n")
                
                # Agregar features si existen
                for key, value in node.items():
                    if key not in ['id', 'position', 'type']:
                        if isinstance(value, (int, float)):
                            f.write(f"    {key} {value}\n")
                
                f.write("  ]\n")
            
            # Escribir aristas
            for edge in self.graph_data['edges']:
                f.write("  edge [\n")
                f.write(f"    source {edge['source']}\n")
                f.write(f"    target {edge['target']}\n")
                f.write(f"    distance {edge['distance']}\n")
                f.write("  ]\n")
            
            f.write("]\n")
        
        print(f"✓ Grafo exportado a GML: {output_file}")
    
    def export_graph_to_edgelist(self, output_file):
        """
        Exportar grafo a formato edgelist simple
        """
        with open(output_file, 'w') as f:
            f.write("# source target distance\n")
            for edge in self.graph_data['edges']:
                f.write(f"{edge['source']} {edge['target']} {edge['distance']:.6f}\n")
        
        print(f"✓ Grafo exportado a edgelist: {output_file}")
    
    def calculate_bond_lengths(self, cutoff=3.5):
        """Calcular distribución de longitudes de enlace"""
        bond_pipeline = import_file(self.filename)
        bond_pipeline.modifiers.append(CreateBondsModifier(cutoff=cutoff))
        
        data = bond_pipeline.compute()
        
        if data.particles.bonds.count > 0:
            bond_topology = data.particles.bonds.topology
            positions = data.particles.positions
            
            # Calcular longitudes de enlace
            bond_vectors = positions[bond_topology[:, 1]] - positions[bond_topology[:, 0]]
            
            # Aplicar condiciones periódicas si es necesario
            if np.any(data.cell.pbc):
                bond_vectors = data.cell.delta_vector(
                    positions[bond_topology[:, 0]], 
                    positions[bond_topology[:, 1]]
                )
            
            bond_lengths = np.linalg.norm(bond_vectors, axis=1)
            
            stats = {
                'num_bonds': len(bond_lengths),
                'mean_bond_length': np.mean(bond_lengths),
                'std_bond_length': np.std(bond_lengths),
                'min_bond_length': np.min(bond_lengths),
                'max_bond_length': np.max(bond_lengths),
            }
            
            return stats, bond_lengths
        else:
            return {'num_bonds': 0}, np.array([])


def main():
    parser = argparse.ArgumentParser(
        description='Generar dataset de grafos atómicos usando múltiples algoritmos (CNA, PTM, CSP, DXA, Voronoi)'
    )
    parser.add_argument('input_file', help='Archivo LAMMPS (.data o .dump)')
    parser.add_argument('--edge-threshold', type=float, default=0.0,
                        help='Threshold para aristas de Voronoi (default: 0.0)')
    parser.add_argument('--csp-neighbors', type=int, default=12,
                        help='Número de vecinos para CSP (default: 12)')
    parser.add_argument('--output-json', type=str, default='dataset.json',
                        help='Archivo JSON de salida (default: dataset.json)')
    parser.add_argument('--output-gml', type=str,
                        help='Exportar grafo a formato GML')
    parser.add_argument('--output-edgelist', type=str,
                        help='Exportar grafo a formato edgelist')
    
    args = parser.parse_args()
    
    analyzer = LAMMPSAnalyzer(args.input_file)
    
    dataset = analyzer.generate_complete_dataset(
        edge_threshold=args.edge_threshold,
        csp_neighbors=args.csp_neighbors
    )
    
    # Exportar a JSON
    analyzer.export_dataset_to_json(dataset, args.output_json)
    
    # Exportar grafo si se solicita
    if args.output_gml:
        analyzer.export_graph_to_gml(args.output_gml)
    
    if args.output_edgelist:
        analyzer.export_graph_to_edgelist(args.output_edgelist)
    
    # Resumen
    print("\n" + "="*70)
    print("RESUMEN DEL DATASET GENERADO")
    print("="*70)
    print(f"\nNodos (átomos): {len(dataset['graph']['nodes'])}")
    print(f"Aristas (Voronoi): {len(dataset['graph']['edges'])}")
    print(f"\nAlgoritmos aplicados:")
    print(f"  • CNA: {dataset['cna']['distribution']}")
    print(f"  • PTM: {dataset['ptm']['distribution']}")
    print(f"  • CSP: {dataset['centrosymmetry']['num_defects']} defectos detectados")
    print(f"  • DXA: {'Aplicado' if dataset['dxa']['applied'] else 'No aplicable'}")
    print(f"  • Voronoi: Volúmenes atómicos calculados")
    print(f"\nArchivos generados:")
    print(f"  • {args.output_json}")
    if args.output_gml:
        print(f"  • {args.output_gml}")
    if args.output_edgelist:
        print(f"  • {args.output_edgelist}")
    print()


if __name__ == "__main__":
    main()