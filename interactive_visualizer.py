#!/usr/bin/env python3
import json
import numpy as np
import argparse
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import networkx as nx


class InteractiveGraphVisualizer:
    
    def __init__(self, json_file):
        self.json_file = json_file
        self.dataset = None
        self.graph = None
        self.load_dataset()
    
    def load_dataset(self):
        """Cargar dataset desde JSON"""
        with open(self.json_file, 'r') as f:
            self.dataset = json.load(f)
        
        print(f"✓ Dataset cargado: {self.json_file}")
        print(f"  • Nodos: {len(self.dataset['graph']['nodes'])}")
        print(f"  • Aristas: {len(self.dataset['graph']['edges'])}")
    
    def create_interactive_3d_plot(self, output_file='grafo_interactivo.html', sample_size=50000):
        
        print(f"\n[Generando visualización 3D interactiva]")
        
        nodes = self.dataset['graph']['nodes']
        edges = self.dataset['graph']['edges']
        
        # Muestrear si hay demasiados nodos
        if len(nodes) > sample_size:
            print(f"  • Muestreando {sample_size} de {len(nodes)} nodos para visualización")
            # Seleccionar nodos aleatoriamente
            sample_indices = set(np.random.choice(len(nodes), sample_size, replace=False))
            sampled_nodes = [nodes[i] for i in sample_indices]
            
            # Filtrar aristas que conectan nodos muestreados
            node_id_set = {node['id'] for node in sampled_nodes}
            sampled_edges = [
                edge for edge in edges 
                if edge['source'] in node_id_set and edge['target'] in node_id_set
            ]
        else:
            sampled_nodes = nodes
            sampled_edges = edges
        
        print(f"  • Visualizando {len(sampled_nodes)} nodos y {len(sampled_edges)} aristas")
        
        # Extraer posiciones
        node_positions = {node['id']: node['position'] for node in sampled_nodes}
        
        # Preparar datos de aristas para plotly
        edge_x = []
        edge_y = []
        edge_z = []
        
        for edge in sampled_edges:
            src_pos = node_positions[edge['source']]
            tgt_pos = node_positions[edge['target']]
            
            edge_x.extend([src_pos[0], tgt_pos[0], None])
            edge_y.extend([src_pos[1], tgt_pos[1], None])
            edge_z.extend([src_pos[2], tgt_pos[2], None])
        
        # Preparar datos de nodos
        node_x = [node['position'][0] for node in sampled_nodes]
        node_y = [node['position'][1] for node in sampled_nodes]
        node_z = [node['position'][2] for node in sampled_nodes]
        
        # Colores por estructura CNA
        node_colors = []
        node_text = []
        cna_color_map = {0: 'gray', 1: 'blue', 2: 'green', 3: 'red', 4: 'purple'}
        cna_name_map = {0: 'Other', 1: 'FCC', 2: 'HCP', 3: 'BCC', 4: 'ICO'}
        
        for node in sampled_nodes:
            cna = node.get('cna_structure', 0)
            node_colors.append(cna_color_map.get(cna, 'gray'))
            
            # Texto hover
            hover_text = f"ID: {node['id']}<br>"
            hover_text += f"CNA: {cna_name_map.get(cna, 'Unknown')}<br>"
            hover_text += f"PTM: {node.get('ptm_structure', 'N/A')}<br>"
            hover_text += f"CSP: {node.get('centrosymmetry', 0):.4f}<br>"
            hover_text += f"Voronoi Vol: {node.get('voronoi_volume', 0):.2f}"
            node_text.append(hover_text)
        
        # Crear figura
        fig = go.Figure()
        
        # Agregar aristas
        fig.add_trace(go.Scatter3d(
            x=edge_x, y=edge_y, z=edge_z,
            mode='lines',
            line=dict(color='lightgray', width=0.5),
            hoverinfo='none',
            name='Enlaces'
        ))
        
        # Agregar nodos
        fig.add_trace(go.Scatter3d(
            x=node_x, y=node_y, z=node_z,
            mode='markers',
            marker=dict(
                size=3,
                color=node_colors,
                line=dict(color='white', width=0.1)
            ),
            text=node_text,
            hoverinfo='text',
            name='Átomos'
        ))
        
        # Layout
        fig.update_layout(
            title=dict(
                text=f'Grafo Atómico 3D Interactivo<br><sub>{len(sampled_nodes)} nodos, {len(sampled_edges)} aristas</sub>',
                x=0.5,
                xanchor='center'
            ),
            scene=dict(
                xaxis_title='X (Å)',
                yaxis_title='Y (Å)',
                zaxis_title='Z (Å)',
                aspectmode='data'
            ),
            showlegend=True,
            hovermode='closest',
            height=800
        )
        
        # Guardar
        fig.write_html(output_file)
        print(f"  ✓ Visualización interactiva guardada: {output_file}")
        print(f"     Abre este archivo en tu navegador para explorar el grafo")
    
    def create_feature_distributions_plot(self, output_file='distribucion_features.html'):
        """Crear gráficos interactivos de distribución de features"""
        print(f"\n[Generando gráficos de distribución de features]")
        
        nodes = self.dataset['graph']['nodes']
        
        # Extraer features
        cna_structures = [node.get('cna_structure', 0) for node in nodes]
        csp_values = [node.get('centrosymmetry', 0) for node in nodes]
        voronoi_vols = [node.get('voronoi_volume', 0) for node in nodes if node.get('voronoi_volume', 0) > 0]
        voronoi_coords = [node.get('voronoi_coordination', 0) for node in nodes if node.get('voronoi_coordination', 0) > 0]
        
        # Crear subplots
        fig = make_subplots(
            rows=2, cols=2,
            subplot_titles=(
                'Distribución de Estructuras CNA',
                'Distribución de Centro-Symmetry',
                'Distribución de Volúmenes de Voronoi',
                'Distribución de Coordinación de Voronoi'
            ),
            specs=[[{'type': 'bar'}, {'type': 'histogram'}],
                   [{'type': 'histogram'}, {'type': 'histogram'}]]
        )
        
        # 1. CNA structures
        cna_names = {0: 'Other', 1: 'FCC', 2: 'HCP', 3: 'BCC', 4: 'ICO'}
        from collections import Counter
        cna_counts = Counter(cna_structures)
        
        fig.add_trace(
            go.Bar(
                x=[cna_names.get(k, f'Type{k}') for k in sorted(cna_counts.keys())],
                y=[cna_counts[k] for k in sorted(cna_counts.keys())],
                marker_color=['gray', 'blue', 'green', 'red', 'purple'][:len(cna_counts)],
                name='CNA'
            ),
            row=1, col=1
        )
        
        # 2. CSP
        fig.add_trace(
            go.Histogram(
                x=csp_values,
                nbinsx=50,
                marker_color='coral',
                name='CSP'
            ),
            row=1, col=2
        )
        
        # 3. Voronoi volumes
        fig.add_trace(
            go.Histogram(
                x=voronoi_vols,
                nbinsx=50,
                marker_color='mediumseagreen',
                name='Voronoi Vol'
            ),
            row=2, col=1
        )
        
        # 4. Voronoi coordination
        fig.add_trace(
            go.Histogram(
                x=voronoi_coords,
                nbinsx=20,
                marker_color='steelblue',
                name='Voronoi Coord'
            ),
            row=2, col=2
        )
        
        # Update layout
        fig.update_xaxes(title_text="Estructura", row=1, col=1)
        fig.update_xaxes(title_text="CSP", row=1, col=2)
        fig.update_xaxes(title_text="Volumen (Ų)", row=2, col=1)
        fig.update_xaxes(title_text="Coordinación", row=2, col=2)
        
        fig.update_yaxes(title_text="Conteo", row=1, col=1)
        fig.update_yaxes(title_text="Frecuencia", row=1, col=2)
        fig.update_yaxes(title_text="Frecuencia", row=2, col=1)
        fig.update_yaxes(title_text="Frecuencia", row=2, col=2)
        
        fig.update_layout(
            title_text="Distribución de Features del Grafo",
            showlegend=False,
            height=700
        )
        
        fig.write_html(output_file)
        print(f"  ✓ Gráficos de distribución guardados: {output_file}")
    
    def export_for_ovito(self, output_file='estructura_con_features.dump'):
        """
        Exportar a formato LAMMPS dump que OVITO puede leer
        Incluye todas las features como propiedades custom
        """
        print(f"\n[Exportando para OVITO]")
        
        nodes = self.dataset['graph']['nodes']
        num_atoms = len(nodes)
        
        # Obtener bounding box
        positions = np.array([node['position'] for node in nodes])
        xmin, xmax = positions[:, 0].min(), positions[:, 0].max()
        ymin, ymax = positions[:, 1].min(), positions[:, 1].max()
        zmin, zmax = positions[:, 2].min(), positions[:, 2].max()
        
        with open(output_file, 'w') as f:
            # Header
            f.write("ITEM: TIMESTEP\n")
            f.write("0\n")
            f.write("ITEM: NUMBER OF ATOMS\n")
            f.write(f"{num_atoms}\n")
            f.write("ITEM: BOX BOUNDS pp pp pp\n")
            f.write(f"{xmin} {xmax}\n")
            f.write(f"{ymin} {ymax}\n")
            f.write(f"{zmin} {zmax}\n")
            
            # Columnas: id type x y z cna ptm csp voronoi_vol voronoi_coord
            f.write("ITEM: ATOMS id type x y z cna_structure ptm_structure centrosymmetry voronoi_volume voronoi_coordination\n")
            
            # Datos
            for node in nodes:
                node_id = node['id'] + 1  # LAMMPS usa índices desde 1
                atom_type = node.get('type', 1)
                x, y, z = node['position']
                cna = node.get('cna_structure', 0)
                ptm = node.get('ptm_structure', 0)
                csp = node.get('centrosymmetry', 0.0)
                vol = node.get('voronoi_volume', 0.0)
                coord = node.get('voronoi_coordination', 0)
                
                f.write(f"{node_id} {atom_type} {x:.6f} {y:.6f} {z:.6f} {cna} {ptm} {csp:.6f} {vol:.6f} {coord}\n")
        
        print(f"  ✓ Archivo para OVITO guardado: {output_file}")
        print(f"     Puedes abrir este archivo en OVITO y visualizar las features como propiedades")
    
    def export_for_multisom(self, output_file='features_multisom.txt'):
        """
        Exportar features en formato para MultiSOM
        Cada fila es un átomo, cada columna es una feature
        """
        print(f"\n[Exportando para MultiSOM]")
        
        nodes = self.dataset['graph']['nodes']
        
        # Definir features a exportar
        features_names = [
            'cna_structure',
            'ptm_structure', 
            'centrosymmetry',
            'voronoi_volume',
            'voronoi_coordination'
        ]
        
        with open(output_file, 'w') as f:
            # Header
            f.write("# Features para MultiSOM\n")
            f.write(f"# {len(nodes)} átomos\n")
            f.write(f"# Columnas: atom_id {' '.join(features_names)}\n")
            
            # Datos
            for node in nodes:
                atom_id = node['id']
                features = [
                    node.get('cna_structure', 0),
                    node.get('ptm_structure', 0),
                    node.get('centrosymmetry', 0.0),
                    node.get('voronoi_volume', 0.0),
                    node.get('voronoi_coordination', 0)
                ]
                
                f.write(f"{atom_id} " + " ".join(map(str, features)) + "\n")
        
        print(f"  ✓ Features para MultiSOM guardadas: {output_file}")
        print(f"     {len(nodes)} átomos x {len(features_names)} features")
    
    def export_adjacency_list(self, output_file='adjacency_list.txt'):
        """Exportar lista de adyacencia del grafo"""
        print(f"\n[Exportando lista de adyacencia]")
        
        # Construir diccionario de adyacencia
        adjacency = {}
        for edge in self.dataset['graph']['edges']:
            src = edge['source']
            tgt = edge['target']
            
            if src not in adjacency:
                adjacency[src] = []
            if tgt not in adjacency:
                adjacency[tgt] = []
            
            adjacency[src].append(tgt)
            adjacency[tgt].append(src)
        
        with open(output_file, 'w') as f:
            f.write("# Lista de adyacencia del grafo\n")
            f.write("# Formato: node_id: neighbor1 neighbor2 ...\n")
            
            for node_id in sorted(adjacency.keys()):
                neighbors = sorted(adjacency[node_id])
                f.write(f"{node_id}: {' '.join(map(str, neighbors))}\n")
        
        print(f"  ✓ Lista de adyacencia guardada: {output_file}")


def main():
    parser = argparse.ArgumentParser(
        description='Visualización interactiva y exportación para OVITO/MultiSOM'
    )
    parser.add_argument('json_file', help='Archivo JSON del dataset')
    parser.add_argument('--sample-size', type=int, default=50000,
                        help='Número máximo de nodos para visualización 3D (default: 50000)')
    parser.add_argument('--skip-interactive', action='store_true',
                        help='Omitir generación de visualización interactiva')
    
    args = parser.parse_args()
    
    # Crear visualizador
    viz = InteractiveGraphVisualizer(args.json_file)
    
    print("\n" + "="*70)
    print("GENERANDO VISUALIZACIONES Y EXPORTACIONES")
    print("="*70)
    
    # Visualización interactiva 3D
    if not args.skip_interactive:
        viz.create_interactive_3d_plot(sample_size=args.sample_size)
        viz.create_feature_distributions_plot()
    
    # Exportaciones
    viz.export_for_ovito()
    viz.export_for_multisom()
    viz.export_adjacency_list()
    
    print("\n" + "="*70)
    print("PROCESO COMPLETADO")
    print("="*70)
    print("\nArchivos generados:")
    print("  • grafo_interactivo.html - Visualización 3D interactiva (abre en navegador)")
    print("  • distribucion_features.html - Distribuciones de features (abre en navegador)")
    print("  • estructura_con_features.dump - Para abrir en OVITO")
    print("  • features_multisom.txt - Features para MultiSOM")
    print("  • adjacency_list.txt - Lista de adyacencia del grafo")
    print()


if __name__ == "__main__":
    main()
