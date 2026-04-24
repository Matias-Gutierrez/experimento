#!/usr/bin/env python3
"""
Script para cargar, visualizar y analizar los grafos generados desde el dataset
"""

import json
import numpy as np
import matplotlib.pyplot as plt
import networkx as nx
from collections import Counter
import argparse


class GraphDatasetAnalyzer:
    """Analizar grafos generados desde dataset de estructuras atómicas"""
    
    def __init__(self, json_file):
        self.json_file = json_file
        self.dataset = None
        self.graph = None
        self.load_dataset()
        self.build_networkx_graph()
    
    def load_dataset(self):
        """Cargar dataset desde JSON"""
        with open(self.json_file, 'r') as f:
            self.dataset = json.load(f)
        
        print(f"✓ Dataset cargado: {self.json_file}")
        print(f"  • Nodos: {len(self.dataset['graph']['nodes'])}")
        print(f"  • Aristas: {len(self.dataset['graph']['edges'])}")
    
    def build_networkx_graph(self):
        """Construir grafo de NetworkX desde el dataset"""
        self.graph = nx.Graph()
        
        # Agregar nodos con atributos
        for node in self.dataset['graph']['nodes']:
            node_attrs = {k: v for k, v in node.items() if k != 'id'}
            self.graph.add_node(node['id'], **node_attrs)
        
        # Agregar aristas con atributos
        for edge in self.dataset['graph']['edges']:
            self.graph.add_edge(
                edge['source'], 
                edge['target'],
                distance=edge['distance']
            )
        
        print(f"✓ Grafo NetworkX construido")
    
    def plot_degree_distribution(self, output_file='degree_distribution.png'):
        """Graficar distribución de grados"""
        degrees = [self.graph.degree(n) for n in self.graph.nodes()]
        
        plt.figure(figsize=(12, 5))
        
        # Histograma
        plt.subplot(1, 2, 1)
        plt.hist(degrees, bins=range(min(degrees), max(degrees) + 2), 
                 edgecolor='black', alpha=0.7, color='steelblue')
        plt.xlabel('Grado (Número de vecinos Voronoi)', fontsize=12)
        plt.ylabel('Frecuencia', fontsize=12)
        plt.title('Distribución de Grados', fontsize=14, fontweight='bold')
        plt.grid(True, alpha=0.3)
        
        # Box plot
        plt.subplot(1, 2, 2)
        plt.boxplot(degrees, vert=True)
        plt.ylabel('Grado', fontsize=12)
        plt.title('Estadísticas de Grado', fontsize=14, fontweight='bold')
        plt.grid(True, alpha=0.3, axis='y')
        
        plt.tight_layout()
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"✓ Gráfico guardado: {output_file}")
        plt.close()
    
    def plot_structure_distribution(self, output_file='structure_distribution.png'):
        """Graficar distribución de estructuras (CNA y PTM)"""
        fig, axes = plt.subplots(1, 2, figsize=(14, 5))
        
        # CNA
        if 'cna' in self.dataset and 'distribution' in self.dataset['cna']:
            cna_dist = self.dataset['cna']['distribution']
            labels = list(cna_dist.keys())
            values = list(cna_dist.values())
            colors = plt.cm.Set3(range(len(labels)))
            
            axes[0].pie(values, labels=labels, autopct='%1.1f%%', colors=colors, startangle=90)
            axes[0].set_title('CNA - Common Neighbor Analysis', fontsize=14, fontweight='bold')
        
        # PTM
        if 'ptm' in self.dataset and 'distribution' in self.dataset['ptm']:
            ptm_dist = self.dataset['ptm']['distribution']
            labels = list(ptm_dist.keys())
            values = list(ptm_dist.values())
            colors = plt.cm.Set2(range(len(labels)))
            
            axes[1].pie(values, labels=labels, autopct='%1.1f%%', colors=colors, startangle=90)
            axes[1].set_title('PTM - Polyhedral Template Matching', fontsize=14, fontweight='bold')
        
        plt.tight_layout()
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"✓ Gráfico guardado: {output_file}")
        plt.close()
    
    def plot_centrosymmetry_distribution(self, output_file='centrosymmetry_dist.png'):
        """Graficar distribución de parámetro de centrosimetría"""
        if 'centrosymmetry' not in self.dataset:
            print("⚠ No hay datos de centrosimetría")
            return
        
        csp_stats = self.dataset['centrosymmetry']
        
        # Obtener valores CSP de los nodos
        csp_values = [
            node.get('centrosymmetry', 0) 
            for node in self.dataset['graph']['nodes']
        ]
        
        threshold = csp_stats.get('defect_threshold', np.mean(csp_values) + 2*np.std(csp_values))
        
        plt.figure(figsize=(12, 5))
        
        # Histograma
        plt.subplot(1, 2, 1)
        plt.hist(csp_values, bins=50, edgecolor='black', alpha=0.7, color='coral')
        plt.axvline(threshold, color='red', linestyle='--', linewidth=2, 
                   label=f'Umbral de defecto ({threshold:.2f})')
        plt.xlabel('Parámetro de Centrosimetría', fontsize=12)
        plt.ylabel('Frecuencia', fontsize=12)
        plt.title('Distribución de CSP', fontsize=14, fontweight='bold')
        plt.legend()
        plt.grid(True, alpha=0.3)
        
        # Log scale
        plt.subplot(1, 2, 2)
        plt.hist(csp_values, bins=50, edgecolor='black', alpha=0.7, color='coral')
        plt.axvline(threshold, color='red', linestyle='--', linewidth=2, 
                   label=f'Umbral de defecto')
        plt.xlabel('Parámetro de Centrosimetría', fontsize=12)
        plt.ylabel('Frecuencia (log)', fontsize=12)
        plt.yscale('log')
        plt.title('Distribución de CSP (escala log)', fontsize=14, fontweight='bold')
        plt.legend()
        plt.grid(True, alpha=0.3)
        
        plt.tight_layout()
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"✓ Gráfico guardado: {output_file}")
        plt.close()
    
    def plot_voronoi_volumes(self, output_file='voronoi_volumes.png'):
        """Graficar distribución de volúmenes de Voronoi"""
        volumes = [
            node.get('voronoi_volume', 0) 
            for node in self.dataset['graph']['nodes']
        ]
        
        if not any(volumes):
            print("⚠ No hay datos de volúmenes de Voronoi")
            return
        
        plt.figure(figsize=(10, 6))
        plt.hist(volumes, bins=50, edgecolor='black', alpha=0.7, color='mediumseagreen')
        plt.xlabel('Volumen Atómico de Voronoi (Ų)', fontsize=12)
        plt.ylabel('Frecuencia', fontsize=12)
        plt.title('Distribución de Volúmenes de Voronoi', fontsize=14, fontweight='bold')
        plt.axvline(np.mean(volumes), color='red', linestyle='--', linewidth=2, 
                   label=f'Media: {np.mean(volumes):.2f} Ų')
        plt.legend()
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"✓ Gráfico guardado: {output_file}")
        plt.close()
    
    def plot_edge_length_distribution(self, output_file='edge_lengths.png'):
        """Graficar distribución de longitudes de aristas"""
        edge_lengths = [edge['distance'] for edge in self.dataset['graph']['edges']]
        
        plt.figure(figsize=(10, 6))
        plt.hist(edge_lengths, bins=50, edgecolor='black', alpha=0.7, color='mediumpurple')
        plt.xlabel('Longitud de Arista (Å)', fontsize=12)
        plt.ylabel('Frecuencia', fontsize=12)
        plt.title('Distribución de Longitudes de Aristas (Vecinos Voronoi)', fontsize=14, fontweight='bold')
        plt.axvline(np.mean(edge_lengths), color='red', linestyle='--', linewidth=2, 
                   label=f'Media: {np.mean(edge_lengths):.3f} Å')
        plt.legend()
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"✓ Gráfico guardado: {output_file}")
        plt.close()
    
    def analyze_graph_properties(self):
        """Analizar propiedades del grafo"""
        print("\n" + "="*70)
        print("PROPIEDADES DEL GRAFO")
        print("="*70)
        
        # Propiedades básicas
        num_nodes = self.graph.number_of_nodes()
        num_edges = self.graph.number_of_edges()
        
        print(f"\n• Número de nodos: {num_nodes}")
        print(f"• Número de aristas: {num_edges}")
        print(f"• Densidad del grafo: {nx.density(self.graph):.6f}")
        
        # Grado
        degrees = [self.graph.degree(n) for n in self.graph.nodes()]
        print(f"\n• Grado promedio: {np.mean(degrees):.3f}")
        print(f"• Grado mínimo: {np.min(degrees)}")
        print(f"• Grado máximo: {np.max(degrees)}")
        print(f"• Desviación estándar: {np.std(degrees):.3f}")
        
        # Conectividad
        is_connected = nx.is_connected(self.graph)
        print(f"\n• Grafo conectado: {'Sí' if is_connected else 'No'}")
        
        if not is_connected:
            num_comp = nx.number_connected_components(self.graph)
            print(f"• Número de componentes: {num_comp}")
            largest_cc = max(nx.connected_components(self.graph), key=len)
            print(f"• Tamaño de componente más grande: {len(largest_cc)}")
        
        # Solo calcular propiedades avanzadas si el grafo es pequeño
        if is_connected and num_nodes < 50000:
            print(f"• Diámetro: {nx.diameter(self.graph)}")
            print(f"• Radio: {nx.radius(self.graph)}")
            avg_path = nx.average_shortest_path_length(self.graph)
            print(f"• Longitud promedio de camino: {avg_path:.3f}")
        elif is_connected:
            print(f"• Diámetro: [Omitido - grafo muy grande]")
            print(f"• Radio: [Omitido - grafo muy grande]")
            print(f"• Longitud promedio de camino: [Omitido - grafo muy grande]")
        
        # Clustering (muestreo para grafos grandes)
        try:
            if num_nodes < 100000:
                avg_clustering = nx.average_clustering(self.graph)
                print(f"\n• Coeficiente de clustering promedio: {avg_clustering:.6f}")
            else:
                # Muestrear nodos para clustering
                sample_size = min(10000, num_nodes)
                sample_nodes = np.random.choice(list(self.graph.nodes()), sample_size, replace=False)
                clustering_sample = nx.clustering(self.graph, sample_nodes)
                avg_clustering = np.mean(list(clustering_sample.values()))
                print(f"\n• Coeficiente de clustering promedio (muestra): {avg_clustering:.6f}")
        except:
            print(f"\n• Coeficiente de clustering: [No calculado]")
        
        # Centralidad (solo para grafos pequeños)
        if num_nodes < 10000:
            betweenness = nx.betweenness_centrality(self.graph)
            top_nodes = sorted(betweenness.items(), key=lambda x: x[1], reverse=True)[:5]
            print(f"\n• Top 5 nodos por betweenness centrality:")
            for node, value in top_nodes:
                print(f"    Nodo {node}: {value:.6f}")
        else:
            print(f"\n• Betweenness centrality: [Omitido - grafo muy grande, tomaría horas]")
    
    def analyze_node_features(self):
        """Analizar features de los nodos"""
        print("\n" + "="*70)
        print("ANÁLISIS DE FEATURES DE NODOS")
        print("="*70)
        
        # CNA structures
        if any('cna_structure' in node for node in self.dataset['graph']['nodes']):
            cna_structures = [node.get('cna_structure', -1) for node in self.dataset['graph']['nodes']]
            cna_counter = Counter(cna_structures)
            structure_names = {0: 'Other', 1: 'FCC', 2: 'HCP', 3: 'BCC', 4: 'ICO', -1: 'N/A'}
            
            print("\n• Distribución CNA:")
            for struct_type, count in sorted(cna_counter.items()):
                name = structure_names.get(struct_type, f'Type{struct_type}')
                percentage = (count / len(cna_structures)) * 100
                print(f"    {name}: {count} ({percentage:.2f}%)")
        
        # PTM structures
        if any('ptm_structure' in node for node in self.dataset['graph']['nodes']):
            ptm_structures = [node.get('ptm_structure', -1) for node in self.dataset['graph']['nodes']]
            ptm_counter = Counter(ptm_structures)
            
            print("\n• Distribución PTM:")
            for struct_type, count in sorted(ptm_counter.items()):
                percentage = (count / len(ptm_structures)) * 100
                print(f"    Type {struct_type}: {count} ({percentage:.2f}%)")
        
        # Voronoi coordination
        if any('voronoi_coordination' in node for node in self.dataset['graph']['nodes']):
            voronoi_coords = [node.get('voronoi_coordination', 0) for node in self.dataset['graph']['nodes']]
            print(f"\n• Coordinación Voronoi:")
            print(f"    Promedio: {np.mean(voronoi_coords):.3f}")
            print(f"    Mínimo: {np.min(voronoi_coords)}")
            print(f"    Máximo: {np.max(voronoi_coords)}")
    
    def generate_complete_report(self, output_prefix='analysis'):
        """Generar reporte completo con todas las visualizaciones"""
        print("\n" + "="*70)
        print("GENERANDO REPORTE COMPLETO")
        print("="*70)
        
        # Análisis de propiedades
        self.analyze_graph_properties()
        self.analyze_node_features()
        
        # Generar gráficos
        print("\n[Generando visualizaciones...]")
        self.plot_degree_distribution(f"{output_prefix}_degree_dist.png")
        self.plot_structure_distribution(f"{output_prefix}_structures.png")
        self.plot_centrosymmetry_distribution(f"{output_prefix}_csp.png")
        self.plot_voronoi_volumes(f"{output_prefix}_voronoi_vol.png")
        self.plot_edge_length_distribution(f"{output_prefix}_edge_lengths.png")
        
        print("\n" + "="*70)
        print("REPORTE COMPLETADO")
        print("="*70)


def main():
    parser = argparse.ArgumentParser(
        description='Analizar grafos desde dataset JSON generado'
    )
    parser.add_argument('json_file', help='Archivo JSON del dataset')
    parser.add_argument('--output-prefix', type=str, default='graph_analysis',
                        help='Prefijo para archivos de salida')
    
    args = parser.parse_args()
    
    # Crear analizador
    analyzer = GraphDatasetAnalyzer(args.json_file)
    
    # Generar reporte completo
    analyzer.generate_complete_report(args.output_prefix)


if __name__ == "__main__":
    main()