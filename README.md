# Generación de Grafos de Estructuras Atómicas con OVITO

Sistema completo para generar datasets de grafos atómicos usando **análisis de Voronoi** y múltiples algoritmos de caracterización estructural (CNA, PTM, CSP, DXA).

## 🎯 Características Principales

### **Generación de Grafos basada en Voronoi**
- **Las aristas del grafo se generan automáticamente** usando poliedros de Voronoi (vecindad natural)
- No usa cutoff arbitrario: los vecinos se determinan geométricamente
- Cada nodo del grafo contiene múltiples features de caracterización estructural

### **Algoritmos Implementados**

1. **CNA** (Common Neighbor Analysis) - Identifica FCC, HCP, BCC, ICO
2. **PTM** (Polyhedral Template Matching) - Más preciso que CNA, identifica más estructuras
3. **CSP** (Centro-Symmetry Parameter) - Detecta defectos cristalinos
4. **DXA** (Dislocation Extraction Algorithm) - Analiza dislocaciones
5. **Voronoi Analysis** - **Genera las aristas del grafo** + volúmenes atómicos

## Requisitos

```bash
pip install ovito numpy matplotlib networkx
```

## Scripts Disponibles

### 1. `lammps_to_ovito.py` - Generador de Dataset
**Genera el grafo y dataset completo con todos los algoritmos**

**Uso:**
```bash
python lammps_to_ovito.py estructura.dump --output-json dataset.json
```

**Opciones:**
```bash
python lammps_to_ovito.py estructura.data \
    --edge-threshold 0.0 \
    --csp-neighbors 12 \
    --output-json dataset.json \
    --output-gml graph.gml \
    --output-edgelist graph.edgelist
```

**Parámetros:**
- `--edge-threshold`: Threshold para filtrar aristas de Voronoi (default: 0.0)
- `--csp-neighbors`: Número de vecinos para CSP (default: 12)
- `--output-json`: Archivo JSON con dataset completo
- `--output-gml`: Exportar grafo a formato GML (NetworkX, Gephi)
- `--output-edgelist`: Exportar lista de aristas

**El dataset JSON contiene:**
```json
{
  "metadata": {...},
  "basic_info": {...},
  "cna": {"distribution": {...}, "structure_types": [...]},
  "ptm": {"distribution": {...}, "structure_types": [...]},
  "centrosymmetry": {"mean": ..., "defects": ...},
  "dxa": {"dislocation_length": ...},
  "voronoi": {"atomic_volumes": [...], "voronoi_coordination": [...]},
  "graph": {
    "nodes": [
      {
        "id": 0,
        "position": [x, y, z],
        "type": 1,
        "cna_structure": 1,
        "ptm_structure": 1,
        "centrosymmetry": 0.05,
        "voronoi_volume": 16.8,
        "voronoi_coordination": 12
      },
      ...
    ],
    "edges": [
      {
        "source": 0,
        "target": 1,
        "distance": 2.86,
        "vector": [...]
      },
      ...
    ]
  }
}
```

### 2. `graph_analyzer.py` - Análisis y Visualización
**Analiza el grafo generado y crea visualizaciones**

**Uso:**
```bash
python graph_analyzer.py dataset.json --output-prefix analysis
```

**Genera:**
- `analysis_degree_dist.png` - Distribución de grados del grafo
- `analysis_structures.png` - Distribución de estructuras CNA/PTM
- `analysis_csp.png` - Distribución de centrosimetría
- `analysis_voronoi_vol.png` - Volúmenes de Voronoi
- `analysis_edge_lengths.png` - Longitudes de aristas (vecinos Voronoi)

### 3. `example_fcc_analysis.py` - Ejemplo Completo
Genera una estructura FCC sintética y ejecuta todo el pipeline.

**Uso:**
```bash
python example_fcc_analysis.py
```

## 📊 Cómo se Genera el Grafo

### **Método Basado en Voronoi (Correcto)**

El grafo se genera usando **poliedros de Voronoi**:

1. **Nodos**: Cada átomo es un nodo
2. **Aristas**: Se crean automáticamente entre átomos que comparten una cara en sus poliedros de Voronoi
3. **Ventajas**:
   - No depende de un cutoff arbitrario
   - Captura la vecindad natural de cada átomo
   - Funciona para cualquier estructura (cristalina, amorfa, defectos)

### **Features de los Nodos**

Cada nodo del grafo contiene:
- `position`: Coordenadas [x, y, z]
- `type`: Tipo de átomo
- `cna_structure`: Estructura según CNA (0=Other, 1=FCC, 2=HCP, 3=BCC, 4=ICO)
- `ptm_structure`: Estructura según PTM (más tipos que CNA)
- `centrosymmetry`: Parámetro de centrosimetría (detecta defectos)
- `voronoi_volume`: Volumen atómico de Voronoi
- `voronoi_coordination`: Número de vecinos de Voronoi

### **Features de las Aristas**

Cada arista contiene:
- `source`, `target`: IDs de nodos conectados
- `distance`: Distancia entre átomos
- `vector`: Vector de enlace (considera PBC)

## Ejemplos de Uso

### Ejemplo 1: Generar Dataset Completo
```bash
# Generar dataset con todos los algoritmos
python lammps_to_ovito.py mi_estructura.dump --output-json dataset.json

# El JSON contiene el grafo completo con todas las features
```

### Ejemplo 2: Analizar y Visualizar
```bash
# Primero generar dataset
python lammps_to_ovito.py estructura.data --output-json dataset.json

# Luego analizar y crear gráficos
python graph_analyzer.py dataset.json --output-prefix resultados
```

### Ejemplo 3: Exportar en Diferentes Formatos
```bash
# Exportar grafo a múltiples formatos
python lammps_to_ovito.py estructura.dump \
    --output-json dataset.json \
    --output-gml graph.gml \
    --output-edgelist graph.edgelist

# Ahora puedes cargar el grafo en NetworkX, Gephi, etc.
```

### Ejemplo 4: Pipeline Completo con Ejemplo FCC
```bash
# Ejecutar ejemplo completo (genera FCC sintético y analiza)
python example_fcc_analysis.py

# Genera múltiples archivos con análisis completo
```

### Ejemplo 5: Ajustar Parámetros de Algoritmos
```bash
# Ajustar CSP para detectar defectos más sensibles
python lammps_to_ovito.py estructura.dump \
    --csp-neighbors 8 \
    --output-json dataset.json

# Filtrar aristas de Voronoi muy débiles
python lammps_to_ovito.py estructura.dump \
    --edge-threshold 0.1 \
    --output-json dataset.json
```

## 🔬 Algoritmos en Detalle

### **CNA (Common Neighbor Analysis)**
- Identifica patrones locales de vecinos comunes
- Estructuras: FCC, HCP, BCC, ICO
- Rápido pero menos preciso que PTM
- Útil para identificación básica de estructuras

### **PTM (Polyhedral Template Matching)**
- Más preciso que CNA
- Identifica: FCC, HCP, BCC, ICO, SC, Diamond cúbico/hexagonal, Grafeno
- Calcula RMSD (desviación de la estructura ideal)
- Calcula distancias interatómicas
- **Recomendado para análisis estructural preciso**

### **CSP (Centro-Symmetry Parameter)**
- Detecta defectos cristalinos (dislocaciones, superficies, vacantes)
- Valor bajo = estructura ordenada
- Valor alto = defecto o desorden
- Configurable: número de vecinos (típicamente 12 para FCC/HCP, 8 para BCC)

### **DXA (Dislocation Extraction Algorithm)**
- Identifica y caracteriza dislocaciones
- Extrae líneas de dislocación
- Clasifica tipos de dislocación (edge, screw, mixed)
- Solo funciona para estructuras FCC/BCC/HCP bien definidas

### **Voronoi Analysis** ⭐
- **Genera las aristas del grafo**
- Calcula volúmenes atómicos
- Determina coordinación natural de cada átomo
- No requiere cutoff arbitrario
- Funciona para cualquier estructura

## Uso Programático en Python

### Cargar y Usar el Dataset

```python
import json
import networkx as nx
from lammps_to_ovito import LAMMPSAnalyzer
from graph_analyzer import GraphDatasetAnalyzer

# Generar dataset
analyzer = LAMMPSAnalyzer('estructura.dump')
dataset = analyzer.generate_complete_dataset(
    edge_threshold=0.0,
    csp_neighbors=12
)

# Exportar
analyzer.export_dataset_to_json(dataset, 'dataset.json')

# Cargar y analizar
graph_analyzer = GraphDatasetAnalyzer('dataset.json')
graph_analyzer.analyze_graph_properties()
graph_analyzer.generate_complete_report('analysis')
```

### Acceder a Features de Nodos

```python
import json

with open('dataset.json', 'r') as f:
    dataset = json.load(f)

# Iterar sobre nodos
for node in dataset['graph']['nodes']:
    node_id = node['id']
    position = node['position']
    cna_struct = node.get('cna_structure', -1)  # 1=FCC, 2=HCP, etc.
    ptm_struct = node.get('ptm_structure', -1)
    csp = node.get('centrosymmetry', 0)
    voronoi_vol = node.get('voronoi_volume', 0)
    coordination = node.get('voronoi_coordination', 0)
    
    print(f"Nodo {node_id}: CNA={cna_struct}, CSP={csp:.4f}, Coord={coordination}")
```

### Filtrar Nodos por Estructura

```python
import json

with open('dataset.json', 'r') as f:
    dataset = json.load(f)

# Encontrar todos los átomos FCC (CNA structure type = 1)
fcc_nodes = [
    node for node in dataset['graph']['nodes'] 
    if node.get('cna_structure') == 1
]

print(f"Átomos FCC: {len(fcc_nodes)}")

# Encontrar defectos usando CSP
threshold = dataset['centrosymmetry']['defect_threshold']
defect_nodes = [
    node for node in dataset['graph']['nodes']
    if node.get('centrosymmetry', 0) > threshold
]

print(f"Defectos detectados: {len(defect_nodes)}")
```

### Trabajar con NetworkX

```python
import json
import networkx as nx

with open('dataset.json', 'r') as f:
    dataset = json.load(f)

# Crear grafo NetworkX
G = nx.Graph()

# Agregar nodos con atributos
for node in dataset['graph']['nodes']:
    G.add_node(node['id'], **{k: v for k, v in node.items() if k != 'id'})

# Agregar aristas
for edge in dataset['graph']['edges']:
    G.add_edge(edge['source'], edge['target'], distance=edge['distance'])

# Análisis
print(f"Nodos: {G.number_of_nodes()}")
print(f"Aristas: {G.number_of_edges()}")
print(f"Grado promedio: {sum(dict(G.degree()).values()) / G.number_of_nodes():.2f}")

# Encontrar nodos centrales
betweenness = nx.betweenness_centrality(G)
top_nodes = sorted(betweenness.items(), key=lambda x: x[1], reverse=True)[:10]
print(f"Top 10 nodos centrales: {top_nodes}")
```

### Cargar desde GML (para Gephi, Cytoscape, etc.)

```python
import networkx as nx

# Si exportaste a GML
G = nx.read_gml('graph.gml')

# Ahora puedes usar NetworkX normalmente
print(nx.info(G))

# O exportar a otros formatos
nx.write_graphml(G, 'graph.graphml')  # Para Cytoscape
nx.write_pajek(G, 'graph.net')  # Para Pajek
```

## Formatos de Archivo Soportados

### Archivos de Entrada

**LAMMPS Data Files (.data)**
- Formato estándar de configuración inicial
- Contiene: átomos, tipos, posiciones, celda de simulación

**LAMMPS Dump Files (.dump)**
- Formato de salida de trayectorias
- Múltiples timesteps soportados (usa el último)

### Archivos de Salida

**JSON (.json)**
- Dataset completo con grafo y features
- Formato legible y fácil de parsear
- Ideal para machine learning

**GML (.gml)**
- Graph Modeling Language
- Compatible con NetworkX, Gephi, Cytoscape
- Preserva atributos de nodos y aristas

**Edgelist (.edgelist)**
- Lista simple de aristas
- Formato: `source target distance`
- Ligero y rápido de cargar

## ⚙️ Notas Técnicas Importantes

### **Sobre el Radio de Corte (edge_threshold)**
- **`edge_threshold = 0.0`** (recomendado): Incluye todas las aristas de Voronoi
- Valores > 0: Filtra aristas débiles (caras de Voronoi pequeñas)
- En estructuras perfectas, no necesitas filtrar
- En estructuras con defectos, puedes aumentar el threshold

### **Sobre CSP (Centro-Symmetry Parameter)**
- **FCC/HCP**: Usa `--csp-neighbors 12`
- **BCC**: Usa `--csp-neighbors 8`
- Valores altos de CSP indican defectos
- El threshold automático es: media + 2*desviación estándar

### **Memoria y Performance**
- Sistemas pequeños (<10k átomos): Sin problemas
- Sistemas medianos (10k-100k átomos): ~1-5 minutos
- Sistemas grandes (>100k átomos): Considera procesar por chunks

### **Interpretación de Resultados**

**CNA vs PTM:**
- Usa PTM para análisis preciso
- CNA es más rápido pero menos preciso
- Si difieren, confía en PTM

**Voronoi Coordination:**
- No es lo mismo que coordinación por cutoff
- Es el número real de vecinos geométricos
- Más robusto para estructuras irregulares

**CSP para Defectos:**
- CSP < 1: Estructura muy ordenada
- CSP = 1-5: Algo de desorden
- CSP > 5: Probable defecto

## 🐛 Troubleshooting

**Error: "No module named 'ovito'"**
```bash
pip install --upgrade ovito
```

**Advertencia: "DXA not applicable"**
- Normal para estructuras no-FCC/BCC/HCP
- DXA solo funciona en cristales bien definidos

**Grafo tiene muy pocas aristas**
- Reduce `edge_threshold` a 0.0
- Verifica que la estructura no esté muy dispersa

**CSP detecta muchos "defectos" en estructura perfecta**
- Ajusta `csp_neighbors` según tu estructura
- Verifica que sea realmente perfecta (puede tener térmico noise)

**PTM no detecta la estructura esperada**
- La estructura puede no ser perfecta
- Ajusta el RMSD cutoff (se puede hacer manualmente en el código)

## 🚀 Aplicaciones

Este sistema es útil para:

1. **Machine Learning en Materiales**
   - Graph Neural Networks (GNN)
   - Predicción de propiedades
   - Clasificación de estructuras

2. **Análisis de Simulaciones MD**
   - Tracking de defectos
   - Evolución estructural
   - Transformaciones de fase

3. **Caracterización de Materiales**
   - Identificación de fases
   - Cuantificación de desorden
   - Análisis de interfaces

4. **Visualización y Exploración**
   - Importar a Gephi para visualización interactiva
   - NetworkX para análisis de red avanzado
   - Integración con pipelines de ML

## 📚 Referencias

**OVITO Documentation:**
- https://www.ovito.org/docs/

**Algoritmos:**
- CNA: Honeycutt & Andersen, J. Phys. Chem. 1987
- PTM: Larsen et al., Modelling Simul. Mater. Sci. Eng. 2016
- CSP: Kelchner et al., Phys. Rev. B 1998
- DXA: Stukowski et al., Modelling Simul. Mater. Sci. Eng. 2012
- Voronoi: Rycroft, Chaos 2009

## 📝 Licencia

Este código es de código abierto. Siéntete libre de usarlo y modificarlo.

## 🤝 Contribuciones

Para reportar problemas o sugerir mejoras, crea un issue o pull request.
#   E x p e r i m e n t o  
 