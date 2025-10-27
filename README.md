# Protein Structure Clustering Analysis

This project performs 3D clustering analysis on protein structures using DBSCAN algorithm. It processes protein structures from CIF files and generates interactive visualizations of both raw and clustered atomic coordinates.

## 🚀 Features

- Loads and parses compressed CIF protein structure files
- Extracts 3D atomic coordinates
- Normalizes coordinate data
- Generates interactive 3D visualizations
- Performs DBSCAN clustering
- Exports results as CSV files and HTML plots

## 📋 Prerequisites

```bash
pip install biopython numpy pandas scikit-learn plotly
```

## 🗂️ Project Structure

```
protein-clustering/
│
├── main.py              # Main script
├── 1ZKO.cif.gz         # Input protein structure file
│
└── results/            # Generated output directory
    ├── normalized_coordinates.csv
    ├── clustered_coordinates.csv
    ├── protein_3D_plot.html
    └── protein_3D_clusters.html
```

## 🛠️ Usage

1. Place your `.cif.gz` file in the project directory
2. Run the script:
```bash
python main.py
```

## 📊 Output

The script generates several output files in the `results` directory:
- `normalized_coordinates.csv`: Normalized atomic coordinates
- `clustered_coordinates.csv`: Coordinates with cluster assignments
- `protein_3D_plot.html`: Interactive 3D visualization of raw coordinates
- `protein_3D_clusters.html`: Interactive 3D visualization of clustered results

## ⚙️ Parameters

Current DBSCAN parameters:
- `eps_value = 0.5`: Maximum distance between samples
- `min_samples_value = 10`: Minimum number of samples in a cluster

## 📝 Notes

- The script automatically opens the clustered visualization in your default web browser
- Grey points in the clustered visualization represent noise points
- Each cluster is assigned a unique color

## 🤝 Contributing

Feel free to fork this repository and submit pull requests for improvements.

## 📄 License

This project is licensed under the MIT License - see the LICENSE file for details.
