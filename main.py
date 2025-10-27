# ==========================
# Step 3: Load CIF file and extract atomic coordinates
# ==========================

# Import necessary libraries
from Bio.PDB import MMCIFParser
import numpy as np
import os
import gzip

# Define absolute file paths
# Use os.path.realpath to get the true path even if run as a script
current_dir = os.path.dirname(os.path.realpath(__file__))
file_name = "1ZKO.cif.gz" 
file_path = os.path.join(current_dir, file_name)
results_dir = os.path.join(current_dir, "results")

# Check if the file exists
if not os.path.exists(file_path):
    print(f"❌ File {file_name} not found in directory: {current_dir}")
    exit()

# Create parser object
parser = MMCIFParser(QUIET=True)

# Parse the gzipped CIF file
print("📂 Reading structure from file...")
try:
    with gzip.open(file_path, 'rt') as gz_file:
        structure = parser.get_structure("protein_structure", gz_file)
except Exception as e:
    print(f"❌ Error parsing structure: {str(e)}")
    exit()

# Create an empty list to store atom coordinates
coords = []
for atom in structure.get_atoms():
    coords.append(atom.coord)
coords = np.array(coords)

print("✅ Structure loaded successfully!")
print(f"Total atoms: {coords.shape[0]}")
print("Example coordinates (x, y, z):")
print(coords[:5])

# ==========================
# Step 4: Data Normalization
# ==========================

from sklearn.preprocessing import StandardScaler
import pandas as pd

print("\n⚙️ Step 4: Normalizing coordinate data...")

if len(coords) == 0:
    print("❌ No coordinate data found. Please check the structure parsing step.")
    exit()

scaler = StandardScaler()
scaled_coords = scaler.fit_transform(coords)
df = pd.DataFrame(scaled_coords, columns=["x", "y", "z"])

print("✅ Normalization complete!")
print("Here are the first few normalized coordinates:")
print(df.head())

# Save the normalized data
os.makedirs(results_dir, exist_ok=True)
output_file = os.path.join(results_dir, "normalized_coordinates.csv")
df.to_csv(output_file, index=False)
print(f"\n💾 Normalized coordinates saved to: {output_file}")


# ==================================
# Step 5: Visualize the Point Cloud
# ==================================

import plotly.express as px
import webbrowser

print("\n📊 Step 5: Generating 3D visualization...")

fig = px.scatter_3d(
    df, x='x', y='y', z='z',
    title="3D Point Cloud of Normalized Protein Atoms (1ZKO)"
)
fig.update_traces(marker=dict(size=2, opacity=0.6))

# Save and open the plot as an HTML file
plot_file_path = os.path.join(results_dir, "protein_3D_plot.html")
fig.write_html(plot_file_path)

print(f"✅ Unclustered visualization saved to: {plot_file_path}")


# ==================================
# Step 6: Run DBSCAN Clustering
# ==================================

from sklearn.cluster import DBSCAN

print("\n🧠 Step 6: Running DBSCAN clustering algorithm...")

# --- UPDATED VALUES (Attempt 3) ---
# 0.3 was too small (all noise)
# 0.8 was too big (one cluster)
# Let's try 0.5
eps_value = 0.5
min_samples_value = 10
# ---------------------------------

# Initialize and run the DBSCAN model
# We use our 'scaled_coords' (the normalized data)
db = DBSCAN(eps=eps_value, min_samples=min_samples_value)
clusters = db.fit_predict(scaled_coords)

# Add the cluster labels to our DataFrame
df['cluster'] = clusters

# --- Show a summary of the clustering results ---
n_clusters = len(np.unique(clusters[clusters != -1]))
n_noise = np.sum(clusters == -1)

print("✅ Clustering complete!")
print(f"Found {n_clusters} clusters (plus noise).")
print(f"Total noise points (labeled -1): {n_noise} out of {len(df)} atoms")

# Save the new DataFrame (with cluster labels) to a new CSV file
clustered_output_file = os.path.join(results_dir, "clustered_coordinates.csv")
df.to_csv(clustered_output_file, index=False)
print(f"💾 Clustered coordinates saved to: {clustered_output_file}")


# =========================================
# Step 7: Visualize the Clustered Results
# =========================================

print("\n📊 Step 7: Generating 3D visualization of CLUSTERS...")

# --- IMPORTANT ---
# We convert the cluster number to a string (text).
# This tells Plotly to treat them as DISCRETE categories (e.g., "0", "1", "2")
# and not a continuous number line (which would create a color gradient).
df['cluster'] = df['cluster'].astype(str)

# Create the new 3D scatter plot
fig_clusters = px.scatter_3d(
    df,
    x='x',
    y='y',
    z='z',
    color='cluster',  # <--- THIS IS THE MAGIC!
    title=f"DBSCAN Clustering Results (eps={eps_value}, min_samples={min_samples_value})",
    # This makes noise points (-1) grey, so the clusters stand out
    color_discrete_map={"-1": "grey"} 
)

# Improve the plot's appearance
fig_clusters.update_traces(
    marker=dict(
        size=2,
        opacity=0.8  # A bit more opaque to see colors
    )
)

# Save and open the NEW clustered plot
clustered_plot_file = os.path.join(results_dir, "protein_3D_clusters.html")
fig_clusters.write_html(clustered_plot_file)

print(f"✅ Clustered visualization saved to: {clustered_plot_file}")
print("Opening in your browser...")
webbrowser.open(f"file://{os.path.realpath(clustered_plot_file)}")

print("🏁 End of script.")