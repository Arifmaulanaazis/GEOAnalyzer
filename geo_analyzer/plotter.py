import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import pandas as pd
import os

class GeoPlotter:
    def __init__(self, output_dir="./output_plots"):
        self.output_dir = output_dir
        os.makedirs(self.output_dir, exist_ok=True)
        
    def plot_volcano(self, dea_results, lfc_threshold=1.0, alpha=0.05, filename="volcano_plot.png"):
        print("Generating Volcano Plot...")
        plt.figure(figsize=(10, 8))
        
        nonsig = dea_results[dea_results['Significant'] == 'Not Significant']
        plt.scatter(nonsig['log2FC'], -np.log10(nonsig['FDR']), color='grey', alpha=0.5, s=10, label='Not Significant')
        
        upreg = dea_results[dea_results['Significant'] == 'Up-regulated']
        plt.scatter(upreg['log2FC'], -np.log10(upreg['FDR']), color='red', alpha=0.7, s=15, label='Up-regulated')
        
        downreg = dea_results[dea_results['Significant'] == 'Down-regulated']
        plt.scatter(downreg['log2FC'], -np.log10(downreg['FDR']), color='blue', alpha=0.7, s=15, label='Down-regulated')
        
        plt.axvline(x=lfc_threshold, color='black', linestyle='--', alpha=0.5)
        plt.axvline(x=-lfc_threshold, color='black', linestyle='--', alpha=0.5)
        plt.axhline(y=-np.log10(alpha), color='black', linestyle='--', alpha=0.5)
        
        plt.title('Volcano Plot')
        plt.xlabel('log2 Fold Change')
        plt.ylabel('-log10(FDR)')
        plt.legend()
        plt.grid(True, alpha=0.3)
        
        filepath = os.path.join(self.output_dir, filename)
        plt.savefig(filepath, dpi=300, bbox_inches='tight')
        plt.close()
        print(f"Saved Volcano Plot to {filepath}")
        
    def plot_heatmap_and_clustering(self, expr_data, top_genes, sample_groups, group1, group2, filename="heatmap.png"):
        print(f"Generating Heatmap and Hierarchical Clustering for top {len(top_genes)} DEGs...")
        
        # Filter expression data for top genes
        data_subset = expr_data.loc[top_genes]
        
        # Filter for samples belonging to group1 or group2
        valid_cols = [c for c in data_subset.columns if sample_groups.get(c) in [group1, group2]]
        data_subset = data_subset[valid_cols]
        
        # Z-score normalize the data by row (gene) for better visualization
        # add a small epsilon to standard deviation to avoid division by zero
        normalized_data = data_subset.apply(lambda x: (x - x.mean()) / (x.std() + 1e-9), axis=1)
        
        # Create column color mapping for groups
        group_colors = {
            group1: 'red',
            group2: 'blue'
        }
        
        col_colors = [group_colors[sample_groups.get(c)] for c in valid_cols]
        
        # Plot using seaborn's clustermap which natively does hierarchical clustering
        try:
            g = sns.clustermap(
                normalized_data, 
                cmap="vlag", 
                col_colors=col_colors,
                figsize=(12, 10),
                yticklabels=True,
                xticklabels=False,
                row_cluster=True,
                col_cluster=True,
                cbar_pos=(0.02, 0.8, 0.05, 0.18),
                dendrogram_ratio=(0.2, 0.2)
            )
            
            # Add a legend for the group colors
            g.ax_col_dendrogram.clear() # clear the empty top dendrogram space for the legend instead
            for label, color in group_colors.items():
                g.ax_col_dendrogram.bar(0, 0, color=color, label=label, linewidth=0)
            g.ax_col_dendrogram.legend(loc="center", ncol=2)
            
            g.figure.suptitle(f"Hierarchical Clustering Heatmap of Top DEGs", y=1.05)
            
            filepath = os.path.join(self.output_dir, filename)
            g.savefig(filepath, dpi=300, bbox_inches='tight')
            plt.close()
            print(f"Saved Heatmap to {filepath}")
            
        except Exception as e:
            print(f"Error generating heatmap: {e}")
            import traceback
            traceback.print_exc()

