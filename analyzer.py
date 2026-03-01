from geo_analyzer.data_loader import GeoDataLoader
from geo_analyzer.dea import DifferentialExpressionAnalyzer
from geo_analyzer.plotter import GeoPlotter
import os

def main():
    print("Welcome to the Modular GEO Analyzer Tool")
    
    # 1. Configuration (Flexible for other GSEs)
    gse_id = "GSE183947"
    
    # For GSE183947 we need to download the FPKM from supplemental files
    # Other datasets might use loader.gse.pivot_samples('VALUE') if they are microarrays
    url = "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE183947&format=file&file=GSE183947%5Ffpkm%2Ecsv%2Egz"
    target_groups = {'tumor': 'Tumor', 'normal': 'Normal'}
    
    # 2. Data Loading
    print("--- 1. Data Initialization ---")
    loader = GeoDataLoader(gse_id=gse_id)
    loader.load_metadata()
    sample_groups = loader.classify_samples(target_groups)
    
    # Load expression data
    loader.fetch_supplementary_csv(url)
    expr_data_log = loader.get_log2_transformed_data()
    
    # 3. DEA Analysis
    print("\n--- 2. Differential Expression Analysis ---")
    analyzer = DifferentialExpressionAnalyzer(expr_data_log, sample_groups)
    results = analyzer.run_analysis(group1='Tumor', group2='Normal', log2fc_threshold=1.0, alpha=0.05)
    
    os.makedirs("./output", exist_ok=True)
    results.to_excel("./output/dea_results.xlsx")
    print("Saved DEA results to ./output/dea_results.xlsx")
    
    # 4. Plotting
    print("\n--- 3. Visualization ---")
    plotter = GeoPlotter(output_dir="./output")
    
    # Volcano Plot
    plotter.plot_volcano(results, lfc_threshold=1.0, alpha=0.05, filename="volcano_plot.png")
    
    # Heatmap & Clustering (Top 50 DEGs)
    top_genes = analyzer.get_top_genes(n=50)
    if top_genes:
        # Generate the clustered heatmap
        plotter.plot_heatmap_and_clustering(
            expr_data_log, 
            top_genes, 
            sample_groups, 
            group1='Tumor', 
            group2='Normal', 
            filename="heatmap_clustering.png"
        )
    else:
        print("No significant genes found for heatmap.")

    print("\nAnalysis Complete! Results in ./output/")

if __name__ == "__main__":
    main()
