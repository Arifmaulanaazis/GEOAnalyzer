import pandas as pd
import numpy as np
from scipy.stats import ttest_ind
import statsmodels.stats.multitest as mt

class DifferentialExpressionAnalyzer:
    def __init__(self, expr_data, sample_groups):
        """
        expr_data: DataFrame with genes as index and samples as columns
        sample_groups: dict mapping sample IDs to group names
        """
        self.expr_data = expr_data
        self.sample_groups = sample_groups
        self.results = None
        
        # Check if columns match sample IDs, if not try to align them
        self._align_columns()

    def _align_columns(self):
        cols = self.expr_data.columns.tolist()
        group_keys = list(self.sample_groups.keys())
        
        # If columns don't match GSM IDs but lengths match, assume they align
        if cols[0] not in self.sample_groups and len(cols) == len(self.sample_groups):
            print("Warning: Expression columns don't match phenotype IDs. Forcing alignment by index.")
            self.expr_data.columns = group_keys

    def run_analysis(self, group1, group2, log2fc_threshold=1.0, alpha=0.05):
        """
        Compare group1 vs group2 (logFC = group1 - group2)
        """
        print(f"Running DEA: {group1} vs {group2}...")
        
        g1_cols = [c for c in self.expr_data.columns if self.sample_groups.get(c) == group1]
        g2_cols = [c for c in self.expr_data.columns if self.sample_groups.get(c) == group2]
        
        if not g1_cols or not g2_cols:
            raise ValueError(f"Could not find samples for one or both groups: {group1}({len(g1_cols)}), {group2}({len(g2_cols)})")
            
        print(f"Found {len(g1_cols)} samples for {group1} and {len(g2_cols)} samples for {group2}.")
        
        mean_g1 = self.expr_data[g1_cols].mean(axis=1)
        mean_g2 = self.expr_data[g2_cols].mean(axis=1)
        
        # Log2FC
        log2fc = mean_g1 - mean_g2
        
        # T-test
        print("Calculating p-values...")
        pvals = []
        for gene in self.expr_data.index:
            t_stat, p_val = ttest_ind(self.expr_data.loc[gene, g1_cols], self.expr_data.loc[gene, g2_cols], equal_var=False)
            pvals.append(p_val)
            
        pvals = np.nan_to_num(np.array(pvals), nan=1.0)
        
        # FDR correction
        print("Applying Benjamini-Hochberg FDR correction...")
        _, pvals_corrected, _, _ = mt.multipletests(pvals, method='fdr_bh')
        
        self.results = pd.DataFrame({
            'log2FC': log2fc,
            'pvalue': pvals,
            'FDR': pvals_corrected
        }, index=self.expr_data.index)
        
        # Significance
        self.results['Significant'] = 'Not Significant'
        self.results.loc[(self.results['FDR'] < alpha) & (self.results['log2FC'] > log2fc_threshold), 'Significant'] = 'Up-regulated'
        self.results.loc[(self.results['FDR'] < alpha) & (self.results['log2FC'] < -log2fc_threshold), 'Significant'] = 'Down-regulated'
        
        print("\nSignificance Summary:")
        print(self.results['Significant'].value_counts())
        
        return self.results
        
    def get_top_genes(self, n=50):
        if self.results is None:
            raise ValueError("Run run_analysis first.")
            
        # Sort by FDR and get top significant genes
        sig_genes = self.results[self.results['Significant'] != 'Not Significant']
        top_genes = sig_genes.sort_values(by='FDR').head(n)
        return top_genes.index.tolist()
