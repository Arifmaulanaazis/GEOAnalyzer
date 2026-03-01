import GEOparse as GP
import pandas as pd
import numpy as np
import requests
import gzip
import io
import os

class GeoDataLoader:
    def __init__(self, gse_id, destdir="./geo_data"):
        self.gse_id = gse_id
        self.destdir = destdir
        os.makedirs(self.destdir, exist_ok=True)
        self.gse = None
        self.pheno_data = None
        self.expr_data = None
        self.sample_groups = {}
    
    def load_metadata(self):
        print(f"Loading metadata for {self.gse_id}...")
        self.gse = GP.get_GEO(geo=self.gse_id, destdir=self.destdir)
        self.pheno_data = self.gse.phenotype_data
        return self.pheno_data
    
    def classify_samples(self, target_groups):
        """
        target_groups: dict mapping keywords to group names, e.g., {'tumor': 'tumor', 'normal': 'normal'}
        Returns a dict mapping GSM sample IDs to their group.
        """
        if self.pheno_data is None:
            self.load_metadata()
            
        print("Classifying samples based on titles...")
        self.sample_groups = {}
        for gsm, row in self.pheno_data.iterrows():
            title = row.get('title', '').lower()
            
            # Simple keyword matching
            assigned = False
            for keyword, group_name in target_groups.items():
                if keyword.lower() in title:
                    self.sample_groups[gsm] = group_name
                    assigned = True
                    break
            
            if not assigned:
                self.sample_groups[gsm] = 'unknown'
                
        return self.sample_groups

    def fetch_supplementary_csv(self, url):
        """Fetch supplementary zipped CSV data (e.g. FPKM counts for GSE183947)"""
        print(f"Downloading supplementary data from {url}...")
        try:
            response = requests.get(url)
            response.raise_for_status()
            with gzip.open(io.BytesIO(response.content), 'rt') as f:
                self.expr_data = pd.read_csv(f, index_col=0)
            print(f"Data downloaded successfully. Shape: {self.expr_data.shape}")
            return self.expr_data
        except Exception as e:
            print(f"Failed to fetch or parse the supplementary file: {e}")
            return None
            
    def set_expression_data(self, df):
        """Manually set expression data dataframe."""
        self.expr_data = df

    def get_log2_transformed_data(self):
        """Returns log2(x+1) transformed data if max > 50 (assuming raw counts/FPKM)"""
        if self.expr_data is None:
            raise ValueError("Expression data not loaded. Use fetch_supplementary_csv or set_expression_data first.")
            
        if self.expr_data.max().max() > 50:
            print("Max expression > 50. Applying log2(x + 1) transformation.")
            return np.log2(self.expr_data + 1)
        
        print("Data seems to already be log-transformed.")
        return self.expr_data
