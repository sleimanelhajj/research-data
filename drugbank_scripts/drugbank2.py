import pandas as pd
import re
import os

# ==========================================
# 1. Configuration
# ==========================================
FILES = {
    "xml_data": "../drugbank_data/drugbank_extracted_data.csv",
    "protein_fasta": "../drugbank_data/protein.fasta",
    "gene_fasta": "../drugbank_data/gene.fasta",
    "output_csv": "../drugbank_data/final_dataset_with_sequences.csv"
}

# ==========================================
# 2. FASTA Parser
# ==========================================
def parse_simple_fasta(path):
    if not os.path.exists(path):
        return {}
        
    sequences = {}
    current_id = None
    chunks = []

    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_id:
                    sequences[current_id] = "".join(chunks)
                
                header = line[1:]
                parts = header.split("|")
                if len(parts) > 1:
                    meta = parts[1].split(" ")[0] 
                    current_id = meta
                else:
                    current_id = header.split(" ")[0]
                
                chunks = []
            else:
                chunks.append(line)
        if current_id:
            sequences[current_id] = "".join(chunks)
            
    return sequences

# ==========================================
# 3. Main Logic
# ==========================================
def run_pipeline():
    print("Loading XML Extracted Data...")
    if not os.path.exists(FILES["xml_data"]):
        print("Run the XML parser script first!")
        return

    # Use keep_default_na=False to prevent Pandas from turning "N/A" into NaN
    df = pd.read_csv(FILES["xml_data"], keep_default_na=False)
    
    # Just in case, fill any remaining NaNs
    df = df.fillna("Not Available")

    print("Loading Sequences...")
    protein_seqs = parse_simple_fasta(FILES["protein_fasta"])
    gene_seqs = parse_simple_fasta(FILES["gene_fasta"])

    print("Mapping Sequences to Rows...")
    # Map sequences based on UniProt ID
    df["Protein Sequence"] = df["UniProt ID"].map(protein_seqs).fillna("Not Available")
    df["Gene Sequence"] = df["UniProt ID"].map(gene_seqs).fillna("Not Available")

    print(f"Saving final dataset with {len(df)} interactions...")
    df.to_csv(FILES["output_csv"], index=False)
    print("Done!")

if __name__ == "__main__":
    run_pipeline()