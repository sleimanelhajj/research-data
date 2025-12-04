import pandas as pd
import requests
import pubchempy as pcp
import re
import os
from tdc.multi_pred import DTI
from tqdm import tqdm
from concurrent.futures import ThreadPoolExecutor, as_completed

# Fetch Protein Names (UniProt)
def fetch_uniprot_metadata(uniprot_ids):
    """
    Query UniProt REST API for each accession ID and return 
    Target Gene and Protein Name.
    """
    base_url = "https://rest.uniprot.org/uniprotkb/search"
    rows = []
    unique_ids = list(set(uniprot_ids)) # Remove duplicates
    total = len(unique_ids)

    print(f"Fetching names for {total} proteins from UniProt")

    for _, acc in enumerate(tqdm(unique_ids, desc="Proteins"), start=1):
        try:
            params = {
                "query": f"accession:{acc}",
                "fields": "accession,gene_primary,protein_name",
                "format": "tsv",
                "size": 1,
            }
            r = requests.get(base_url, params=params, timeout=20)
            r.raise_for_status()
            lines = r.text.strip().split("\n")
            
            if len(lines) >= 2:
                fields = lines[1].split("\t")
                gene = fields[1] if len(fields) > 1 else None
                pname = fields[2] if len(fields) > 2 else None
                rows.append({"ID2": acc, "Target_Gene": gene, "Target_Name": pname})
            else:
                rows.append({"ID2": acc, "Target_Gene": None, "Target_Name": "Unknown"})

        except Exception as e:
            rows.append({"ID2": acc, "Target_Gene": None, "Target_Name": "Error"})

    return pd.DataFrame(rows)

# Fetch Smart Drug Names (PubChem)
def is_cas_number(text):
    """Checks if text looks like a CAS number (e.g., 204005-46-9)"""
    return bool(re.match(r'^\d{2,7}-\d{2}-\d$', text))

def get_name(smile):
    """
    Finds the most 'human' name for a SMILES string.
    Priority: Commercial Name > IUPAC > CAS/ID > Original SMILES
    """
    try:
        compounds = pcp.get_compounds(smile, namespace='smiles')
        if not compounds:
            return smile, "Unknown_Name"
        
        c = compounds[0]
        synonyms = c.synonyms
        
        if not synonyms:
            return smile, (c.iupac_name if c.iupac_name else "Unknown_Name")

        best_name = None
        
        for syn in synonyms:
            if is_cas_number(syn): continue
            if len(syn) > 50: continue # Skip long chemical descriptions
            if sum(c.isdigit() for c in syn) > 3: continue # Skip codes like CHEMBL123
            
            best_name = syn
            break
        
        # CAS Number (if no text name exists)
        if not best_name:
            for syn in synonyms:
                if is_cas_number(syn):
                    best_name = syn
                    break
        
        # First synonym available
        if not best_name:
            best_name = synonyms[0]
            
        return smile, best_name

    except Exception:
        return smile, "Lookup_Error"


def main():
    print("STARTING FULL KIBA CLEANING PIPELINE")
    print("="*40)

    print("Downloading Raw KIBA Data (PyTDC)")
    data = DTI(name='KIBA')
    split = data.get_split()
    # Combine Train/Val/Test into one df
    kiba = pd.concat([split['train'], split['valid'], split['test']], ignore_index=True)
    
    # Rename columns 
    kiba = kiba.rename(columns={'Drug': 'X1', 'Target': 'X2', 'Drug_ID': 'ID1', 'Target_ID': 'ID2'})
    print(f" Loaded {len(kiba)} interactions.")

    print("\nProcessing Proteins")
    unique_proteins = kiba['ID2'].dropna().unique().tolist()
    prot_df = fetch_uniprot_metadata(unique_proteins)
    
    # Merge protein names back
    kiba = kiba.merge(prot_df, on='ID2', how='left')

    print("\nProcessing Drugs (this takes time)")
    unique_smiles = kiba['X1'].dropna().unique().tolist()
    print(f"   -> Found {len(unique_smiles)} unique drugs.")

    smiles_to_name = {}
    
    # Run in parallel (5 workers)
    with ThreadPoolExecutor(max_workers=5) as executor:
        future_to_smile = {executor.submit(get_name, smile): smile for smile in unique_smiles}

        for future in tqdm(as_completed(future_to_smile), total=len(unique_smiles), desc="Fetching Drug Names"):
            smile, name = future.result()
            smiles_to_name[smile] = name

    # Map names back
    kiba['Drug_Name'] = kiba['X1'].map(smiles_to_name)
    
    #  PubChem failed or returned Unknown, use the original ID (e.g. CHEMBL)
    kiba['Drug_Name'] = kiba['Drug_Name'].replace(["Unknown_Name", "Lookup_Error"], pd.NA)
    kiba['Drug_Name'] = kiba['Drug_Name'].fillna(kiba['ID1'])

    print("\nSaving Data")
    os.makedirs("data", exist_ok=True)
    output_path = "data/kiba_cleaned.csv"
    
    # Reorder columns nicely
    cols = ['ID1', 'X1', 'Drug_Name', 'ID2', 'X2', 'Target_Gene', 'Target_Name', 'Y']
    # Only use columns that actually exist (in case of errors)
    final_cols = [c for c in cols if c in kiba.columns]
    
    kiba[final_cols].to_csv(output_path, index=False)
    
    print(f"File saved to: {output_path}")
    print("Sample Output:")
    print(kiba[['ID1', 'Drug_Name', 'Target_Gene', 'Y']].head())

if __name__ == "__main__":
    main()