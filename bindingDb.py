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
    # Filter out NaNs or empty strings before querying
    unique_ids = list(set([x for x in uniprot_ids if str(x) != "nan" and x]))
    total = len(unique_ids)

    print(f"Fetching names for {total} proteins from UniProt...")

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
                acc2 = fields[0]
                gene = fields[1] if len(fields) > 1 else None
                pname = fields[2] if len(fields) > 2 else None
                rows.append({"ID2": acc, "Target_Gene": gene, "Target_Name": pname})
            else:
                rows.append({"ID2": acc, "Target_Gene": None, "Target_Name": "Unknown"})

        except Exception as e:
            rows.append({"ID2": acc, "Target_Gene": None, "Target_Name": "Error"})

    return pd.DataFrame(rows)


# Fetch Drug Names (PubChem by CID)
def is_cas_number(text):
    return bool(re.match(r"^\d{2,7}-\d{2}-\d$", text))


def get_smart_name_from_cid(cid):
    """
    Finds the most appropriate name for a PubChem CID.
    """
    try:
        c = pcp.Compound.from_cid(int(cid))

        if not c.synonyms:
            return cid, (c.iupac_name if c.iupac_name else str(cid))

        best_name = None

        # Priority 1: Select a concise text name
        for syn in c.synonyms:
            if is_cas_number(syn):
                continue
            if len(syn) > 50:
                continue
            if sum(c.isdigit() for c in syn) > 3:
                continue
            best_name = syn
            break

        # Priority 2: Use CAS Number if no concise text name is found
        if not best_name:
            for syn in c.synonyms:
                if is_cas_number(syn):
                    best_name = syn
                    break

        # Priority 3: Default to the first available synonym
        if not best_name:
            best_name = c.synonyms[0]

        return cid, best_name

    except Exception:
        return cid, "Lookup_Error"


# main method
def main():
    print("Starting BindingDB data processing pipeline...")
    print("=" * 40)

    print("Step 1: Downloading raw BindingDB data via PyTDC...")
    data = DTI(name="BindingDB_Kd")
    split = data.get_split()
    bindingdb = pd.concat(
        [split["train"], split["valid"], split["test"]], ignore_index=True
    )

    # Rename columns to standard format
    bindingdb = bindingdb.rename(
        columns={"Drug": "X1", "Target": "X2", "Drug_ID": "ID1", "Target_ID": "ID2"}
    )

    # Ensure ID1 (CIDs) are integers
    bindingdb["ID1"] = (
        pd.to_numeric(bindingdb["ID1"], errors="coerce").fillna(0).astype(int)
    )

    print(f"Loaded {len(bindingdb)} interactions.")

    #   Process Proteins
    print("\nStep 2: Processing protein metadata...")

    # Only fetch names for rows that actually have an ID2
    unique_proteins = bindingdb["ID2"].dropna().unique().tolist()
    prot_df = fetch_uniprot_metadata(unique_proteins)

    # Merge protein names back
    bindingdb = bindingdb.merge(prot_df, on="ID2", how="left")

    # Fill in the blanks for rows with missing ID2
    bindingdb["Target_Name"] = bindingdb["Target_Name"].fillna("Unknown_Protein")
    bindingdb["Target_Gene"] = bindingdb["Target_Gene"].fillna("Unknown_Gene")

    # Process Drugs
    print("\nStep 3: Processing drug names (fetching names by CID)...")
    unique_cids = bindingdb["ID1"].unique().tolist()
    unique_cids = [c for c in unique_cids if c > 0]  # Filter invalid CIDs

    print(f"Found {len(unique_cids)} unique CIDs to identify.")

    cid_to_name = {}

    # Run in parallel to speed up API requests
    with ThreadPoolExecutor(max_workers=5) as executor:
        future_to_cid = {
            executor.submit(get_smart_name_from_cid, cid): cid for cid in unique_cids
        }

        for future in tqdm(
            as_completed(future_to_cid),
            total=len(unique_cids),
            desc="Fetching Drug Names",
        ):
            cid, name = future.result()
            cid_to_name[cid] = name

    # Map names back to the main dataframe
    bindingdb["Drug_Name"] = bindingdb["ID1"].map(cid_to_name)

    # Handle missing values or lookup errors
    bindingdb["Drug_Name"] = bindingdb["Drug_Name"].replace(
        ["Unknown_Name", "Lookup_Error"], pd.NA
    )
    bindingdb["Drug_Name"] = bindingdb["Drug_Name"].fillna(bindingdb["ID1"].astype(str))

    # Save Results
    print("\nStep 4: Saving processed data...")
    os.makedirs("data", exist_ok=True)
    output_path = "data/bindingdb_complete_cleaned.csv"

    cols = ["ID1", "X1", "Drug_Name", "ID2", "X2", "Target_Gene", "Target_Name", "Y"]
    final_cols = [c for c in cols if c in bindingdb.columns]

    bindingdb[final_cols].to_csv(output_path, index=False)

    print("=" * 40)
    print(f"Processing complete. File saved to: {output_path}")
    print("Sample Output (with missing protein handled):")
    print(bindingdb[["ID1", "Drug_Name", "ID2", "Target_Name"]].head())


if __name__ == "__main__":
    main()
