import pandas as pd
import pubchempy as pcp
import re
import os
from tdc.multi_pred import DTI
from tqdm import tqdm
from concurrent.futures import ThreadPoolExecutor, as_completed


# Fetch  Drug Names (PubChem by CID)
def is_cas_number(text):
    """Checks if text looks like a CAS number (e.g., 204005-46-9)"""
    return bool(re.match(r"^\d{2,7}-\d{2}-\d$", text))


def get_smart_name_from_cid(cid):
    """
    Finds the most 'human' name for a PubChem CID.
    Priority: Commercial Name > IUPAC > CAS/ID
    """
    try:
        c = pcp.Compound.from_cid(int(cid))

        # If no synonyms, try IUPAC
        if not c.synonyms:
            return cid, (c.iupac_name if c.iupac_name else str(cid))

        best_name = None

        # text name (short, no weird numbers)
        for syn in c.synonyms:
            if is_cas_number(syn):
                continue
            if len(syn) > 50:
                continue  # Skip long chemical descriptions
            if sum(c.isdigit() for c in syn) > 3:
                continue  # Skip codes like CHEMBL123

            best_name = syn
            break

        # CAS Number (if no text name exists)
        if not best_name:
            for syn in c.synonyms:
                if is_cas_number(syn):
                    best_name = syn
                    break

        # First synonym available
        if not best_name:
            best_name = c.synonyms[0]

        return cid, best_name

    except Exception:
        return cid, "Lookup_Error"


def main():
    print("Downloading Raw DAVIS Data (PyTDC)")
    data = DTI(name="DAVIS")
    split = data.get_split()
    # Combine Train/Val/Test into one master dataframe
    davis = pd.concat(
        [split["train"], split["valid"], split["test"]], ignore_index=True
    )

    # Rename columns
    # ID1 = Drug ID (CID), ID2 = Target ID (Gene Name)
    davis = davis.rename(
        columns={"Drug": "X1", "Target": "X2", "Drug_ID": "ID1", "Target_ID": "ID2"}
    )

    # Ensure CIDs are integers (remove decimals if any)
    davis["ID1"] = pd.to_numeric(davis["ID1"], errors="coerce").fillna(0).astype(int)

    print(f"Loaded {len(davis)} interactions.")

    # PROTEINS (DAVIS already uses Gene Names)
    print("\nProcessing Proteins")
    # DAVIS ID2 is already the Gene Symbol (e.g., 'AAK1'), so we just copy it
    davis["Target_Gene"] = davis["ID2"]
    davis["Target_Name"] = davis["ID2"]  # Use Gene symbol as name
    print(" Proteins already named (Gene Symbols).")

    # DRUG NAMES (PubChem Smart Logic via CID)
    print("\nProcessing Drugs (fetching names by CID)")
    unique_cids = davis["ID1"].unique().tolist()
    # Filter out 0 or invalid CIDs
    unique_cids = [c for c in unique_cids if c > 0]

    print(f" Found {len(unique_cids)} unique CIDs to identify.")

    cid_to_name = {}

    # Run in parallel (5 workers)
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

    # Map names back
    davis["Drug_Name"] = davis["ID1"].map(cid_to_name)

    # Fallback: If PubChem failed, use the CID string
    davis["Drug_Name"] = davis["Drug_Name"].replace(
        ["Unknown_Name", "Lookup_Error"], pd.NA
    )
    davis["Drug_Name"] = davis["Drug_Name"].fillna(davis["ID1"].astype(str))

    print("\nSaving Data")
    os.makedirs("data", exist_ok=True)
    output_path = "data/davis_cleaned.csv"

    # Reorder columns nicely
    cols = ["ID1", "X1", "Drug_Name", "ID2", "X2", "Target_Gene", "Target_Name", "Y"]
    # Only use columns that actually exist
    final_cols = [c for c in cols if c in davis.columns]

    davis[final_cols].to_csv(output_path, index=False)

    print(f"File saved to: {output_path}")
    print("Sample Output:")
    print(davis[["ID1", "Drug_Name", "Target_Gene", "Y"]].head())


if __name__ == "__main__":
    main()
