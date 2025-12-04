import xml.etree.ElementTree as ET
import csv
import sys
import os

# ==========================================
# CONFIGURATION
# ==========================================
INPUT_XML_FILE = "../drugbank_data/drugbank.xml" 
OUTPUT_CSV_FILE = "../drugbank_data/drugbank_extracted_data.csv"

# DrugBank XML uses a namespace
NS = "{http://www.drugbank.ca}"

def clean_text(text):
    """Helper to remove newlines and extra spaces from text."""
    if text:
        return text.strip().replace("\n", " ").replace("\r", "")
    return "Not Available"

def run_xml_parser():
    if not os.path.exists(INPUT_XML_FILE):
        print(f"Error: Could not find {INPUT_XML_FILE}")
        return

    print(f"Processing {INPUT_XML_FILE}...")
    
    context = ET.iterparse(INPUT_XML_FILE, events=("end",))
    
    with open(OUTPUT_CSV_FILE, 'w', newline='', encoding='utf-8') as csvfile:
        fieldnames = [
            "DrugBank ID", 
            "Drug Name", 
            "Type",
            "Groups",               # NEW: approved, investigational, etc.
            "Indication",           # NEW: what it treats
            "Mechanism",            # NEW: how it works
            "SMILES", 
            "Target Name", 
            "UniProt ID", 
            "Organism",
            "Actions"
        ]
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()

        for event, elem in context:
            if elem.tag == f"{NS}drug":
                
                # --- 1. Basic Info ---
                drug_id = elem.findtext(f"{NS}drugbank-id[@primary='true']")
                drug_name = elem.findtext(f"{NS}name")
                drug_type = elem.get("type", "Not Available") 

                # --- 2. Medical Info (NEW) ---
                # Groups (e.g., "approved; investigational")
                groups = []
                groups_elem = elem.find(f"{NS}groups")
                if groups_elem is not None:
                    for g in groups_elem.findall(f"{NS}group"):
                        if g.text: groups.append(g.text)
                groups_str = "; ".join(groups) if groups else "Not Available"

                # Indication & Mechanism
                indication = clean_text(elem.findtext(f"{NS}indication"))
                mechanism = clean_text(elem.findtext(f"{NS}mechanism-of-action"))

                # --- 3. Extract SMILES safely ---
                # Default for biotech is distinct to allow filtering
                if drug_type == "biotech":
                    smiles = "Biotech (No SMILES)"
                else:
                    smiles = "Not Available"

                calc_props = elem.find(f"{NS}calculated-properties")
                if calc_props is not None:
                    for prop in calc_props.findall(f"{NS}property"):
                        kind = prop.findtext(f"{NS}kind")
                        if kind == "SMILES":
                            val = prop.findtext(f"{NS}value")
                            if val and val.strip():
                                smiles = val
                            break
                
                # --- 4. Extract Targets & Interactions ---
                targets_root = elem.find(f"{NS}targets")
                
                if targets_root is not None:
                    for target in targets_root.findall(f"{NS}target"):
                        
                        target_name = target.findtext(f"{NS}name") or "Not Available"
                        organism = target.findtext(f"{NS}organism") or "Not Available"
                        
                        # Extract Actions
                        actions = []
                        actions_root = target.find(f"{NS}actions")
                        if actions_root is not None:
                            for action in actions_root.findall(f"{NS}action"):
                                if action.text:
                                    actions.append(action.text)
                        
                        actions_str = "; ".join(actions) if actions else "Not Available"

                        # Extract UniProt ID
                        uniprot_id = "Not Available"
                        polypeptide = target.find(f"{NS}polypeptide")
                        
                        if polypeptide is not None:
                            ext_ids = polypeptide.find(f"{NS}external-identifiers")
                            if ext_ids is not None:
                                for ext_id in ext_ids.findall(f"{NS}external-identifier"):
                                    resource = ext_id.findtext(f"{NS}resource")
                                    if resource == "UniProtKB":
                                        val = ext_id.findtext(f"{NS}identifier")
                                        if val: uniprot_id = val
                                        break
                        
                        # Write the row
                        writer.writerow({
                            "DrugBank ID": drug_id,
                            "Drug Name": drug_name,
                            "Type": drug_type,
                            "Groups": groups_str,
                            "Indication": indication,
                            "Mechanism": mechanism,
                            "SMILES": smiles,
                            "Target Name": target_name,
                            "UniProt ID": uniprot_id,
                            "Organism": organism,
                            "Actions": actions_str
                        })

                elem.clear()

    print(f"Successfully saved richer dataset to {OUTPUT_CSV_FILE}")
    print("Next step: Run 'pipeline_script.py' to add sequences.")

if __name__ == "__main__":
    run_xml_parser()