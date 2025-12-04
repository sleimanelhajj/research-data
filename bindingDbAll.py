import pandas as pd
import os
from tdc.multi_pred import DTI


def download_and_save(dataset_name, output_folder="BindingDB_Data"):
    print(f"\nProcessing {dataset_name}")
    try:
        data = DTI(name=dataset_name)
        split = data.get_split()
        # Combine splits (Train + Valid + Test)
        full_df = pd.concat(
            [split["train"], split["valid"], split["test"]], ignore_index=True
        )

        # Rename standard columns for consistency
        full_df = full_df.rename(
            columns={"Drug": "X1", "Target": "X2", "Drug_ID": "ID1", "Target_ID": "ID2"}
        )

        # Save raw file
        os.makedirs(output_folder, exist_ok=True)
        output_path = f"{output_folder}/{dataset_name.lower()}_raw.csv"
        full_df.to_csv(output_path, index=False)

        print(f" Success! Saved {len(full_df):,} rows to {output_path}")
        return len(full_df)
    except Exception as e:
        print(f"Error downloading {dataset_name}: {e}")
        return 0


def main():
    print(" Starting Batch Download for All BindingDB Variants")
    print("Note: BindingDB_IC50 is very large (expect >1M rows).")

    # the 4 main subsets available in PyTDC
    variants = [
        "BindingDB_Kd",  # Dissociation Constant (Most precise, ~60k rows)
        "BindingDB_Ki",  # Inhibition Constant (~400k rows)
        "BindingDB_IC50",  # Inhibitory Concentration (Massive, ~1.5M rows)
        "BindingDB_EC50",  # Effective Concentration (~100k rows)
    ]

    total_rows = 0
    for variant in variants:
        rows = download_and_save(variant)
        total_rows += rows

    print(f"Download Complete. Total interactions collected: {total_rows:,}")
    print("Check the 'data' folder for your files.")


if __name__ == "__main__":
    main()
