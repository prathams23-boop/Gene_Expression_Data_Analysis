"""
Convert the DEmiRs Excel file into mir_features.csv for build_patient_netwk.py

Input is already library-size normalized (non-integer normalized counts), so
we only log transform and z-score. No CPM step.
Steps: drop Subtypes label -> log2(x + 1) -> z-score each miRNA.
Usage: python mirnaCleaning.py DEmiRs_271_TvsN_subtype_common_samples_normalized.xlsx
Outputs: mir_features.csv (network input), mir_labels.csv (PAM50 labels, kept separate)
"""
import sys
import numpy as np
import pandas as pd

infile = sys.argv[1] if len(sys.argv) > 1 else "DEmiRs_271_TvsN_subtype_common_samples_normalized.xlsx"

df = pd.read_excel(infile, index_col=0)          # barcodes become the index
df.index.name = "Sample_ID"                      # header cell A1 is blank in the source

# 1. Separate the labels so they never enter the network
df[["Subtypes"]].to_csv("mir_labels.csv")
expr = df.drop(columns=["Subtypes"]).astype(float)

# 2. Log transform the normalized counts
logx = np.log2(expr + 1)

# 3. Z-score each miRNA across patients (drop any constant miRNAs first)
logx = logx.loc[:, logx.std() > 0]
z = (logx - logx.mean()) / logx.std()

# 4. Sanity checks matching the guide's submission standard
assert not z.index.duplicated().any(), "duplicate barcodes"
assert not z.isnull().values.any(), "NaNs present"
assert (z.index.str.len() == 16).all(), "barcodes not 16 characters"

z.to_csv("mir_features.csv")
print(f"mir_features.csv: {z.shape[0]} patients x {z.shape[1]} miRNAs")