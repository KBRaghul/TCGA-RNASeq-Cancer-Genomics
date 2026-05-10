import pandas as pd
import os

# ── CONFIG ─────────────────────────────────────────────────────────────────────
N_PATIENTS   = 500   # Number of patients to sample (max 801 in full dataset)
N_GENES      = 100   # Number of top-variance genes to keep
RANDOM_SEED  = 42    # For reproducibility
OUTPUT_FILE  = "data/tcga_ready.csv"
# ───────────────────────────────────────────────────────────────────────────────

def load_data():
    print("📂 Loading data.csv and labels.csv...")

    if not os.path.exists("data/data.csv"):
        raise FileNotFoundError(
            "data.csv not found. Download it from:\n"
            "https://www.kaggle.com/datasets/crawford/gene-expression-cancer-rna-seq"
        )
    if not os.path.exists("data/labels.csv"):
        raise FileNotFoundError(
            "labels.csv not found. Download it from the same Kaggle page."
        )

    data   = pd.read_csv("data/data.csv", index_col=0)
    labels = pd.read_csv("data/labels.csv", index_col=0)

    print(f"   ✅ data.csv loaded   → {data.shape[0]} patients × {data.shape[1]} genes")
    print(f"   ✅ labels.csv loaded → {labels.shape[0]} patients")
    return data, labels


def sample_patients(data, labels, n=N_PATIENTS):
    print(f"\n👥 Sampling {n} patients (stratified by cancer type)...")

    # Merge so we can stratify
    merged = data.join(labels, how="inner")

    # Stratified sample — equal representation per cancer type
    sampled = (
        merged.groupby("Class", group_keys=False)
              .apply(lambda x: x.sample(
                  min(len(x), n // merged["Class"].nunique()),
                  random_state=RANDOM_SEED
              ))
    )

    sampled_labels = sampled[["Class"]].copy()
    sampled_data   = sampled.drop(columns=["Class"])

    print(f"   ✅ {len(sampled_data)} patients sampled across {sampled_labels['Class'].nunique()} cancer types")
    print(f"   Distribution:\n{sampled_labels['Class'].value_counts().to_string()}")
    return sampled_data, sampled_labels


def select_top_genes(data, n=N_GENES):
    print(f"\n🧬 Selecting top {n} highest-variance genes...")

    gene_variance = data.var(axis=0).sort_values(ascending=False)
    top_genes     = gene_variance.head(n).index.tolist()
    filtered      = data[top_genes]

    print(f"   ✅ Top {n} genes selected by expression variance")
    return filtered


def reshape_for_powerbi(data, labels):
    print("\n🔄 Reshaping to long format for Power BI...")

    # Add cancer type label
    data_with_labels = data.copy()
    data_with_labels["Cancer_Type"] = labels["Class"]
    data_with_labels.index.name = "Patient_ID"
    data_with_labels = data_with_labels.reset_index()

    # Unpivot: wide → long (Patient | Gene | Expression_Value | Cancer_Type)
    long_df = data_with_labels.melt(
        id_vars    = ["Patient_ID", "Cancer_Type"],
        var_name   = "Gene",
        value_name = "Expression_Value"
    )

    # Clean up
    long_df["Expression_Value"] = long_df["Expression_Value"].round(4)
    long_df = long_df.dropna()

    print(f"   ✅ Reshaped to {len(long_df):,} rows × {long_df.shape[1]} columns")
    print(f"   Columns: {list(long_df.columns)}")
    return long_df


def add_derived_columns(df):
    print("\n➕ Adding derived columns for Power BI visuals...")

    # Expression category (for color coding in visuals)
    df["Expression_Level"] = pd.cut(
        df["Expression_Value"],
        bins   = [-float("inf"), 0, 5, 10, float("inf")],
        labels = ["Silenced", "Low", "Medium", "High"]
    ).astype(str)

    # Normalized expression per gene (0–1 scale across all patients)
    df["Expression_Normalized"] = (
        df.groupby("Gene")["Expression_Value"]
          .transform(lambda x: (x - x.min()) / (x.max() - x.min() + 1e-9))
          .round(4)
    )

    print("   ✅ Added: Expression_Level (Silenced/Low/Medium/High)")
    print("   ✅ Added: Expression_Normalized (0–1 per gene)")
    return df


def save_output(df):
    print(f"\n💾 Saving to {OUTPUT_FILE}...")
    df.to_csv(OUTPUT_FILE, index=False)
    size_mb = os.path.getsize(OUTPUT_FILE) / (1024 * 1024)
    print(f"   ✅ Saved! File size: {size_mb:.1f} MB")
    print(f"   Total rows: {len(df):,}")


def print_summary(df):
    print("\n" + "="*55)
    print("✅ DATASET READY FOR POWER BI")
    print("="*55)
    print(f"  File:         {OUTPUT_FILE}")
    print(f"  Rows:         {len(df):,}")
    print(f"  Patients:     {df['Patient_ID'].nunique()}")
    print(f"  Genes:        {df['Gene'].nunique()}")
    print(f"  Cancer Types: {df['Cancer_Type'].nunique()} → {sorted(df['Cancer_Type'].unique())}")
    print("="*55)
    print("\n📌 NEXT STEP: Open Power BI Desktop")
    print("   Get Data → Text/CSV → select tcga_powerbi_ready.csv")
    print("   Skip Power Query unpivot — it's already done! ✅")


def main():
    print("="*55)
    print("  TCGA RNA-Seq Preprocessor for Power BI")
    print("="*55 + "\n")

    data, labels        = load_data()
    data, labels        = sample_patients(data, labels, N_PATIENTS)
    data                = select_top_genes(data, N_GENES)
    long_df             = reshape_for_powerbi(data, labels)
    long_df             = add_derived_columns(long_df)
    save_output(long_df)
    print_summary(long_df)


if __name__ == "__main__":
    main()
