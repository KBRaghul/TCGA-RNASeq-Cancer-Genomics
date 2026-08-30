# 🧬 TCGA RNA-Seq Cancer Genomics Dashboard

An interactive data visualization dashboard analyzing gene expression patterns across 5 cancer types using RNA-Seq data from The Cancer Genome Atlas (TCGA).

## 🔗 Live Dashboard
[View on Tableau Public](https://public.tableau.com/app/profile/raghul.koundampalayam.balamurugan/viz/TCGARNA-SeqCancerGenomics/TCGADashboard)

## 📊 Dashboard Overview
The dashboard consists of interactive visualizations:
- **Avg Expression by Cancer Type** – Compares average gene expression levels across BRCA, COAD, KIRC, LUAD, and PRAD
- **Top 10 Genes** – Identifies the highest expressed genes across cancer types
- **Patient Distribution** – Treemap showing patient count per cancer type
- **Expression Heatmap** – Gene × Cancer Type matrix showing expression intensity

![Dashboard Overview](screenshots/DashBoard_Overview.png)
![Top 10 Genes](screenshots/TOP_10_GENES.png)
![Patient Distribution Treemap](screenshots/Patient_Distribution_Treemap.png)
![Expression Heatmap](screenshots/HeatMap.png)

## 🧬 Dataset
- **Source:** [TCGA Gene Expression (RNA-Seq) – Kaggle](https://www.kaggle.com/datasets/crawford/gene-expression-cancer-rna-seq)
- **Original size:** 801 patients × 20,531 genes
- **Processed:** 478 patients × 100 top-variance genes
- **Cancer types:** BRCA, COAD, KIRC, LUAD, PRAD

## 🛠️ Tools & Technologies
- **Python** – Data preprocessing (pandas)
- **Tableau Public** – Interactive dashboard
- **Git** – Version control

## ⚙️ Data Preprocessing
The raw dataset (196MB) was preprocessed using `prepare_tcga.py`:
1. Stratified sampling – equal patient representation per cancer type
2. Top 100 genes selected by expression variance
3. Wide → long format transformation (unpivot)
4. Added derived columns: `Expression_Level`, `Expression_Normalized`

To reproduce:
```bash
pip install pandas
python prepare_tcga.py
```
> Download `data.csv` and `labels.csv` from Kaggle and place in `data/` folder first.

## 📁 Project Structure
```
TCGA-RNASeq-Tableau/
├── data/
│   └── tcga_ready.csv                  # Processed dataset (2MB)
├── screenshots/
│   ├── DashBoard_Overview.png          # Full dashboard
│   ├── HeatMap.png                     # Expression heatmap
│   ├── TOP_10_GENES.png                # Top 10 genes
│   └── Patient_Distribution_Treemap.png # Treemap
├── prepare_tcga.py                     # Preprocessing script
├── TCGA_RNA-Seq.twbx                   # Tableau packaged workbook
└── readme.md                           # Project description
```

## 💡 Key Insights
- **COAD** shows the highest average gene expression among all cancer types
- **BRCA** shows the lowest average expression but widest distribution
- Several genes (gene_439, gene_6593) show consistently high expression across multiple cancer types
- **KIRC and PRAD** show similar expression profiles suggesting possible shared pathways

## 👤 Author
Raghul Koundampalayam Balamurugan  
MS Computer Science, University of Alabama at Birmingham  
[Tableau Public](https://public.tableau.com/app/profile/raghul.koundampalayam.balamurugan)
