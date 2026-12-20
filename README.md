# 🧬 PrimerForge

**High-throughput PCR primer design & thermodynamic analysis engine with multi-core discovery.**

PrimerForge is a Python-based bioinformatics pipeline that evaluates manually designed PCR primers and executes a parallelized sliding-window discovery algorithm to identify the **Top 10 optimal primer pairs** for any target gene sequence. Powered by `primer3-py`, it combines strict thermodynamic profiling, 3'-end integrity checks, and multi-core processing to generate publication-ready HTML, TXT, FASTA, and CSV reports.

---

## ✨ Key Features

- **🔍 Exhaustive Manual Primer Evaluation**
  - Calculates melting temperature ($T_m$), GC content, hairpins, homodimers, and heterodimers.
  - Maps exact genomic coordinates, strand orientation (Sense / Anti-Sense), and expected amplicon sizes.
- **🚀 Multi-Core De Novo Primer Discovery**
  - Scans the entire target gene using a sliding-window algorithm and pre-filters pairs by target amplicon size.
  - Leverages `ProcessPoolExecutor` across all available CPU cores with low-RAM chunking and real-time ETA tracking to rank candidate pairs.
- **🎯 Advanced 3'-End Integrity & Stability**
  - Computes terminal pentamer thermodynamic stability ($\Delta G$ of the last 5 bases).
  - Penalizes unfavorable 3'-end motifs including terminal `T`, heavy GC clamps ($\ge 3$ consecutive G/C), 3'-end poly-X runs, and 3'-end cross-dimer complementarity.
- **📊 High-Fidelity Sequence Profiling**
  - Evaluates sequence linguistic complexity, dinucleotide repeats (e.g., `ATATAT`), poly-X runs, and internal palindromes.
  - Cross-references primer coordinates against custom exon boundaries to identify splice-junction-spanning candidates for RT-qPCR.
- **🧪 Automated PCR Protocol Generation**
  - Recommends optimal and conservative annealing temperatures ($T_a$) alongside a ready-to-use PCR cycling protocol.
- **📁 Multi-Format Reporting**
  - **Interactive HTML Master Report:** Visual color-coded gene sequence map, secondary structure ASCII diagrams, Top 10 summary table, and a **Deep Dive** breakdown of the Top 4 discovered pairs with zoomed amplicon maps.
  - **Text Report (`.txt`):** Clean, penalty-sorted Top 10 primer pairs report.
  - **FASTA & CSV Exports:** Ready for Primer-BLAST, oligo ordering (e.g., IDT), or downstream Excel/R analysis.

---

## 🛠️ Installation

### Prerequisites
- Python 3.8 or higher

### Setup
1. Clone the repository:
   ```bash
   git clone https://github.com/yourusername/PrimerForge.git
   cd PrimerForge
   ```

2. Install the required dependency (`primer3-py`):
   ```bash
   pip install primer3-py
   ```

---

## ⚙️ Configuration & Usage

1. Open the script and update the `CONFIG` dictionary with your input FASTA file path, output directory, and optional manual primers:

   ```python
   CONFIG = {
       "gene_file": r"path/to/your/gene.fasta",
       "primers": {
           "Fwd_Manual": "AGCAATACAGATCCATGGGA",
           "Rev_Manual": "TGAAGCACCTCATTCATCATCC",
       },
       "output_dir": r"path/to/output_folder",
       "exon_boundaries": [],  # Optional: e.g., [245, 489, 732]
       ...
   }
   ```

2. Adjust thermodynamic conditions (`mv_conc`, `dv_conc`, `dntp_conc`, `dna_conc`), discovery rules (`min_len`, `max_len`, `min_product_size`, `max_product_size`), or scoring weights in `CONFIG` as needed.

3. Run the engine:
   ```bash
   python "primer ver 8 (1).py"
   ```

---

## 📂 Generated Outputs

After execution, the following files are saved to your configured `output_dir`:

| File | Description |
| :--- | :--- |
| `Merged_Master_Report.html` | Interactive visual report with gene mapping, secondary structures, Top 10 table, and Top 4 Deep Dive. |
| `Top10_Best_Primers_Report.txt` | Plain-text summary of the Top 10 discovered primer pairs ranked by penalty score. |
| `Manual_Primers_Export.fasta` | Standardized FASTA export of evaluated manual primers. |
| `Master_Primers_Data.csv` | Tabular dataset of primer metrics for Excel, Python, or R analysis. |

---

## 📜 License

This project is open-source and available under the [MIT License](LICENSE).
