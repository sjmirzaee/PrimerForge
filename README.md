# 🧬 Primer Design & Analysis Script

A single-file Python script that **(1)** analyzes manually supplied primers against a gene sequence and **(2)** scans the same gene sequence for candidate primer pairs, scores them with a penalty system, and reports the 10 pairs with the lowest penalty. Thermodynamic values (Tm, hairpin, homodimer, heterodimer) are calculated with [primer3-py](https://pypi.org/project/primer3-py/).

> ⚠️ **Scope note:** the script works only on the sequence in the FASTA file you give it. It does **not** check off-target binding or specificity (no BLAST step). Candidate primers should be checked separately (e.g. NCBI Primer-BLAST) before ordering.

---

## 📦 Requirements

- 🐍 Python 3
- 🧪 `primer3-py`

```bash
pip install primer3-py
```

Everything else used is from the standard library.

---

## ⚙️ Configuration

All settings are in the `CONFIG` dictionary at the top of the script.

| Key | Meaning |
|---|---|
| `gene_file` | Path to a FASTA file with the gene sequence. All lines not starting with `>` are joined and upper-cased. |
| `primers` | Dictionary `{name: sequence}` of manual primers to analyze. |
| `output_dir` | Output folder (created if missing). |
| `filename`, `top10_filename`, `fasta_filename`, `csv_filename` | Output file names. |
| `exon_boundaries` | List of positions used for the exon-junction check (empty by default). |
| `thermo` | Salt/oligo conditions: Na+ 50 mM, Mg2+ 1.5 mM, dNTP 0.2 mM, primer 250 nM, reference temperature 37 °C. |
| `warn_strict` / `warn_weak` | dG thresholds (-3.0 / -1.0 kcal/mol) that only control the colour/badge in the HTML report. |
| `discovery` | `min_len` 20, `max_len` 22, `min_product_size` 80, `max_product_size` 160, `max_poly_x` 4, `max_dinuc_repeat` 3, `min_complexity` 0.6, `min_gc` 40, `max_gc` 60, `min_tm` 55, `max_tm` 65. |
| `scoring_weights` | Weights used by the penalty system (see below). |

> 💡 The default `gene_file`, `output_dir` and example primers in the script are Windows paths/sequences from the author's own project: **change them before running.**

---

## 🚀 Usage

1. Edit `CONFIG` (gene file, output folder, manual primers).
2. Run:

```bash
python primer_design.py
```

(Save the script under any name you like.) The multi-process scoring uses `ProcessPoolExecutor` with `os.cpu_count()` workers; the entry point is guarded by `if __name__ == "__main__"`, which is required on Windows.

While running, the console shows the number of sense/anti-sense candidates found, the number of pairs left after the product-size filter, and a progress line with percentage, elapsed time and ETA.

---

## 🔬 What the script does

### 1. 🔍 Manual primer analysis

For each primer in `CONFIG["primers"]`:

- **📍 Location in gene:** exact string search for the primer (reported as `Sense: start-end`, 1-based) and, if not found, for its reverse complement (`Anti-Sense: start-end`). If neither is found it reports `Not Found`.
- **🌡️ Tm** (primer3 `calc_tm`) and **GC %**
- **➰ Hairpin** and **homodimer**: dG, Tm and ASCII structure (primer3)
- **⚓ GC clamp:** true if at least one of the last two bases is G/C
- **🔁 Max poly-X run** (longest single-nucleotide run)
- **🎯 3'-end stability:** dG of the last 5 bases against their exact reverse complement
- **🔎 3'-end analysis:** whether the primer ends in T, the number of consecutive G/C at the 3' end, and the longest single-nucleotide run in the last 5 bases
- **🔢 Dinucleotide repeat** count (e.g. `ATATAT` = 3)
- **🧩 Sequence complexity:** ratio of unique k-mers (k = 1–4) to the maximum possible
- **🪞 Internal palindrome:** any substring of ≥ 6 nt equal to its own reverse complement
- **✂️ Exon junction:** true if any value in `exon_boundaries` lies strictly between the primer's 0-based start and end coordinates

For every pair of manual primers (all combinations):

- **🔗 Heterodimer** dG, Tm and structure
- **📏 Product size** — only when one primer maps to the sense strand and the other to the anti-sense strand, and the anti-sense end lies after the sense start; computed as `antisense_end - sense_start`. Otherwise `N/A (Check Strands)`.
- **⚡ 3'-end cross-dimer:** number of consecutive matching bases between the last 7 nt of one primer and the reverse complement of the last 7 nt of the other (counted from the last base inward), plus the primer3 heterodimer dG of the two 7-nt ends.
- **🌡️ Annealing temperature:** `Ta = Tm_min − 5` (the lower of the two primer Tm values minus 5 °C), rounded to 0.1 °C. It is shown in the reports (HTML sections 3, 7, 8 and the text report) together with a cycling string built from it:
  `95°C 3min | 35x[95°C 30s → Ta 30s → 72°C 30s] | 72°C 5min`
  This is a starting point only; the optimum should be confirmed experimentally (e.g. a gradient PCR).

### 2. 🧭 Primer discovery (sliding window)

1. Every window of length 20–22 nt along the gene is taken as a candidate sense primer. Windows are kept only if GC and Tm fall inside the ranges set in `CONFIG["discovery"]` (`min_gc`/`max_gc`, default 40–60 %; `min_tm`/`max_tm`, default 55–65 °C).
2. For each kept window, the reverse complement of the same window is added as an anti-sense candidate (so anti-sense candidates are the reverse complements of the same positions that passed the filters).
3. Pairs (sense, anti-sense) are pre-filtered to those with product size `anti-sense end − sense start` between `min_product_size` and `max_product_size` (80–160 bp by default).
4. Remaining pairs are scored in parallel in chunks. Pairs that receive the disqualification score (9999, see below) are discarded and never enter the ranking; after each chunk only the 10 lowest-penalty remaining pairs are kept. When scoring finishes, the console prints how many pairs were disqualified.

### 3. ⚖️ Penalty scoring (lower is better)

**🚫 Immediate disqualification (score 9999, pair is excluded from the results)** — thresholds are hard-coded in the scoring functions:

- primer hairpin dG < −3.0 kcal/mol
- primer homodimer dG < −4.0 kcal/mol
- pair heterodimer dG < −4.5 kcal/mol
- pair 3'-end (last 7 nt) dimer dG < −3.5 kcal/mol

**📉 Penalties added otherwise:**

- Deviation of Tm from 60 °C (weight 1.5) and of GC from 50 % (weight 0.5)
- Hairpin (3.0) and homodimer (3.0) dG magnitude when negative
- No GC clamp at the 3' end (5.0); 3 or more consecutive G/C at the 3' end → `(n − 2) × 12.0`
- Poly-X longer than `max_poly_x` (4.0 per extra base); run of ≥ 3 in the last 5 bases (10.0)
- Primer ends in T (5.0)
- 3'-end stability outside −9 to −5 kcal/mol → `|dG + 7| × 2`
- Dinucleotide repeat above `max_dinuc_repeat` (4.0 per extra repeat)
- Complexity below `min_complexity` (8.0)
- Internal palindrome (6.0)
- Pair: Tm difference (2.0 per °C), heterodimer dG magnitude (4.0), 3'-end contiguous match of ≥ 2 bases → `2^n × 15.0`, 3'-end dimer dG below −3.0 → `|dG| × 10.0`

The pair's total penalty is the sum of both primers' penalties plus the pair terms.

---

## 📁 Output files

All files are written to `output_dir`.

| File | Content |
|---|---|
| 🌐 `Merged_Master_Report.html` | HTML report (see sections below). Always written. |
| 📄 `Top10_Best_Primers_Report.txt` | Ranked text report of the discovered pairs. Written only if at least one valid pair was found (an older file with the same name in the folder is left untouched otherwise). |
| 🧬 `Manual_Primers_Export.fasta` | Manual primers; header = `name \| Tm=… \| GC=…%`. |
| 📊 `Master_Primers_Data.csv` | Manual primers: `name, seq, len, tm, gc, hp_dg, hm_dg, gc_clamp, poly_x, loc_desc, stability_3prime, complexity`. |

The console also prints a table of the top-10 pairs (rank, forward sequence, reverse sequence, product size, score).

**🌐 HTML report sections**

1. Gene sequence map (manual primers highlighted: yellow = sense, blue = anti-sense)
2. Properties of the manual primers
3. Pair summary and PCR conditions (manual primers)
4. Hairpin structures
5. Self-dimer structures
6. Cross-dimer structures
7. Top 10 discovered pairs (sequences, Tm, GC, 3' dG, complexity, product size, Ta, heterodimer dG, total penalty)
8. Detailed analysis of the top 4 discovered pairs (zoomed amplicon map with 30 bp flanks, PCR conditions, heterodimer, and hairpin/homodimer of each primer)

**📄 Text report** (per pair): rank, penalty, product size, Ta and cycling string, heterodimer dG, 3'-end dimer bases, and for each primer its location, exon-junction flag, length, Tm, GC, 3'-end info, complexity, GC clamp, poly-X, dinucleotide repeats, hairpin/homodimer dG and palindrome flag.

---

## ⚠️ Known limitations / behaviour to be aware of

- **No specificity check.** Only the given sequence is analyzed.
- If fewer than 10 pairs survive the disqualification rules, fewer than 10 are reported. If none survive, the console prints a warning, no text report is written, and the HTML report is generated without sections 7 and 8.
- The exon-junction flag is shown only in the text report, not in the HTML or CSV, and `exon_boundaries` values are compared directly with the script's 0-based coordinates.
- The product size of a manual pair is available only if both primers are found in the gene file with opposite strands.
- If a primer sequence occurs more than once in the gene, only the first occurrence is used.
- Disqualification thresholds (hairpin −3.0, homodimer −4.0, heterodimer −4.5, 3'-end dimer −3.5 kcal/mol) and the 3'-end stability window (−9 to −5 kcal/mol) are hard-coded in the scoring functions, not in `CONFIG`.
- Large genes with many candidates can take a long time because every pair remaining after the product-size filter goes through primer3 dimer calculations.


## Contact me
**if any questions occurred, feel free to email me**
- sj.mirzaee2001@gmail.com
