# Project Progress: Structure Evaluation Pipeline (Meeting 4)

This document explains in simple English what was added in the new evaluation stage of our **Protein Structure Prediction (PSP)** project.

---

## 1. Goal of This Stage

In previous stages, our team:
1. **Split the dataset** (`train` / `eval` / `test`) without data leakage and downloaded experimental **PDB** structures as well as **AlphaFold DB (AFDB)** models (`prepare_splits.py`).
2. **Prepared input FASTA sequences** (`prepare_fasta.py`) and built a **baseline dummy predictor** (`dummy_predictor.py`) that outputs random 3D C-alpha (`CA`) coordinates in `.pdb` format.

In this stage, we built a complete **evaluation pipeline** that compares predicted 3D protein models against ground-truth reference structures (from both PDB and AFDB) using standard bioinformatics tools, and exports four structural quality metrics to a CSV file:

```text
proteinID,RMSD,TM_score,GDT_TS,lDDT
```

---

## 2. What Do the Four Metrics Measure?

| Metric | Tool Used | Range | Simple Explanation |
| --- | --- | --- | --- |
| **RMSD** | [TM-score](https://zhanggroup.org/TM-score/) | `[0, ∞)` Å *(lower is better)* | **Root-Mean-Square Deviation**: average distance (in Ångströms) between matched C-alpha atoms after optimal 3D rigid-body superposition. Sensitive to local outliers and domain shifts. |
| **TM_score** | [TM-score](https://zhanggroup.org/TM-score/) | `(0, 1]` *(higher is better)* | **Template Modeling score**: measures global fold similarity normalized by reference length. Values `< 0.17` correspond to random unrelated structures; values `> 0.5` mean the same overall 3D fold. |
| **GDT_TS** | [TM-score](https://zhanggroup.org/TM-score/) | `[0, 1]` *(higher is better)* | **Global Distance Test – Total Score**: average fraction of reference residues that can be superposed within `1 Å`, `2 Å`, `4 Å`, and `8 Å` distance cutoffs. |
| **lDDT** | [OpenStructure](https://openstructure.org/) (`CA`-only) | `[0, 1]` *(higher is better)* | **Local Distance Difference Test (C-alpha only)**: a superposition-free score checking how well local pairwise distances (`< 15 Å`) between C-alpha atoms are preserved within `0.5 Å`, `1 Å`, `2 Å`, and `4 Å` tolerances. |

---

## 3. New Files Added to the Repository

- **`prepare_references.py`** — Prepares clean, standardized ground-truth reference `.pdb` files (`data/references/<split>/<proteinID>.pdb`) from raw PDB and AlphaFold `.cif` files.
- **`evaluate_predictions.py`** — Runs **TM-score** and **OpenStructure** on predicted vs. reference structures, extracts all four metrics, prints summary statistics, and saves `results/<split>_metrics.csv`.
- **`setup_eval_tools_wsl.sh`** — One-command helper script that installs official **TM-score** (`TMscore.cpp`) and **OpenStructure** (`bioconda::openstructure`) on Linux or inside WSL (Ubuntu) on Windows.
- **`results/test_metrics.csv` & `results/eval_metrics.csv`** — Generated evaluation results for the `test` split (500 experimental PDB structures) and `eval` split (500 mixed PDB + AFDB structures).

We also made `dummy_predictor.py` more flexible by adding optional command-line flags (`--fasta`, `--output-dir`, `--limit`, `--overwrite`) and a built-in FASTA reader fallback when `scikit-bio` is not installed, while keeping 100% compatibility with existing settings.

---

## 4. How We Solved Real-World Structure Alignment Issues

Comparing raw `.cif` files from PDB against predicted `.pdb` files requires careful preprocessing. During data inspection on our 500 `test` PDB structures, we found:
- **82.8% (414 / 500)** of PDB chains did not start author residue numbering (`auth_seq_id`) at `1` (51 structures even had negative or zero author residue numbers, and 3 had insertion codes).
- **75.0% (375 / 500)** contained `HETATM` records (water molecules, ions, ligands, or modified amino acids such as `MSE`, `SEP`, `TPO`, or 5-letter chemical codes).
- **31.0% (155 / 500)** contained alternate atom conformations (`altloc` `A`/`B`).

To make evaluation accurate and bug-free, `prepare_references.py` performs the following steps:
1. **Single chain & first model selection:** Uses the exact polymer chain extracted in Meeting 2 (`chains/<split>/<ID>.cif`) for PDB entries (first NMR model only) and chain `A` for AFDB models.
2. **Canonical sequence numbering (`1..N`):** Uses `_atom_site.label_seq_id` from the mmCIF table, which maps every resolved crystal residue directly to its exact `1..N` position in the canonical FASTA sequence (`fasta/<split>.fasta`). Missing crystal residues naturally remain absent (not predicted/penalized falsely), while full reference lengths (including proteins longer than `MAX_LENGTH = 1024`) are preserved so `TM-score`, `GDT_TS`, and `lDDT` normalize properly by the true reference structure.
3. **Standard residue names & single `CA` per residue:** Keeps only primary conformations (`altloc` `.`/`A`), ignores non-polymer `HETATM` waters/ligands, and maps modified polymer residues to canonical 3-letter PDB names (`ALA`..`TYR`, or `UNK` for `X`).
4. **CA-only OpenStructure integration:** Because our baseline predictor outputs `CA`-only `.pdb` files (without `N`, `C`, `O` peptide bond atoms), `evaluate_predictions.py` calls OpenStructure's `ost.mol.alg.lddt.lDDTScorer(reference, bb_only=True)` engine, which evaluates exclusively `CA` atoms for proteins (`bb_only=True`).

---

## 5. Cross-Platform Execution (Linux, macOS, and Windows via WSL)

**OpenStructure** does not publish native Windows (`win-64`) packages — it officially runs on Linux/macOS (via Bioconda) or on Windows through **WSL2** / Docker.

To keep the workflow seamless for everyone in the team:
- You still keep all files on Windows and run Python normally on Windows:
  ```bash
  python evaluate_predictions.py --split test
  ```
- Under the hood, `evaluate_predictions.py` automatically detects the operating system:
  - On **Linux / macOS**, it runs `TMscore` and `OpenStructure` directly.
  - On **Windows**, it automatically calls `TMscore` and `OpenStructure` inside **WSL (Ubuntu)** in a single fast batch call and writes the final CSV back to `results/`.

---

## 6. How to Run the New Pipeline

1. *(One-time setup on Windows PowerShell)* Install `TM-score` and `OpenStructure` inside WSL:
   ```bash
   wsl bash setup_eval_tools_wsl.sh
   ```
   *(On Linux, run `bash setup_eval_tools_wsl.sh`.)*

2. Run the full evaluation (automatically prepares missing dummy predictions and reference `.pdb` files if needed):
   ```bash
   python evaluate_predictions.py --split test
   python evaluate_predictions.py --split eval
   ```

3. Check the generated CSV results:
   - `results/test_metrics.csv`
   - `results/eval_metrics.csv`

---

## 7. Baseline Results for the Dummy Predictor (`SEED = 42`)

We evaluated the random `DummyPredictor` across all 500 proteins in the `test` split (100% experimental PDB structures) and all 500 proteins in the `eval` split (35 PDB + 465 AlphaFold DB structures):

| Split | Proteins | Mean / Median RMSD (Å) | Mean / Median TM_score | Mean / Median GDT_TS | Mean / Median CA-lDDT |
| --- | ---: | ---: | ---: | ---: | ---: |
| `test` (`results/test_metrics.csv`) | 500 | 25.1687 / 24.3670 | 0.1078 / 0.1111 | 0.0482 / 0.0415 | 0.0861 / 0.0886 |
| `eval` (`results/eval_metrics.csv`) | 500 | 31.0219 / 27.8130 | 0.1092 / 0.1139 | 0.0344 / 0.0302 | 0.0864 / 0.0884 |

### Why Do These Numbers Make Sense?
- **High RMSD (`~25–31 Å`):** The dummy model samples random Gaussian 3D coordinates, so atoms are far from true folded positions.
- **`TM_score < 0.17` (`~0.11`):** According to Zhang & Skolnick (2004), `TM-score` values between `0.0` and `0.17` indicate random structural similarity (whereas `> 0.5` indicates the same protein fold). Every single dummy prediction scored `< 0.15`.
- **Low `GDT_TS` (`~0.03–0.05`) and `lDDT` (`~0.09`):** Almost no residue pairs or local C-alpha neighbor distances match true protein geometry by chance.

These CSV files now serve as our official **random baseline** for comparing real trained models in the next stages of the project.

