# ISpy Insertion Sequence Mapping Tool

This Python script identifies insertion sequence (IS) locations across multiple bacterial genomes and maps their relative positions to a reference genome. It supports both complete and draft assemblies. It was designed to work with ISAba1 (1180 bp, 9 bp TSD), but is adaptable to other IS elements.

---

## 🧪 Features

- Input: Multi-FASTA query genomes (in a folder), IS sequence FASTA, and a reference genome.
- Flank-based mapping using BLASTN
- Handles full and partial IS insertions (e.g., at contig edges)
- Groups nearby hits within 100 bp (for biological consistency)
- Generates:
  - CSV and optional Excel summary matrix
  - Scatterplot of insertion sites (color-coded by shared/unique)
  - Heatmap of presence/absence
- Verbose progress reporting

---

## 🧬 Usage

```bash
python ISpy.py \
  --reference ref.fasta \
  --genomes path/to/genome_folder \
  --is_fasta ISAba1.fasta \
  --output results_directory \
  [--excel]
```

### Arguments

| Argument     | Description                                      |
|--------------|--------------------------------------------------|
| `--reference`| Reference genome (FASTA)                         |
| `--genomes`  | Folder containing query genome FASTA files       |
| `--is_fasta` | FASTA file of the IS element (e.g. ISAba1)       |
| `--output`   | Output directory (created if not exists)         |
| `--excel`    | Optional: Save Excel summary with formatting     |

---

## 📤 Output Files

| File                          | Description                                   |
|-------------------------------|-----------------------------------------------|
| `isa_mapping_results.csv`     | Raw flank mapping results                    |
| `summary_matrix.csv`          | Presence/absence matrix (1 = IS present)      |
| `summary_matrix.xlsx`         | (Optional) Excel version with red highlights  |
| `is_positions_plot.png`       | Scatterplot of IS locations                   |
| `is_summary_heatmap.png`      | Heatmap of genome vs IS positions             |

---

## 📚 Requirements

- Python ≥ 3.8
- Biopython
- pandas
- matplotlib
- seaborn
- BLASTN in PATH

Install with:

```bash
pip install biopython pandas matplotlib seaborn
```

---

## 🧠 Notes

- Works with both complete and draft genomes.
- Automatically merges hits within 100 bp to correct for edge-based partial insertions.
- Excel output is optional via `--excel`.

---

## 👤 Author

Developed by Dr Christopher Harmer, The University of Sydney.  
For questions or bug reports, contact christopher.harmer@sydney.edu.au or https://github.com/charmer-git/ISpy.
