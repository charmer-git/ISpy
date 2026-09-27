# ISpy: Insertion Sequence Mapping from Genome Assemblies

ISpy finds insertion sequence (IS) elements in a collection of bacterial genome assemblies, places each insertion on a common reference genome, and reports which insertion sites are shared between genomes and which are unique.

It is an assembly-based adaptation of [ISMapper](https://github.com/jhawkey/IS_mapper) (Hawkey et al., 2015), which does the same job from short-read data. ISpy takes complete or draft assemblies (FASTA) instead of reads. It was built for ISAba1 (1,180 bp, 9 bp target site duplication) in *Acinetobacter baumannii*, and works with other IS elements by changing the settings (see [Using other IS elements](#using-other-is-elements)).

ISpy can be run from the command line (`ISpy.py`) or through a web interface built with Streamlit (`ISpy_streamlit.py`).

---

## How it works

1. **Find the IS in each query genome.** The IS sequence is searched against every contig of each query assembly with BLASTN (default ≥98% identity; hits shorter than 50 bp are ignored). The exact boundaries of each IS copy are taken from the alignment, extended by a few bases where the alignment stops just short of the IS end.
2. **Extract flanking sequences.** For every IS end present in the contig, the adjacent genomic sequence (default 100 bp) is taken.
   - *Full-length copies* (both IS ends present) give two flanks, one on each side.
   - *Partial copies* (one IS end missing, usually because a draft assembly is broken inside the IS) give one flank, on the side still joined to genomic sequence.
3. **Place each flank on the reference.** All flanks are searched against the reference genome with BLASTN. The best-scoring hit for each flank is kept, provided it reaches the end of the flank next to the IS. That end gives the reference coordinate of the insertion.
4. **Convert to a single coordinate per insertion.** Each insertion is reported as the **last reference base before the IS**, reading the reference in its own orientation. For an insertion with a target site duplication (TSD), this is the last base of the left-hand TSD copy. The same coordinate is produced whichever flank placed the insertion:
   - a left-hand flank gives the coordinate directly;
   - a right-hand flank begins with the TSD, so the TSD length (default 9 bp) is added;
   - if the reference itself has an IS copy at that site, a right-hand flank maps just past the reference copy, so the coordinate is moved back to the base before the reference copy.
   When both flanks of a copy are placed, the left-hand flank is used, and the two are checked against each other.
5. **Call sites.** By default, two genomes share an insertion site only if their insertions map to **exactly the same reference base** (`--window 0`). Optionally, sites within a set distance of each other can be grouped instead (`--window N`).
6. **Summarise.** A genome × insertion-site presence/absence matrix is built, with per-genome and per-site totals, and plotted as a scatter plot and a heatmap. Every input genome gets a row, including genomes with no insertions.

---

## Requirements

- Python ≥ 3.8
- [BLAST+](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html) with `blastn` on your `PATH`
- Python packages: `biopython`, `pandas`, `matplotlib`, `seaborn`, `xlsxwriter`
- For the web app: `streamlit`

```bash
pip install biopython pandas matplotlib seaborn xlsxwriter streamlit
```

ISpy calls `blastn` directly, so it works with current Biopython releases.

---

## Input files

| Input | Description |
|---|---|
| Reference genome | A FASTA file. It may contain several sequences (e.g. a chromosome and plasmids). A complete (closed) genome is recommended. |
| IS sequence | A FASTA file containing the IS element (only the first record is used). |
| Query genomes | A folder of FASTA files (`.fasta`, `.fa`, `.fna` or `.fas`), one assembly per file. Complete or draft (multi-contig) assemblies are both accepted. |

Genome names in the output are the file names without the extension.

**Highlighting the reference:** if you include the reference assembly among the query genomes and its file name contains `REFERENCE`, its shared insertion sites are coloured red in the scatter plot.

---

## Usage

### Command line

```bash
python ISpy.py \
  --reference reference.fasta \
  --genomes path/to/genome_folder \
  --is_fasta ISAba1.fasta \
  --output results \
  --excel
```

| Argument | Default | Description |
|---|---|---|
| `--reference` | required | Reference genome (FASTA) |
| `--genomes` | required | Folder of query genome FASTA files |
| `--is_fasta` | required | IS element sequence (FASTA) |
| `--output` | `output` | Output folder (created if missing) |
| `--excel` | off | Also write a colour-formatted Excel version of the summary matrix |
| `--flank_size` | 100 | Length of flanking sequence taken beside each IS end (bp) |
| `--identity` | 98 | Minimum BLASTN percent identity, for both IS and flank searches |
| `--tsd` | 9 | Target site duplication length of the IS (bp) |
| `--window` | 0 | 0 = sites are shared only at exactly the same reference position. N > 0 = sites within N bp of each other are grouped |

### Web app (Streamlit)

Keep `ISpy.py` and `ISpy_streamlit.py` in the same folder, then run:

```bash
streamlit run ISpy_streamlit.py
```

A browser window will open. Upload the reference genome, the IS FASTA and one or more query genomes, choose the settings (exact positions or a grouping window, flank size, % identity, TSD length), then click **Run Mapping**. The app shows the run log, the summary matrix, the heatmap and the scatter plot, with downloads for the matrix (CSV and Excel) and the full hit table. Uploaded files are processed in a temporary folder that is deleted after the run.

---

## Output files

| File | Description |
|---|---|
| `summary_matrix.csv` | Presence (1) / absence (0) of each insertion site in each genome. Columns are reference coordinates (`contig:position` when the reference has more than one sequence). `Total_Insertions` = sites per genome; `Total_Genomes` = genomes per site |
| `summary_matrix.xlsx` | (with `--excel`) The same matrix with present sites highlighted |
| `isa_mapping_results.csv` | One row per IS copy (see below) |
| `is_positions_plot.png` | Scatter plot of insertion sites per genome, in reference order. Blue = shared with at least one other genome; grey = unique to that genome; red = shared site in the `REFERENCE` genome |
| `is_summary_heatmap.png` | Presence/absence heatmap of genomes × insertion sites |
| `tmp/` | Intermediate files (BLAST outputs, extracted flanks) |

Plots are not made if no insertions are found.

### Columns in `isa_mapping_results.csv`

| Column | Meaning |
|---|---|
| `genome`, `is_contig`, `is_start`, `is_end`, `is_strand` | Where the IS copy is in the query assembly |
| `hit_type` | `full` (both IS ends present) or `partial` (one end missing, usually a contig break inside the IS). A copy split across two contigs appears as two partial rows, which collapse to one site in the matrix |
| `evidence` | Which flanks placed the copy: `both_flanks`, `left_flank_only`, `right_flank_only`, `flanks_disagree` (both placed but at different sites; the left flank was used), or `not_placed` (neither flank maps to the reference) |
| `ref_contig` | Reference sequence the insertion is on |
| `left_flank_pos`, `right_flank_pos` | Raw reference coordinates of the IS-adjacent end of each flank |
| `observed_tsd` | TSD length implied by the two flanks, when both are placed at a site absent from the reference |
| `insertion_site` | The insertion coordinate (last reference base before the IS) |
| `site_called` | The site used in the matrix. Equal to `insertion_site` in exact mode; the first coordinate of the group in window mode |
| `in_reference` | TRUE if the reference genome already has an IS copy at this site |
| `multi_mapped` | TRUE if the flank mapped equally well to more than one place in the reference (e.g. a repeat); each placement is listed |

### Checking the TSD setting

The log reports the TSD lengths observed from copies whose two flanks were both placed, and warns if the most common value differs from `--tsd`. The TSD length only affects insertions placed from the right-hand flank alone, but if it is wrong those insertions will be offset from the same insertion placed from the left-hand flank in other genomes.

---

## Exact positions versus a grouping window

Earlier versions of ISpy grouped sites within 1,300 bp. That was needed because some flanks were converted to coordinates on different sides of the insertion, or on either side of an IS copy already present in the reference. This version converts every flank to the same coordinate, so the same insertion gives the same position in every genome and exact matching is the default.

Exact matching keeps independent insertions separate even when they are only a few bases apart. A small window (e.g. `--window 5`) can be used to absorb occasional disagreements, for example insertions in short repeats where the placement is ambiguous by a few bases. Large windows will merge independent nearby insertions. Grouping chains sites, so a run of sites each within the window of the next is merged into one.

---

## Using other IS elements

Set `--tsd` to the target site duplication length of your IS (use 0 if it makes none). Other settings are in the constants at the top of `ISpy.py`:

| Setting | Constant | Default | Notes |
|---|---|---|---|
| Minimum IS hit length | `MIN_IS_ALIGNMENT` | 50 bp | Shorter hits are ignored |
| IS end tolerance | `END_TOLERANCE` | 10 bp | An alignment reaching within this distance of an IS end counts as having that end |
| Minimum flank | `MIN_FLANK` | 30 bp | IS copies closer than this to a contig end are not placed from that side |
| Flank end tolerance | `ADJ_TOLERANCE` | 10 bp | A flank hit must reach within this distance of the IS-adjacent end |

Plot titles use the name of the IS FASTA record.

---

## Limitations

- Insertions in sequence absent from the reference (e.g. plasmids or genomic islands not in the reference) cannot be placed. They are listed as `not_placed` in `isa_mapping_results.csv`.
- Flanks that map equally well to several places in the reference are counted at each place and flagged `multi_mapped`.
- A copy that is only a fragment of the IS (neither end present) gives no flanks and is not placed.
- If an insertion is accompanied by a deletion or rearrangement, its two flanks map to different places. The copy is flagged `flanks_disagree` and the left-hand flank position is used.

---

## Citation

If you use ISpy, please cite this repository and the original ISMapper paper:

Hawkey J, Hamidian M, Wick RR, Edwards DJ, Billman-Jacobe H, Hall RM, Holt KE. ISMapper: identifying transposase insertion sites in bacterial genomes from short read sequence data. *BMC Genomics*. 2015;16:667.

---

## Author

Dr Christopher Harmer, The University of Sydney
christopher.harmer@sydney.edu.au · https://github.com/charmer-git/ISpy
