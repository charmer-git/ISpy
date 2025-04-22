import os
import argparse
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import SeqIO
from Bio.Blast.Applications import NcbiblastnCommandline
import xlsxwriter

FLANK_SIZE = 100


# Run BLASTN between a query and subject, writing tabular output to file
def run_blast(query_fasta, subject_fasta, out_file):
    blastn_cline = NcbiblastnCommandline(
        query=query_fasta,
        subject=subject_fasta,
        outfmt=6,
        out=out_file,
        perc_identity=98
    )
    stdout, stderr = blastn_cline()

# Extract left/right flanking sequences around full or partial IS hits
def extract_flanks(query_genome, is_fasta, tmp_dir):
    flanks = []
    genome_basename = os.path.basename(query_genome)
    contigs = SeqIO.to_dict(SeqIO.parse(query_genome, "fasta"))
    is_record = next(SeqIO.parse(is_fasta, "fasta"))
    genome_tmp = os.path.join(tmp_dir, f"{genome_basename}_tmp.fasta")
    SeqIO.write(contigs.values(), genome_tmp, "fasta")
    blast_output = os.path.join(tmp_dir, f"{genome_basename}_is_hits.txt")
    run_blast(is_fasta, genome_tmp, blast_output)

    with open(blast_output) as f:
        for line in f:
            fields = line.strip().split("\t")
            sstart, send = int(fields[8]), int(fields[9])
            contig_id = fields[1]
            aln_len = abs(int(fields[3]))
            strand = '+' if sstart < send else '-'
            contig_seq = contigs[contig_id].seq
            contig_len = len(contig_seq)
            start = min(sstart, send)
            end = max(sstart, send)
            if aln_len >= 1100:
                left_start = max(0, start - FLANK_SIZE)
                right_end = min(contig_len, end + FLANK_SIZE)
                left_flank = contig_seq[left_start:start]
                right_flank = contig_seq[end:end + FLANK_SIZE]
                flanks.append({
                    'genome': genome_basename,
                    'contig': contig_id,
                    'strand': strand,
                    'left_flank': left_flank,
                    'right_flank': right_flank,
                    'hit_type': 'full'
                })
            elif aln_len >= 50:
                if strand == '+':
                    flank_seq = contig_seq[end:end + FLANK_SIZE] if start <= FLANK_SIZE else contig_seq[max(0, start - FLANK_SIZE):start]
                else:
                    flank_seq = contig_seq[max(0, start - FLANK_SIZE):start].reverse_complement() if end + FLANK_SIZE >= contig_len else contig_seq[end:end + FLANK_SIZE].reverse_complement()
                flanks.append({
                    'genome': genome_basename,
                    'contig': contig_id,
                    'strand': strand,
                    'left_flank': flank_seq,
                    'right_flank': '',
                    'hit_type': 'partial'
                })
    return flanks

# Write all left flanks to a single FASTA file for reference mapping
def write_flanks_to_fasta(flanks, tmp_dir):
    flank_fasta = os.path.join(tmp_dir, "all_flanks.fasta")
    with open(flank_fasta, "w") as f:
        for i, flank in enumerate(flanks):
            f.write(f">L_{i}_{flank['genome']}_{flank['contig']}\n{flank['left_flank']}\n")
    return flank_fasta

# Map all flanks to reference using BLAST, extract insertion coordinates
def map_flanks_to_reference(flank_fasta, reference, tmp_dir):
    blast_out = os.path.join(tmp_dir, "flank_hits.txt")
    run_blast(flank_fasta, reference, blast_out)
    hits = []
    with open(blast_out) as f:
        for line in f:
            fields = line.strip().split("\t")
            qid = fields[0]
            sid = fields[1]
            sstart = int(fields[8])
            send = int(fields[9])
            q_parts = qid.split("_")
            flank_type = q_parts[0]
            genome_name = "_".join(q_parts[1:-1])
            direction = '+' if sstart < send else '-'

            if flank_type == 'L':
                insertion_site = send if direction == '+' else sstart + 1
            else:
                continue

            hits.append({
                'query': genome_name,
                'contig': sid,
                'flank_type': flank_type,
                'insertion_site': insertion_site,
                'strand': direction
            })
    return hits

# Merge insertion sites that fall within a given window (default: 100 bp)
def group_sites_within_window(hits_df, window=100):
    sites = sorted(hits_df['insertion_site'].unique())
    groups = []
    current = [sites[0]]
    for pos in sites[1:]:
        if pos - current[-1] <= window:
            current.append(pos)
        else:
            groups.append(current)
            current = [pos]
    groups.append(current)
    site_map = {p: min(g) for g in groups for p in g}
    hits_df['grouped_site'] = hits_df['insertion_site'].map(site_map)
    return hits_df

# Extract clean genome name from input FASTA ID or filename
def extract_genome_name(q):
    q = q.split("_", 1)[-1]  # remove numeric prefix if present
    q = q.split(".fasta")[0]  # remove .fasta and anything after
    return q

# Generate a binary matrix of IS presence/absence, optionally with Excel output
def create_summary_matrix(hits_df, output_csv, write_excel=False):
    hits_df['genome'] = hits_df['query'].apply(extract_genome_name)
    hits_df['coord'] = hits_df['grouped_site']
    matrix = pd.crosstab(hits_df['genome'], hits_df['coord'])
    matrix[matrix > 1] = 1
    matrix = matrix.groupby(matrix.index).max()
    matrix['Total_Insertions'] = matrix.sum(axis=1)
    matrix.loc['Total_Genomes'] = matrix.sum(numeric_only=True, axis=0)
    numeric_cols = sorted(c for c in matrix.columns if isinstance(c, int))
    other_cols = [c for c in matrix.columns if c not in numeric_cols]
    matrix = matrix[numeric_cols + other_cols]
    matrix.to_csv(output_csv)

    if write_excel:
        excel_path = output_csv.replace(".csv", ".xlsx")
        with pd.ExcelWriter(excel_path, engine='xlsxwriter') as writer:
            matrix.to_excel(writer, sheet_name='IS_Summary')
            workbook = writer.book
            worksheet = writer.sheets['IS_Summary']
            format_present = workbook.add_format({'bg_color': '#FF9999'})
            worksheet.conditional_format(1, 1, len(matrix.index), len(matrix.columns), {
                'type': 'cell',
                'criteria': '==',
                'value': 1,
                'format': format_present
            })
    return matrix

# Create visual plots: red/blue/grey scatter and a presence/absence heatmap
def plot_insertions(matrix, output_png):
    presence = matrix.drop(index='Total_Genomes', errors='ignore').drop(columns='Total_Insertions', errors='ignore')
    presence[presence > 1] = 1
    coords = list(map(int, presence.columns))
    genomes = presence.index.tolist()

    # Scatter plot
    fig, ax = plt.subplots(figsize=(12, 0.5 + 0.4 * len(genomes)))
    for i, genome in enumerate(genomes):
        shared_with_ref, shared_other, unique = [], [], []
        for j, coord in enumerate(coords):
            if presence.iloc[i, j] == 1:
                col_sum = presence.iloc[:, j].sum()
                if 'REFERENCE' in genome and col_sum > 1:
                    shared_with_ref.append(j)
                elif col_sum > 1:
                    shared_other.append(j)
                else:
                    unique.append(j)
        ax.scatter(shared_with_ref, [i]*len(shared_with_ref), color='red', marker='s')
        ax.scatter(shared_other, [i]*len(shared_other), color='blue', marker='s')
        ax.scatter(unique, [i]*len(unique), color='grey', marker='s')
    ax.set_yticks(range(len(genomes)))
    ax.set_yticklabels(genomes)
    ax.set_xticks([])
    ax.set_xlabel("Reference Genome Coordinate")
    ax.set_title("ISAba1 Insertion Sites by Genome (Grouped within 2 bp)")
    plt.tight_layout()
    plt.savefig(output_png, dpi=300)
    plt.close()

    # Heatmap
    heatmap_output = output_png.replace("is_positions_plot.png", "is_summary_heatmap.png")
    plt.figure(figsize=(12, 0.5 + 0.4 * len(genomes)))
    sns.heatmap(presence, cmap=[[1, 1, 1], [1, 0, 0]], cbar=False, linewidths=0.5, linecolor='black')
    plt.xlabel("Reference Genome Coordinate")
    plt.ylabel("Genome")
    plt.yticks(rotation=0)
    plt.title("ISAba1 Presence/Absence Heatmap")
    plt.tight_layout()
    plt.savefig(heatmap_output, dpi=300)
    plt.close()

# Main execution function
# Handles CLI input, processing genomes, mapping insertions, and generating outputs
def main():
    print("[INFO] Welcome to ISpy 🕵️‍♂   ️🧬, a program for mapping insertion sequence locations across multiple bacterial genomes")
    print("[INFO] Starting IS mapping...")
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", required=True)
    parser.add_argument("--genomes", required=True, help="Path to folder of genome FASTA files")
    parser.add_argument("--is_fasta", required=True)
    parser.add_argument("--output", default="output")
    parser.add_argument("--excel", action="store_true", help="Enable Excel output")
    args = parser.parse_args()

    os.makedirs(args.output, exist_ok=True)
    tmp_dir = os.path.join(args.output, "tmp")
    os.makedirs(tmp_dir, exist_ok=True)

    all_flanks = []
    # Collect genome files from the specified directory
    genome_files = [os.path.join(args.genomes, f) for f in os.listdir(args.genomes) if f.endswith('.fasta') or f.endswith('.fa')]
    print(f"[INFO] Extracting flanks from {len(genome_files)} genome files...")
    # Extract IS flanks from each genome
    for genome in genome_files:
        all_flanks.extend(extract_flanks(genome, args.is_fasta, tmp_dir))
    print("[INFO] Writing flanks to temporary FASTA file...")
    # Write all extracted flanks to a combined FASTA for BLAST search
    flank_fasta = write_flanks_to_fasta(all_flanks, tmp_dir)
    print("[INFO] Mapping flanks to reference genome...")
    # Use BLAST to map IS flanks to the reference genome
    hits = map_flanks_to_reference(flank_fasta, args.reference, tmp_dir)

    print("[INFO] Grouping nearby insertion sites...")
    hits_df = pd.DataFrame(hits)
    # Group nearby insertion sites (e.g., draft genome offsets) into unified positions
    hits_df = group_sites_within_window(hits_df, window=100)

    print("[INFO] Writing insertion mapping results to CSV...")
    # Save all raw insertion mapping results
    hits_df.to_csv(os.path.join(args.output, "isa_mapping_results.csv"), index=False)
    print("[INFO] Creating summary matrix (CSV/Excel)...")
    # Generate summary matrix (presence/absence table) and optionally Excel
    summary = create_summary_matrix(hits_df, os.path.join(args.output, "summary_matrix.csv"), write_excel=args.excel)
    print("[INFO] Generating plots...")
    # Generate visual plots (scatter and heatmap) of IS locations
    plot_insertions(summary, os.path.join(args.output, "is_positions_plot.png"))
    print("✔️ Mapping complete. Outputs saved to:", args.output)
    print("Thanks for using ISpy 🫡")

if __name__ == "__main__":
    main()
