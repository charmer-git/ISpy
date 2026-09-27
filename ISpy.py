"""ISpy: map insertion sequence (IS) positions across bacterial genome assemblies.

For every IS copy found in each query assembly, the genomic sequence flanking the
IS is mapped to a reference genome to find the insertion site. Sites are then
compared across genomes to identify shared and unique insertions.

Insertion site convention
-------------------------
Each insertion is reported as a single reference coordinate: the last reference
base before the IS, reading the reference in its own orientation. For an
insertion that creates a target site duplication (TSD), this is the last base of
the TSD copy on the left-hand side of the IS. The same coordinate is produced
whether the site is placed using the left flank, the right flank, or both, and
whether or not the reference genome carries an IS copy at that site, so that
insertions can be compared by exact position.
"""
import argparse
import os
import subprocess
import sys
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from Bio import SeqIO
from Bio.Seq import Seq

# Defaults (the first four can be changed on the command line)
FLANK_SIZE = 100      # bp of genomic sequence taken either side of each IS copy
IDENTITY = 98         # minimum BLASTN percent identity
TSD_LENGTH = 9        # target site duplication length (ISAba1 = 9 bp)
WINDOW = 0            # 0 = exact positions; >0 = group sites within this many bp

MIN_IS_ALIGNMENT = 50  # minimum length of an IS hit in a query genome
END_TOLERANCE = 10     # an IS end counts as present if the hit reaches within this many bp of it
MIN_FLANK = 30         # flanks shorter than this (IS too close to a contig end) are not used
ADJ_TOLERANCE = 10     # a flank hit must reach within this many bp of the IS-adjacent end
KNOWN_TOLERANCE = 5    # distance to a reference IS copy for a site to count as present in the reference

FASTA_EXTENSIONS = (".fasta", ".fa", ".fna", ".fas")
BLAST_FIELDS = ["qseqid", "sseqid", "pident", "length", "qstart", "qend",
                "sstart", "send", "bitscore", "qlen"]


# ---------------------------------------------------------------------------
# BLAST and FASTA helpers
# ---------------------------------------------------------------------------

def run_blast(query_fasta, subject_fasta, out_file, identity):
    """Run BLASTN and return the hits as a list of dicts."""
    cmd = ["blastn", "-query", query_fasta, "-subject", subject_fasta,
           "-perc_identity", str(identity),
           "-outfmt", "6 " + " ".join(BLAST_FIELDS), "-out", out_file]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except FileNotFoundError:
        sys.exit("[ERROR] blastn was not found. Install BLAST+ and make sure blastn is on your PATH.")
    except subprocess.CalledProcessError as e:
        sys.exit(f"[ERROR] blastn failed:\n{e.stderr}")
    hits = []
    with open(out_file) as f:
        for line in f:
            v = line.rstrip("\n").split("\t")
            h = dict(zip(BLAST_FIELDS, v))
            for k in ("length", "qstart", "qend", "sstart", "send", "qlen"):
                h[k] = int(h[k])
            h["pident"] = float(h["pident"])
            h["bitscore"] = float(h["bitscore"])
            hits.append(h)
    return hits


def write_clean_fasta(path, prefix, out_path):
    """Copy a FASTA with simple IDs (BLAST can rewrite complex IDs).

    Returns {clean_id: (original_id, sequence_string)}, in file order.
    """
    records = {}
    with open(out_path, "w") as out:
        for i, rec in enumerate(SeqIO.parse(path, "fasta")):
            cid = f"{prefix}{i}"
            seq = str(rec.seq).upper()
            records[cid] = (rec.id, seq)
            out.write(f">{cid}\n{seq}\n")
    return records


def genome_name_from_file(path):
    name = os.path.basename(path)
    for ext in FASTA_EXTENSIONS:
        if name.lower().endswith(ext):
            return name[: -len(ext)]
    return name


# ---------------------------------------------------------------------------
# Step 1: find IS copies and their boundaries
# ---------------------------------------------------------------------------

def is_copies_from_hits(hits, is_len):
    """Convert IS-vs-genome BLAST hits into IS copies with boundary coordinates.

    lo/hi are the 1-based contig coordinates of the IS ends (extrapolated if the
    alignment stops a few bp short of an IS end). lo_is_end / hi_is_end say
    whether that boundary is a genuine IS end, rather than a contig edge or an
    internal truncation.
    """
    copies = []
    for h in hits:
        if h["length"] < MIN_IS_ALIGNMENT:
            continue
        start_present = h["qstart"] <= END_TOLERANCE          # IS base 1 is in the contig
        end_present = h["qend"] >= is_len - END_TOLERANCE     # IS base is_len is in the contig
        if h["sstart"] <= h["send"]:
            strand = "+"
            lo = h["sstart"] - (h["qstart"] - 1)
            hi = h["send"] + (is_len - h["qend"])
            lo_is_end, hi_is_end = start_present, end_present
        else:
            strand = "-"
            lo = h["send"] - (is_len - h["qend"])
            hi = h["sstart"] + (h["qstart"] - 1)
            lo_is_end, hi_is_end = end_present, start_present
        copies.append({"contig": h["sseqid"], "lo": lo, "hi": hi, "strand": strand,
                       "lo_is_end": lo_is_end, "hi_is_end": hi_is_end,
                       "aln_len": h["length"]})
    return copies


def extract_flanks(genome_name, contigs, copies, flank_size):
    """Take the genomic sequence next to each IS end that is present.

    Every flank is written so that its LAST base is the base immediately next to
    the IS. A copy with both ends present gives two flanks; a copy broken by a
    contig edge gives one.
    """
    flanks = []
    for n, c in enumerate(copies):
        orig_id, seq = contigs[c["contig"]]
        both = c["lo_is_end"] and c["hi_is_end"]
        base = {"genome": genome_name, "copy": f"{genome_name}|{n}", "is_contig": orig_id,
                "is_start": max(1, c["lo"]), "is_end": min(len(seq), c["hi"]), "is_strand": c["strand"],
                "hit_type": "full" if both else "partial"}
        # Flank on the low-coordinate side of the IS (contig orientation)
        if c["lo_is_end"] and c["lo"] - 1 >= MIN_FLANK:
            s = seq[max(0, c["lo"] - 1 - flank_size): c["lo"] - 1]
            flanks.append({**base, "seq": s})
        # Flank on the high-coordinate side: reverse-complemented so the IS-adjacent base is last
        if c["hi_is_end"] and len(seq) - c["hi"] >= MIN_FLANK:
            s = seq[c["hi"]: c["hi"] + flank_size]
            flanks.append({**base, "seq": str(Seq(s).reverse_complement())})
    return flanks


# ---------------------------------------------------------------------------
# Step 2: place flanks on the reference
# ---------------------------------------------------------------------------

def place_flanks(flanks, ref_fasta, ref_records, ref_copies, tmp_dir, identity, tsd):
    """Map flanks to the reference and convert each hit to the canonical site coordinate."""
    flank_fasta = os.path.join(tmp_dir, "all_flanks.fasta")
    with open(flank_fasta, "w") as f:
        for i, fl in enumerate(flanks):
            f.write(f">F{i}\n{fl['seq']}\n")
    hits = run_blast(flank_fasta, ref_fasta, os.path.join(tmp_dir, "flank_hits.txt"), identity)

    by_flank = defaultdict(list)
    for h in hits:
        # The hit must reach (nearly) to the IS-adjacent end of the flank
        if h["qlen"] - h["qend"] > ADJ_TOLERANCE or h["length"] < min(MIN_FLANK, h["qlen"]):
            continue
        by_flank[int(h["qseqid"][1:])].append(h)

    placements = defaultdict(list)   # copy id -> list of placements
    for i, hs in by_flank.items():
        best = max(h["bitscore"] for h in hs)
        top = [h for h in hs if h["bitscore"] == best]
        for h in top:
            missing = h["qlen"] - h["qend"]
            if h["sstart"] <= h["send"]:
                # Flank runs left-to-right into the IS: it is the reference-left flank
                side, adj = "left", h["send"] + missing
            else:
                side, adj = "right", h["send"] - missing
            contig = h["sseqid"]
            known = False
            if side == "left":
                site = adj
                known = any(abs(adj - (rc["lo"] - 1)) <= KNOWN_TOLERANCE
                            for rc in ref_copies if rc["contig"] == contig and rc["lo_is_end"])
            else:
                site = adj + tsd - 1   # novel site: right flank starts with the TSD
                for rc in ref_copies:
                    if rc["contig"] == contig and rc["hi_is_end"] and abs(adj - (rc["hi"] + 1)) <= KNOWN_TOLERANCE:
                        # Reference already has an IS here: report the base before the reference copy
                        site = (rc["lo"] - 1) + (adj - (rc["hi"] + 1))
                        known = True
                        break
            placements[flanks[i]["copy"]].append({
                "ref_contig": ref_records[contig][0], "ref_index": int(contig[1:]),
                "side": side, "flank_pos": adj, "site": site, "known": known,
                "multi": len(top) > 1})
    return placements


def resolve_copies(flanks, placements):
    """Give each IS copy its insertion site(s), preferring left-flank evidence."""
    copies = {}
    for fl in flanks:
        copies.setdefault(fl["copy"], fl)
    rows = []
    for cid, fl in copies.items():
        ps = placements.get(cid, [])
        info = {k: fl[k] for k in ("genome", "is_contig", "is_start", "is_end", "is_strand", "hit_type")}
        if not ps:
            rows.append({**info, "evidence": "not_placed"})
            continue
        left = [p for p in ps if p["side"] == "left"]
        right = [p for p in ps if p["side"] == "right"]
        chosen = left or right
        left_pos = left[0]["flank_pos"] if len(left) == 1 else None
        right_pos = right[0]["flank_pos"] if len(right) == 1 else None
        observed_tsd = None
        if left and right:
            evidence = "both_flanks"
            if len(left) == 1 and len(right) == 1:
                l, r = left[0], right[0]
                if l["ref_contig"] != r["ref_contig"] or l["site"] != r["site"]:
                    evidence = "flanks_disagree"
                if l["ref_contig"] == r["ref_contig"] and not l["known"] and abs(l["flank_pos"] - r["flank_pos"]) < 100:
                    observed_tsd = l["flank_pos"] - r["flank_pos"] + 1
        else:
            evidence = "left_flank_only" if left else "right_flank_only"
        for p in chosen:
            rows.append({**info, "evidence": evidence, "ref_contig": p["ref_contig"],
                         "ref_index": p["ref_index"], "left_flank_pos": left_pos,
                         "right_flank_pos": right_pos, "observed_tsd": observed_tsd,
                         "insertion_site": p["site"], "in_reference": p["known"],
                         "multi_mapped": p["multi"]})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Step 3: call sites and summarise
# ---------------------------------------------------------------------------

def assign_sites(df, window):
    """Exact mode (window=0): a site is a reference contig + exact coordinate.
    Window mode: sites on the same contig within `window` bp of the previous one are chained together."""
    df["site"] = df["insertion_site"]
    if window > 0:
        for contig, sub in df.groupby("ref_contig"):
            positions = sorted(sub["insertion_site"].unique())
            site_map, group = {}, [positions[0]]
            for pos in positions[1:]:
                if pos - group[-1] <= window:
                    group.append(pos)
                else:
                    site_map.update({p: group[0] for p in group})
                    group = [pos]
            site_map.update({p: group[0] for p in group})
            mask = df["ref_contig"] == contig
            df.loc[mask, "site"] = df.loc[mask, "insertion_site"].map(site_map)
    df["site"] = df["site"].astype(int)
    return df


def create_summary_matrix(placed, genomes, multi_contig, output_csv, write_excel=False):
    """Presence/absence matrix with a row for every input genome (including those with no insertions)."""
    if len(placed):
        sites = placed[["ref_index", "ref_contig", "site"]].drop_duplicates().sort_values(["ref_index", "site"])
        label = {(r.ref_contig, r.site): (f"{r.ref_contig}:{r.site}" if multi_contig else int(r.site))
                 for r in sites.itertuples()}
        placed = placed.assign(label=[label[(c, s)] for c, s in zip(placed["ref_contig"], placed["site"])])
        matrix = pd.crosstab(placed["genome"], placed["label"]).clip(upper=1)
        matrix = matrix[[label[k] for k in zip(sites["ref_contig"], sites["site"])]]
    else:
        matrix = pd.DataFrame(index=pd.Index([], name="genome"))
    matrix = matrix.reindex(sorted(genomes), fill_value=0)
    matrix.index.name = "genome"
    matrix.columns.name = None
    matrix["Total_Insertions"] = matrix.sum(axis=1)
    matrix.loc["Total_Genomes"] = matrix.sum(axis=0)
    matrix = matrix.astype(int)
    matrix.to_csv(output_csv)

    if write_excel:
        excel_path = output_csv.replace(".csv", ".xlsx")
        with pd.ExcelWriter(excel_path, engine="xlsxwriter") as writer:
            matrix.to_excel(writer, sheet_name="IS_Summary")
            workbook = writer.book
            worksheet = writer.sheets["IS_Summary"]
            fmt = workbook.add_format({"bg_color": "#FF9999"})
            n_sites = matrix.shape[1] - 1
            if n_sites > 0:
                worksheet.conditional_format(1, 1, len(genomes), n_sites,
                                             {"type": "cell", "criteria": "==", "value": 1, "format": fmt})
    return matrix


def plot_insertions(matrix, output_dir, is_name, mode_text):
    """Scatter plot (blue = shared, grey = unique, red = shared & in REFERENCE genome) and heatmap."""
    presence = matrix.drop(index="Total_Genomes").drop(columns="Total_Insertions")
    genomes = presence.index.tolist()
    if presence.shape[1] == 0:
        print("[INFO] No insertion sites found, so no plots were made.")
        return
    height = 0.5 + 0.4 * len(genomes)
    col_sums = presence.sum(axis=0).values

    fig, ax = plt.subplots(figsize=(12, max(height, 2)))
    for i, genome in enumerate(genomes):
        row = presence.iloc[i].values
        ref_shared = [j for j in range(len(row)) if row[j] and col_sums[j] > 1 and "REFERENCE" in genome]
        shared = [j for j in range(len(row)) if row[j] and col_sums[j] > 1 and "REFERENCE" not in genome]
        unique = [j for j in range(len(row)) if row[j] and col_sums[j] == 1]
        ax.scatter(ref_shared, [i] * len(ref_shared), color="red", marker="s")
        ax.scatter(shared, [i] * len(shared), color="blue", marker="s")
        ax.scatter(unique, [i] * len(unique), color="grey", marker="s")
    ax.set_yticks(range(len(genomes)))
    ax.set_yticklabels(genomes)
    ax.set_ylim(-0.5, len(genomes) - 0.5)
    ax.set_xticks([])
    ax.set_xlabel("Insertion sites, in reference genome order")
    ax.set_title(f"{is_name} insertion sites by genome ({mode_text})")
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "is_positions_plot.png"), dpi=300)
    plt.close()

    plt.figure(figsize=(12, height + 2.5))   # extra room for the site labels
    sns.heatmap(presence, cmap=[[1, 1, 1], [1, 0, 0]], vmin=0, vmax=1, cbar=False,
                linewidths=0.5, linecolor="black")
    plt.xlabel("Reference genome coordinate")
    plt.ylabel("Genome")
    plt.yticks(rotation=0)
    plt.title(f"{is_name} presence/absence ({mode_text})")
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "is_summary_heatmap.png"), dpi=300)
    plt.close()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="Map IS insertion sites across genome assemblies.")
    parser.add_argument("--reference", required=True, help="Reference genome (FASTA)")
    parser.add_argument("--genomes", required=True, help="Folder of query genome FASTA files")
    parser.add_argument("--is_fasta", required=True, help="IS element sequence (FASTA; first record used)")
    parser.add_argument("--output", default="output", help="Output folder (default: output)")
    parser.add_argument("--excel", action="store_true", help="Also write an Excel summary matrix")
    parser.add_argument("--flank_size", type=int, default=FLANK_SIZE, help=f"Flank length in bp (default: {FLANK_SIZE})")
    parser.add_argument("--identity", type=float, default=IDENTITY, help=f"Minimum BLASTN percent identity (default: {IDENTITY})")
    parser.add_argument("--tsd", type=int, default=TSD_LENGTH,
                        help=f"Target site duplication length in bp (default: {TSD_LENGTH}, for ISAba1)")
    parser.add_argument("--window", type=int, default=WINDOW,
                        help="0 (default) = sites are shared only at exactly the same reference position; "
                             "N > 0 = group sites within N bp of each other")
    args = parser.parse_args()

    print("[INFO] Welcome to ISpy 🕵️‍♂️🧬, a program for mapping insertion sequence locations across multiple bacterial genomes")
    mode_text = "exact positions" if args.window == 0 else f"grouped within {args.window} bp"
    print(f"[INFO] Settings: flank {args.flank_size} bp, identity {args.identity:g}%, TSD {args.tsd} bp, sites: {mode_text}")

    os.makedirs(args.output, exist_ok=True)
    tmp_dir = os.path.join(args.output, "tmp")
    os.makedirs(tmp_dir, exist_ok=True)

    # IS element (first record only)
    is_record = next(SeqIO.parse(args.is_fasta, "fasta"))
    is_len = len(is_record.seq)
    is_tmp = os.path.join(tmp_dir, "is.fasta")
    with open(is_tmp, "w") as f:
        f.write(f">IS\n{str(is_record.seq).upper()}\n")

    # Reference, and any IS copies it already carries
    ref_tmp = os.path.join(tmp_dir, "reference.fasta")
    ref_records = write_clean_fasta(args.reference, "R", ref_tmp)
    ref_copies = is_copies_from_hits(
        run_blast(is_tmp, ref_tmp, os.path.join(tmp_dir, "reference_is_hits.txt"), args.identity), is_len)
    print(f"[INFO] Reference has {len(ref_records)} sequence(s) and {len(ref_copies)} {is_record.id} copy/copies")

    genome_files = sorted(os.path.join(args.genomes, f) for f in os.listdir(args.genomes)
                          if f.lower().endswith(FASTA_EXTENSIONS))
    if not genome_files:
        sys.exit(f"[ERROR] No FASTA files ({', '.join(FASTA_EXTENSIONS)}) found in {args.genomes}")
    print(f"[INFO] Finding {is_record.id} copies in {len(genome_files)} genome files...")

    genomes, all_flanks = [], []
    for path in genome_files:
        name = genome_name_from_file(path)
        genomes.append(name)
        g_tmp = os.path.join(tmp_dir, f"{name}_clean.fasta")
        contigs = write_clean_fasta(path, "C", g_tmp)
        copies = is_copies_from_hits(
            run_blast(is_tmp, g_tmp, os.path.join(tmp_dir, f"{name}_is_hits.txt"), args.identity), is_len)
        flanks = extract_flanks(name, contigs, copies, args.flank_size)
        all_flanks.extend(flanks)
        n_full = sum(c["lo_is_end"] and c["hi_is_end"] for c in copies)
        print(f"  {name}: {len(copies)} IS hits ({n_full} full length), {len(flanks)} flanks")

    print("[INFO] Mapping flanks to the reference genome...")
    placements = place_flanks(all_flanks, ref_tmp, ref_records, ref_copies, tmp_dir, args.identity, args.tsd) if all_flanks else {}
    results = resolve_copies(all_flanks, placements)
    placed = results[results["evidence"] != "not_placed"].copy() if len(results) else pd.DataFrame()

    if len(placed):
        placed = assign_sites(placed, args.window)
        results = results.merge(placed[["site"]], left_index=True, right_index=True, how="left")
        tsds = Counter(int(t) for t in placed.drop_duplicates(["genome", "is_contig", "is_start"])["observed_tsd"].dropna())
        if tsds:
            print("[INFO] Observed TSD lengths (copies with both flanks placed): "
                  + ", ".join(f"{k} bp x{v}" for k, v in sorted(tsds.items())))
            if tsds.most_common(1)[0][0] != args.tsd:
                print(f"[WARNING] The most common observed TSD is not --tsd {args.tsd}. "
                      "Sites placed from the right flank only may be offset; consider changing --tsd.")
        n_disagree = results.loc[results["evidence"] == "flanks_disagree"].drop_duplicates(["genome", "is_contig", "is_start"]).shape[0]
        if n_disagree:
            print(f"[WARNING] {n_disagree} IS copies had left and right flanks that placed them at different sites; "
                  "the left-flank position was used (see 'evidence' in isa_mapping_results.csv)")
    n_unplaced = int((results["evidence"] == "not_placed").sum()) if len(results) else 0
    if n_unplaced:
        print(f"[INFO] {n_unplaced} IS copies could not be placed on the reference (flanks absent from the reference)")

    cols = ["genome", "is_contig", "is_start", "is_end", "is_strand", "hit_type", "evidence",
            "ref_contig", "left_flank_pos", "right_flank_pos", "observed_tsd", "insertion_site",
            "site", "in_reference", "multi_mapped"]
    out = results.reindex(columns=cols).rename(columns={"site": "site_called"})
    for c in ("left_flank_pos", "right_flank_pos", "observed_tsd", "insertion_site", "site_called"):
        out[c] = out[c].astype("Int64")
    out.to_csv(os.path.join(args.output, "isa_mapping_results.csv"), index=False)

    print("[INFO] Creating summary matrix...")
    matrix = create_summary_matrix(placed, genomes, len(ref_records) > 1,
                                   os.path.join(args.output, "summary_matrix.csv"), write_excel=args.excel)
    n_sites = matrix.shape[1] - 1
    print(f"[INFO] {n_sites} insertion sites across {len(genomes)} genomes "
          f"({int((matrix.loc['Total_Genomes'].iloc[:-1] == 1).sum()) if n_sites else 0} unique to one genome)")
    empty = [g for g in genomes if matrix.loc[g, "Total_Insertions"] == 0]
    if empty:
        print(f"[INFO] No insertions placed in: {', '.join(empty)}")

    print("[INFO] Generating plots...")
    plot_insertions(matrix, args.output, is_record.id, mode_text)
    print("✔️ Mapping complete. Outputs saved to:", args.output)
    print("Thanks for using ISpy 🫡")


if __name__ == "__main__":
    main()
