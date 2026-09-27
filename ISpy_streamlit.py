import io
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

SCRIPT = Path(__file__).resolve().parent / "ISpy.py"
FASTA_TYPES = ["fasta", "fa", "fna", "fas"]

st.title("🧬 ISpy - Insertion Sequence Mapping App")

st.markdown("""
Upload a reference genome, an IS FASTA file, and one or more query genomes.
Click **Run Mapping** to identify and visualise insertion sequence locations.
""")

ref_file = st.file_uploader("Upload reference genome (FASTA format)", type=FASTA_TYPES)
is_file = st.file_uploader("Upload IS element (FASTA format)", type=FASTA_TYPES)
query_files = st.file_uploader("Upload one or more query genome FASTA files", type=FASTA_TYPES,
                               accept_multiple_files=True)

st.subheader("Settings")
mode = st.radio("How should insertion sites be compared?",
                ["Exact position only", "Group sites within a window"],
                help="Exact: two genomes share a site only if their insertions map to the same reference base. "
                     "Window: sites within the chosen distance of each other are treated as one site.")
window = 0
if mode == "Group sites within a window":
    window = st.number_input("Window (bp)", min_value=1, max_value=10000, value=100, step=10)
col1, col2, col3 = st.columns(3)
flank_size = col1.number_input("Flank size (bp)", min_value=30, max_value=1000, value=100, step=10)
identity = col2.slider("BLAST % identity", min_value=80, max_value=100, value=98)
tsd = col3.number_input("TSD length (bp)", min_value=0, max_value=20, value=9,
                        help="Target site duplication length of the IS (ISAba1 = 9 bp)")

if st.button("Run Mapping"):
    if not (ref_file and is_file and query_files):
        st.warning("Please upload a reference genome, an IS FASTA file and at least one query genome.")
    elif not SCRIPT.exists():
        st.error("ISpy.py was not found. Please keep it in the same folder as this Streamlit app.")
    else:
        with tempfile.TemporaryDirectory() as tmpdir:
            ref_path = os.path.join(tmpdir, "reference.fasta")
            is_path = os.path.join(tmpdir, "is.fasta")
            genomes_dir = os.path.join(tmpdir, "genomes")
            output_dir = os.path.join(tmpdir, "output")
            os.mkdir(genomes_dir)
            Path(ref_path).write_bytes(ref_file.getvalue())
            Path(is_path).write_bytes(is_file.getvalue())
            for qf in query_files:
                Path(genomes_dir, qf.name).write_bytes(qf.getvalue())

            cmd = [sys.executable, str(SCRIPT),
                   "--reference", ref_path, "--is_fasta", is_path,
                   "--genomes", genomes_dir, "--output", output_dir,
                   "--flank_size", str(flank_size), "--identity", str(identity),
                   "--tsd", str(tsd), "--window", str(window), "--excel"]
            with st.spinner("Running IS mapping... This may take a moment."):
                result = subprocess.run(cmd, capture_output=True, text=True)

            # Keep everything in memory: the temporary folder is deleted, and Streamlit
            # re-runs the page whenever a download button is clicked.
            outputs = {"log": result.stdout, "stderr": result.stderr, "ok": result.returncode == 0}
            for key, name in [("matrix", "summary_matrix.csv"), ("excel", "summary_matrix.xlsx"),
                              ("results", "isa_mapping_results.csv"), ("heatmap", "is_summary_heatmap.png"),
                              ("plot", "is_positions_plot.png")]:
                p = Path(output_dir, name)
                outputs[key] = p.read_bytes() if p.exists() else None
            st.session_state["ispy_outputs"] = outputs

out = st.session_state.get("ispy_outputs")
if out:
    with st.expander("Run log", expanded=not out["ok"]):
        st.text(out["log"])
    if not out["ok"]:
        st.error(out["stderr"] or "ISpy did not finish.")
    elif out["stderr"]:
        with st.expander("Warnings"):
            st.text(out["stderr"])

    if out["matrix"]:
        st.success("Mapping complete. Summary matrix:")
        st.dataframe(pd.read_csv(io.BytesIO(out["matrix"]), index_col=0))
        c1, c2, c3 = st.columns(3)
        c1.download_button("Download matrix (CSV)", out["matrix"], file_name="summary_matrix.csv")
        if out["excel"]:
            c2.download_button("Download matrix (Excel)", out["excel"], file_name="summary_matrix.xlsx")
        if out["results"]:
            c3.download_button("Download all hits (CSV)", out["results"], file_name="isa_mapping_results.csv")
    if out["heatmap"]:
        st.image(out["heatmap"], caption="IS presence/absence heatmap")
    if out["plot"]:
        st.image(out["plot"], caption="IS insertion sites by genome")
