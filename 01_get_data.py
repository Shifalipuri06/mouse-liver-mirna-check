"""Step 1: load the mouse liver small RNA LC-MS/MS scans and take a first look.

Data: PRIDE PXD082484. Small RNA from the livers of 3 mice, cut with RNase T1 or RNase A (6 runs).
mouse_peaks.npz holds the scans of all 6 runs, already converted from the Thermo .raw files.

python 01_get_data.py data
"""
import hashlib, re, shutil, sys, time
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import requests

PRIDE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/08/PXD082484/"
NCBI = "https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?db=nuccore&report=fasta&retmode=text&id="
MITO = "https://www.ebi.ac.uk/ena/browser/api/embl/AY172335.1"
FINGERPRINT = "027fbaedf52bc33dd124f23c659941bc0d3b39cfb1955bb37ee925a4d2ca941b"
RUNS = ["T1_1", "T1_2", "T1_3", "A_1", "A_2", "A_3"]


def is_complete(path):
    return hashlib.sha256(path.read_bytes()).hexdigest() == FINGERPRINT


def find_peaks(out):
    """Copy mouse_peaks.npz from the Downloads folder into data, and check that it is undamaged."""
    target = out / "mouse_peaks.npz"
    if target.exists() and is_complete(target):
        return target
    for path in [*Path(".").glob("*mouse_peaks*.npz"), *(Path.home() / "Downloads").glob("*mouse_peaks*.npz")]:
        if is_complete(path):
            shutil.copy(path, target)
            return target
    sys.exit("I can't find a complete mouse_peaks.npz in Downloads. Please download it again.")


def get(url):
    """Download; if the connection drops, wait and try again (up to 5 times)."""
    for attempt in range(1, 6):
        try:
            r = requests.get(url, timeout=120)
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if attempt == 5:
                raise
            time.sleep(3 * attempt)


def make_databases(out):
    """small.fasta = the authors' list. large.fasta = the same list + big ribosomal and mitochondrial RNA."""
    small = get(PRIDE + "Mouse_SmallRNA_database.fasta").decode().strip() + "\n"
    big = "".join(get(NCBI + i).decode().strip().replace(">", ">big ") + "\n" for i in ("NR_003278.3", "NR_003279.1"))
    if big.count(">") != 2:
        sys.exit("The ribosomal RNA download failed. Please run the script again.")
    record = get(MITO).decode()
    genome = re.sub("[^ACGTN]", "", record.split("\nSQ ")[1].split("\n", 1)[1].upper())
    mito = ""
    for m in re.finditer(r'^FT   (tRNA|rRNA) +(complement\()?(\d+)\.\.(\d+)\)?\n(?:FT {10,}.*\n)*?FT +/product="([^"]*)"', record, re.M):
        seq = genome[int(m[3]) - 1:int(m[4])]
        if m[2]:                                       # gene lies on the other strand
            seq = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        mito += f">mt_{m[1]} {m[5]}\n{seq}\n"
    (out / "small.fasta").write_text(small)
    (out / "large.fasta").write_text(small + big + mito)
    print(f"RNA lists: small has {small.count('>')} RNAs, large has {(small + big + mito).count('>')} RNAs")


def main():
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "data")
    out.mkdir(exist_ok=True)
    peaks = np.load(find_peaks(out))
    print("mouse_peaks.npz is complete and undamaged")
    make_databases(out)
    fig, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
    for run in RUNS:                                   # MS1 = weigh the pieces, MS2 = break one and weigh again
        minutes, total, ms2 = peaks[f"{run}_ms1_minutes"], peaks[f"{run}_ms1_total"], peaks[f"{run}_ms2"]
        print(f"{run}: MS1 scans {len(minutes)}, MS2 scans {len(ms2)}, {minutes.min():.1f} to {minutes.max():.1f} min")
        axes[int(run.startswith("A"))].plot(minutes, total, lw=0.8, label=f"mouse {run[-1]}")
    for ax, enzyme in zip(axes, ("RNase T1 (cuts after G)", "RNase A (cuts after C and U)")):
        ax.set_title(enzyme, loc="left")
        ax.set_ylabel("Total signal")
        ax.legend(frameon=False)
        ax.spines[["top", "right"]].set_visible(False)
    axes[1].set_xlabel("Time (minutes)")
    fig.tight_layout()
    fig.savefig(out / "chromatograms.png", dpi=150)
    print("Saved", out / "chromatograms.png")


main()
