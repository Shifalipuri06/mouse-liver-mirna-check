"""Step 0 (already done for you): turn the 6 Thermo .raw files into one small file, mouse_peaks.npz.

Needs ThermoRawFileParser, which did not work on the MacBook used for this project.

Data: PRIDE PXD082484. Small RNA from the livers of 3 mice, cut with RNase T1 or RNase A (6 runs).

python 00_make_peaks.py data
"""
import shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import requests
from pyteomics import mzml

PRIDE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/08/PXD082484/"
SIZES = {"T1_1": 192816807, "T1_2": 193930465, "T1_3": 200603615,   # bytes in each complete file
         "A_1": 159021793, "A_2": 156780619, "A_3": 187952874}
PART = 8 * 1024 * 1024    # download in pieces of 8 MB


def get(url, headers=None):
    """Download; if the connection drops, wait and try again (up to 5 times)."""
    for attempt in range(1, 6):
        try:
            r = requests.get(url, headers=headers, timeout=120)
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if attempt == 5:
                raise
            time.sleep(3 * attempt)


def download_raw(run, path):
    url, size = f"{PRIDE}sRNA_{run}.raw", SIZES[run]
    if path.exists() and path.stat().st_size == size:
        return
    ranges = [{"Range": f"bytes={a}-{min(a + PART, size) - 1}"} for a in range(0, size, PART)]
    temporary = path.with_suffix(".part")
    with ThreadPoolExecutor(6) as pool, open(temporary, "wb") as f:
        for n, piece in enumerate(pool.map(lambda h: get(url, h), ranges), 1):
            f.write(piece)
            print(f"\r{run}: downloading {100 * n // len(ranges)}%", end="", flush=True)
    print()
    if temporary.stat().st_size != size:
        temporary.unlink()
        sys.exit(f"{run} is incomplete. Please run the script again.")
    temporary.rename(path)


def find_converter():
    """ThermoRawFileParser turns Thermo .raw files into the open .mzML format."""
    other = Path(sys.prefix).parent / "raw" / "bin" / "ThermoRawFileParser"
    found = shutil.which("ThermoRawFileParser") or (str(other) if other.exists() else None)
    if not found:
        sys.exit("ThermoRawFileParser is missing. First run:\n"
                 "conda create -y -n raw -c conda-forge -c bioconda thermorawfileparser")
    return found


def read_run(path):
    """Keep what the search needs: MS1 total signal, and the 120 tallest peaks of each MS2 scan."""
    minutes, total, info, start, mz_all, height_all = [], [], [], [0], [], []
    with mzml.read(str(path)) as scans:
        for scan in scans:
            t = float(scan["scanList"]["scan"][0]["scan start time"])
            if scan["ms level"] == 1:
                minutes.append(t)
                total.append(float(scan["total ion current"]))
                continue
            ion = scan["precursorList"]["precursor"][0]["selectedIonList"]["selectedIon"][0]
            mz0 = float(ion["selected ion m/z"])
            mz, height = scan["m/z array"], scan["intensity array"]
            keep = (np.abs(mz - mz0) > 1.5) & (np.abs(mz - 178.28) > 0.03)     # 178.28 = electronic noise line
            mz, height = mz[keep], height[keep]
            top = np.sort(np.argsort(height)[::-1][:120])
            info.append((int(scan["id"].split("=")[-1]), t, mz0, int(ion.get("charge state") or 0)))
            mz_all.append(mz[top])
            height_all.append(height[top])
            start.append(start[-1] + len(top))
    return dict(ms1_minutes=np.array(minutes), ms1_total=np.array(total), ms2=np.array(info), start=np.array(start),
                mz=np.concatenate(mz_all), height=np.concatenate(height_all).astype("float32"))


def main():
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "data")
    out.mkdir(exist_ok=True)
    converter, tables = find_converter(), {}
    for run in SIZES:
        raw, converted = out / f"{run}.raw", out / f"{run}.mzML"
        if not converted.exists():
            download_raw(run, raw)
            print(f"{run}: converting to mzML")
            temporary = out / f"{run}.tmp.mzML"
            subprocess.run([converter, "-i", str(raw), "-b", str(temporary), "-f", "2", "-L", "1-2", "-l", "4"], check=True)
            temporary.rename(converted)
        tables.update({f"{run}_{k}": v for k, v in read_run(converted).items()})
        print(f"{run}: done")
    np.savez_compressed("mouse_peaks.npz", **tables)


main()
