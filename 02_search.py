"""Step 2: find out which RNA piece each MS2 scan came from.

Each scan is compared with real pieces and with fake pieces (same letters, shuffled order).
How often a fake wins tells us how often we are fooled by chance.

python 02_search.py data
"""
import itertools, random, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd

PROTON, WATER, PHOSPHATE, C13 = 1.00727646688, 18.0105647, 79.9663304, 1.00335
LETTER = dict(A=329.0525199, C=305.0412865, G=345.0474345, U=306.0253021)      # mass inside the chain
BASE = dict(A=135.0544952, C=111.0432618, G=151.0494098, U=112.0272774)
MARKS = {"A": [("m", 14.01565), ("t6", 145.03751)], "C": [("m", 14.01565), ("ac", 42.010565)],
         "G": [("m", 14.01565), ("mm", 28.0313)], "U": [("m", 14.01565), ("D", 2.01565)]}
END = {"p": 0, "cp": WATER, "OH": PHOSPHATE}     # mass missing at the 3' end: phosphate, cyclic phosphate, OH
SHORTEST, LONGEST = 4, 20
SLOTS = LONGEST - 1
PRECURSOR_PPM = (-9, 2)                          # these runs read about 3.5 ppm too low
FRAGMENT_PPM, FRAGMENT_SHIFT = 8, -2


def read_fasta(path):
    rnas, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            rnas[name] = ""
        else:
            rnas[name] += line.upper().replace("T", "U")
    return rnas


def family(name):
    if name.startswith("big"): return "18S/28S rRNA"
    if name.startswith("mt_"): return "mitochondrial"
    if name.startswith("Mmu"): return "microRNA"
    if "tRNA" in name: return "tRNA"
    return "5S/5.8S rRNA" if "ribosomal" in name else "sn/snoRNA"


def cut(seq, letters, missed):
    """Cut after the given letters; up to `missed` places may stay uncut."""
    ends = [0] + [i + 1 for i, c in enumerate(seq) if c in letters and i + 1 < len(seq)] + [len(seq)]
    for i in range(len(ends) - 1):
        for j in range(i + 1, min(i + 2 + missed, len(ends))):
            if SHORTEST <= ends[j] - ends[i] <= LONGEST:
                yield seq[ends[i]:ends[j]], ends[i] == 0, ends[j] == len(seq)


def make_pieces(rnas, letters, missed):
    real = {}
    for name, seq in rnas.items():
        fam = family(name)
        if fam == "tRNA" or name.startswith("mt_tRNA"):
            seq += "CCA"                         # cells add CCA to every tRNA; the gene does not show it
        for piece, first, last in cut(seq, letters, missed):
            for five in (["p", "OH"] if first else ["OH"]):
                for three in (["OH"] if last else ["p", "cp"]):
                    real.setdefault((piece, five, three), set()).add(fam)
    rnd, known, fake = random.Random(1), {k[0] for k in real}, {}
    for (piece, five, three), fams in sorted(real.items()):
        for _ in range(50):
            letters_ = list(piece[:-1])
            rnd.shuffle(letters_)
            shuffled = "".join(letters_) + piece[-1]
            if shuffled not in known:
                fake[shuffled, five, three] = fams
                break
    rows = []
    for source, is_fake in ((real, 0), (fake, 1)):
        for (piece, five, three), fams in source.items():
            mass = sum(LETTER[c] for c in piece) + WATER + PHOSPHATE * (five == "p") - END[three]
            for mark in [None] + [(i, n, m) for i, c in enumerate(piece) for n, m in MARKS[c]]:
                rows.append((mass + (mark[2] if mark else 0), piece, five, three, mark, is_fake, fams))
    rows.sort(key=lambda r: r[0])
    return rows


def fragments(piece, five, three, mark):
    """Masses of the c, y, w and a-B fragments: the ways an RNA chain breaks in the machine."""
    r = np.array([LETTER[c] for c in piece])
    b = np.array([BASE[c] for c in piece])
    if mark:
        r[mark[0]] += mark[2]
        b[mark[0]] += mark[2]
    c = np.cumsum(r)[:-1] + PHOSPHATE * (five == "p")
    y = np.cumsum(r[::-1])[:-1] + WATER - END[three]
    return c, y, y + PHOSPHATE, c - PHOSPHATE - b[:-1]


def search(job):
    folder, run, size = job
    start = time.time()
    letters, missed = ("G", 1) if run.startswith("T1") else ("CU", 2)
    rows = make_pieces(read_fasta(folder / f"{size}.fasta"), letters, missed)
    mass = np.array([r[0] for r in rows])
    fake = np.array([r[5] for r in rows])
    length = np.array([len(r[1]) for r in rows])
    table = np.full((len(rows), 4 * SLOTS), np.nan)
    for i, r in enumerate(rows):
        for k, f in enumerate(fragments(*r[1:5])):
            table[i, k * SLOTS:k * SLOTS + len(f)] = f

    found = []
    peaks = np.load(folder / "mouse_peaks.npz")
    ms2, first = peaks[f"{run}_ms2"], peaks[f"{run}_start"]
    all_mz, all_height = peaks[f"{run}_mz"], peaks[f"{run}_height"]
    for n, (number, minutes, mz0, charge) in enumerate(ms2):
        groups = []
        for z in ([int(charge)] if charge else [1, 2]):
            for heavy in (0, 1):                 # the machine may have picked the peak with one 13C
                m = (mz0 + PROTON) * z - heavy * C13
                a, b = np.searchsorted(mass, [m * (1 - PRECURSOR_PPM[1] * 1e-6), m * (1 - PRECURSOR_PPM[0] * 1e-6)])
                if b > a:
                    groups.append((z, m, a, b))
        if not groups:
            continue
        mz, height = all_mz[first[n]:first[n + 1]], all_height[first[n]:first[n + 1]]   # up to 120 tallest peaks
        if len(mz) < 8:
            continue
        rank = np.empty(len(mz))
        rank[np.argsort(-height)] = np.arange(1, len(mz) + 1)
        points = np.log10(200 / rank)            # tall peaks earn more points

        best = {}
        for z, m, a, b in groups:
            zs = np.arange(1, min(z, 5) + 1)
            want = (table[a:b, :, None] / zs - PROTON) * (1 + FRAGMENT_SHIFT * 1e-6)
            want = np.where(np.isnan(want), -1, want)
            j = np.searchsorted(mz, want)
            left, right = np.clip(j - 1, 0, len(mz) - 1), np.clip(j, 0, len(mz) - 1)
            dl, dr = np.abs(mz[left] - want), np.abs(mz[right] - want)
            near = np.where(dl < dr, left, right)
            ok = np.minimum(dl, dr) <= want * FRAGMENT_PPM * 1e-6
            hits = ok.any(2).sum(1)
            missing = 4 * (length[a:b] - 1) - hits
            score = np.where(ok, points[near], 0).max(2).sum(1) - 0.175 * missing
            for kind in (0, 1):
                which = np.nonzero(fake[a:b] == kind)[0]
                if len(which):
                    k = which[np.argmax(score[which])]
                    if kind not in best or score[k] > best[kind][0]:
                        best[kind] = (score[k], a + k, z, hits[k], (m / mass[a + k] - 1) * 1e6)
        score, k, z, hits, ppm = max(best.values(), key=lambda x: (x[0], fake[x[1]]))   # a draw goes to the fake
        _, piece, five, three, mark, is_fake, fams = rows[k]
        found.append(dict(run=run, scan=int(number), minutes=float(minutes),
                          mz=float(mz0), charge=z, piece=piece, five_end=five, three_end=three,
                          mark=f"{mark[1]}@{mark[0] + 1}" if mark else "", fake=is_fake, score=round(float(score), 3),
                          hits=int(hits), ppm=round(float(ppm), 2), family=" + ".join(sorted(fams))))
    return size, run, pd.DataFrame(found), time.time() - start


def main():
    folder = Path(sys.argv[1] if len(sys.argv) > 1 else "data")
    runs = ["T1_1", "T1_2", "T1_3", "A_1", "A_2", "A_3"]
    jobs = [(folder, run, size) for size in ("small", "large") for run in runs]
    results = {"small": [], "large": []}
    with ProcessPoolExecutor(2) as pool:
        for size, run, t, seconds in pool.map(search, jobs):
            print(f"{size:5} list, {run}: {len(t)} scans matched, real {(t.fake == 0).sum()}, fake {t.fake.sum()}  ({seconds:.0f} s)", flush=True)
            results[size].append(t)
    for size, tables in results.items():
        pd.concat(tables).to_csv(folder / f"matches_{size}.csv", index=False)
    print("Saved matches_small.csv and matches_large.csv in", folder)


if __name__ == "__main__":
    main()
