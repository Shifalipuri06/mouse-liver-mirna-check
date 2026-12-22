# Are microRNA matches in mouse liver LC-MS/MS real?

A reanalysis of public LC-MS/MS data with error control and a more complete RNA list.

**Data:** PRIDE [PXD082484](https://www.ebi.ac.uk/pride/archive/projects/PXD082484) (CC0). Small RNA from the livers of 3 mice, cut with RNase T1 or RNase A (6 runs).

## Result

![Scans per RNA family](results/families.png)

- **The RNA list matters.** With the 859 RNAs deposited with the data, 46 to 67 different pieces per RNase T1 run pass a 5% error limit, and none per RNase A run. After adding 18S/28S ribosomal and mitochondrial RNA (885 RNAs), 346 to 382 and 76 to 82 pass.
- **microRNA matches look like chance.** Above the score limit, 60 scans match only microRNA and 50 match only shuffled microRNA. Judged on their own, no microRNA match is safe in any run.
- **Many lookalikes are something else.** Of 269 scans that look like microRNA with the deposited list, 127 fit another RNA better with the larger list.
- 327 different pieces were found in all 3 mice.

## Method

1. Cut every RNA on paper as the enzyme does. CCA is added to the end of each tRNA in both lists.
2. Make a fake for each piece: same letters, shuffled order, so the same mass.
3. Compare each MS2 scan with the c, y, w and a-B fragments of real and fake pieces, and keep the best match.
4. Accept scores where fakes are at most 5% of real matches (target-decoy). Judge microRNAs again as their own group.

## Run it

```
pip install -r requirements.txt
python 01_get_data.py data
python 02_search.py data
python 03_microrna_check.py data
```

`mouse_peaks.npz` holds the scans of all 6 runs. `00_make_peaks.py` makes it from the 1.1 GB of Thermo .raw files and needs [ThermoRawFileParser](https://github.com/compomics/ThermoRawFileParser).

## Limits

- Not found does not mean absent. microRNA is a small share of this sample, and MS1 starts at m/z 750.
- The depositors' own list of identified RNAs is not public, so this says nothing about whether their results are right.
- Pieces shorter than 6 letters are not judged. Each piece may carry one modification, and mass alone does not give its exact type. Pseudouridine has no mass change.
- Score settings were chosen on 2 of the 6 runs (T1_2 and A_1). The other 4 runs gave the same picture.
- A piece can also come from an RNA that is missing from the larger list.
- No published paper on this dataset was found in Europe PMC on 2026-12-22.
