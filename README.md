# BuDDI: Bud and Duct Detection and Identification

<p align="center"><img src="docs/images/BuDDI_logo.png" alt="BuDDI logo" width="220"></p>

BuDDI measures ductal branching in carmine-stained mouse mammary gland whole mounts. From each brightfield image it traces the ductal tree and reports:

- **Branch points:** each duct junction plus each place a bud leaves a duct. Places where two ducts only cross over each other are not counted.
- **Branch types:** every part of the tree is classified as a bud, a tertiary branch or an other branch, then counted and measured.

Counts are also given per mm² of branched area (the region of the fat pad occupied by the ductal tree, excluding the lymph node).

Release R1 (BuDDI.py version 7.2.0). Associated publication: manuscript under review (citation to be added on publication).

## Requirements

- conda (Miniconda or Anaconda)
- About 3 GB of RAM per image analysed at a time
- For batch runs: a Linux cluster with SLURM

## Installation

```bash
git clone https://github.com/mmilevskiy/BuDDI.git BuDDI
cd BuDDI
conda env create -f environment.yml
conda activate buddi
```

This installs Python 3.12 and the package versions listed in `requirements.txt`.

## Inputs

| Input | Required? | Description |
| --- | --- | --- |
| Images | Required | Brightfield RGB TIFFs (8 bits per channel), one gland per file, named `<ID>.tif` (e.g. `101.tif`). One folder per batch. |
| Sample key | Required for batch runs | Tab-separated text file, one row per image (see below). |
| Pixel size | Required | µm per pixel, measured for your microscope and camera. Given in the sample key. |
| Pregnancy mode | Required | Whether each gland is from a pregnant mouse. Given in the sample key or for the whole run. |

### Sample preparation

BuDDI was developed on the fourth inguinal mammary gland. Glands were fixed in Carnoy's fixative (60% ethanol, 30% chloroform, 10% glacial acetic acid) overnight, washed with 70% ethanol, and stained in Carmine-Alum solution (0.2% carmine dye + 0.5% aluminum potassium sulphate) for 24 hours, then dehydrated through ethanol washes and xylene incubation. Glands prepared or stained differently may give different results; check the overlays carefully.

### Sample key

A tab-separated text file with a header row (see `examples/example_key.tsv`):

```
pixel_size_um	ID	genotype	age	group	pregnant
2.61	101	WT	6wk	WT_6wk	no
2.61	102	mutant	6wk	mutant_6wk	no
2.14	103	WT	pregnant	WT_preg	yes
```

| Column | Required? | Contents |
| --- | --- | --- |
| Column 1 | Required | Pixel size in µm per pixel (e.g. `2.61`). Any header name. |
| Column 2 | Required | ID matching the image file name (e.g. `101` for `101.tif`). Must be unique. Any header name. |
| `pregnant` | Optional | `yes` or `no` for every sample. If absent, the mode is set once for the whole run. |
| Other columns | Optional | Any information (e.g. genotype, age, group). Copied into every output table. |

The column names `gland`, `batch`, `um_per_px`, `image_file` and `pregnancy_mode` are reserved.

### Pixel size

The pixel size is required because BuDDI's rules are physical sizes (for example, a bud protrudes 28–225 µm). A wrong pixel size changes the counts as well as the measurements. Measure it for your own microscope and camera, for example from an image of a stage micrometer (in Fiji: draw a line over a known distance, then *Analyze → Set Scale*).

BuDDI was developed on images taken with a Zeiss Stemi 2000-C stereo microscope and a Zeiss Axiocam 105 color camera, with pixel sizes of 2.61 µm per pixel (4X tiles) and 2.14 µm per pixel (single 5X fields). The 2.61 µm per pixel images were stitched from overlapping tiles (3 × 2 pattern) aligned using the TrakEM2 function in Fiji v2.16.0; stitching without rescaling keeps the pixel size of a single tile. Do not use these values for images from a different setup. They are listed in `examples/example_pixel_sizes.tsv` for reference; BuDDI does not read this file, so enter the pixel size in column 1 of the sample key. BuDDI warns if a pixel size is outside the tested range of 2.0–3.0 µm per pixel. Compare results only between images taken at the same pixel size.

### Pregnancy mode

The two modes differ only in how the lymph node is detected and masked. Every other step and threshold is identical.

| Mode | Lymph node rule | Use for |
| --- | --- | --- |
| Non-pregnancy | A large region (≥ 0.27 mm²) that is dark in the green channel (optical density > 0.75) | Virgin and non-pregnant glands |
| Pregnancy | The same, and the region must also contain a core (≥ 0.05 mm²) that is dark in the red channel (optical density > 0.55); the mask is limited to within 300 µm of that core | Glands from pregnant mice |

In both modes a 65 µm margin around the lymph node is excluded. In pregnant glands, dense alveolar epithelium can be as dark as the lymph node in the green channel; the lymph node absorbs red light, whereas carmine-stained epithelium lets it through.

## Running BuDDI

### On a SLURM cluster

```bash
conda activate buddi
python Step01_setup.py                # asks for the sample key, image folders and run folder
bash Step02_run_BuDDI.sh runs/<run>   # submits one job per batch, then combines the results
```

Step01 checks every image against the sample key and reports images missing from the key and key IDs with no image. It splits any batch that mixes pixel sizes or modes, asks you to confirm the pixel sizes, and saves the run settings in `<run>/config/`. It also writes `config/rerun_Step01.sh`, which recreates the same setup without the questions.

Step02 submits one job per batch, using the CPUs, memory and time set in Step01, then a job that combines the results once every batch has finished.

To re-run one failed batch (e.g. batch 2): `bash Step02_run_BuDDI.sh runs/<run> 2`, then `bash Step02_run_BuDDI.sh runs/<run> merge`.

For site-specific SLURM options (e.g. email notifications), copy `site.conf.example` to `site.conf` and edit it. `site.conf` is not tracked by git, so your email address and account stay out of the repository.

### Without SLURM

```bash
python BuDDI.py --file-list images.txt --key key.tsv --out results
python BuDDI.py *.tif --um-per-px 2.61 --pregnant no --out results
```

Run `python BuDDI.py --help` for all options.

### Adjustable thresholds

| Option | Default | Meaning |
| --- | --- | --- |
| `--min-bud-um` | 28 | Smallest protrusion counted as a bud (µm) |
| `--max-bud-um` | 225 | Largest protrusion counted as a bud (µm) |
| `--max-tertiary-um` | 1200 | Longest terminal branch counted as a tertiary (µm) |
| `--sensitivity` | off | Re-runs counts over a range of bud-size limits |

Report any changes to the defaults. All other thresholds are fixed and listed, with their values, in the Parameters sheet of every results workbook.

## Outputs

```
<run>/results/NN_<batch>/   BuDDI_results.xlsx
                            BuDDI_per_gland.tsv, BuDDI_tertiaries.tsv, BuDDI_buds.tsv,
                            BuDDI_other_branches.tsv, BuDDI_branch_points.tsv
                            BuDDI_<ID>_overlay.tif, BuDDI_<ID>_branchpoints.tif  (+ _preview.jpg)
                            BuDDI_group_report.png/.pdf, BuDDI_group_stats.xlsx  (if a group column is set)
                            BuDDI_provenance.json
<run>/combined/             the five .tsv tables combined across all batches + BuDDI_provenance_merged.json
<run>/logs/                 one log per batch
```

| File | Contents |
| --- | --- |
| `BuDDI_results.xlsx` | Summary per gland, one sheet per branch type, branch points, parameters and provenance |
| `BuDDI_*.tsv` | The same results as tables for statistical analysis: one row per gland (or per bud, tertiary branch, etc.), with the sample key columns first |
| `BuDDI_<ID>_overlay.tif` | Branch types drawn on the image (red = tertiary, blue = other, yellow/orange = bud) |
| `BuDDI_<ID>_branchpoints.tif` | Branch points drawn on the image (circle = junction, dot = bud origin, red X = crossing, not counted) |
| `*_preview.jpg` | Smaller copies of the overlays for quick checking |
| `BuDDI_group_report.png/.pdf`, `BuDDI_group_stats.xlsx` | Results by group with group means and statistical tests, if a group column is chosen |
| `BuDDI_provenance.json` | Record of how the results were produced (see Reproducibility) |

All x/y positions are pixel coordinates in the original TIFF (top-left origin, as in Fiji).

**QC flag.** In batches of three or more glands, the log flags any gland whose duct stain contrast differs from the batch median by more than 25%. Check its overlay, as much paler or darker staining changes what is detected.

### Measurements

| Feature | Measured |
| --- | --- |
| Branch points | Count (duct junctions + bud origins; crossings listed but not counted) and position |
| Tertiary branches | Count, length, width, number of buds |
| Buds | Count (on tertiary or other branches), protrusion, length, area |
| Other branches | Count, length, width, number of buds |
| Whole image | Branched area, total tree length, and densities per mm² of branched area |

Each branch is listed individually, and each gland is summarised (counts, medians and densities). Lengths are in µm per branch and mm per gland. Width is the median duct width along the branch.

## Definitions

Full definitions and every threshold are in the header of `BuDDI.py` (also shown by `python BuDDI.py --help`).

| Term | Definition |
| --- | --- |
| Bud | A short terminal protrusion, 28–225 µm beyond the outer wall of the duct it sits on. Where a branch ends in a fork of two short arms, the straighter arm continues the branch and the other arm is a bud. |
| Tertiary branch | After buds are removed, a terminal branch with a free tip inside the image, up to 1.2 mm long. |
| Other branch | All other ducts, including branches whose tip is cut off by the image edge or lymph node. |
| Branch point | A duct junction (three or more segments meet, buds removed) that is not a crossing, plus each bud origin. |
| Crossing | A junction where two ducts pass over each other: an X, a split X, or two ducts running together for up to 400 µm and splaying apart. Not counted. |
| Branched area | The outline of the ductal tree with gaps of up to 1 mm closed, limited to tissue, excluding the lymph node. |
| Total tree length | Tertiary + other + bud centre-line length. |

## How the branch-type rules were set

The rules were designed from whole-mount images manually scored by a researcher using these conventions:

1. Buds are short protrusions from a parent branch and have a free tip (terminal end).
2. Tertiary branches have a free tip that lies inside the image (not at the image edge or the lymph node).
3. Where a branch ends in two short arms, the straighter arm continues the branch to its tip and the other arm is counted as a bud.

After buds and tertiaries were identified, every other stretch of duct was labelled as an "other" branch. The manual scoring was used to set the tertiary branch limit of 1.2 mm and the bud range of 28–225 µm. All branch-type and branch-point overlays were reviewed by eye next to the raw carmine-stained image.

## Validation

BuDDI was validated against blinded manual counts. Branch points and branch types were counted by hand in 24 regions of 1 × 1 mm, placed at random, from 12 wild-type glands at several developmental stages, including mid-pregnancy. The counter was blinded to sample identity and pipeline output. The same counting rules were applied to the manual and pipeline counts: buds, tertiary branches and other branches were counted if any part lay inside the region, with other branches followed as continuous lines through branch points; branch points were counted if they lay inside the region, and duct crossings were not counted. Agreement was assessed with Pearson's correlation coefficient (r) and the ratio of mean pipeline to mean manual counts.

In non-pregnant glands (20 regions, 2.61 µm per pixel), BuDDI counts correlated strongly with manual counts for branch points (r = 0.93) and total branches (r = 0.91), and moderately for buds and tertiary branches (r = 0.73). BuDDI counted more than the manual counter for every measure, most for buds (about 1.8×). Only four regions from mid-pregnancy glands (2.14 µm per pixel) were scored, too few for reliable correlations; in these, BuDDI also counted more than the manual counter for every measure, including buds (about 1.5×).

| Measure (non-pregnant glands, 20 regions) | Pearson r | Ratio (pipeline ÷ manual) |
| --- | --- | --- |
| Branch points | 0.93 | 1.27 |
| Total branches | 0.91 | 1.39 |
| Buds | 0.73 | 1.81 |
| Tertiary branches | 0.73 | 1.09 |
| Other branches | 0.50 | 1.28 |

## Limitations and known issues

- **Check every overlay.** Users are responsible for checking the overlays against the raw image before using the results.
- **Stain intensity.** Results depend on stain intensity. Use the QC flag and overlays to check outliers.
- **Tracing errors.** Thick ducts that are faint at their centre, folds, bubbles, debris, blood vessels and other non-epithelial tissue in the fat pad can be traced incorrectly or counted as ducts.
- **Branch hierarchy.** "Other" branches include primary and secondary branches, plus some low-confidence tertiary branches where ducts overlap.
- **Duct width.** Width is measured but has not yet been validated.
- **Magnification and pixel size.** Only two magnifications have been tested: 4X stitched images (2.61 µm per pixel), on which the thresholds were set, and 5X single fields (2.14 µm per pixel). Compare results only between images taken at the same pixel size.

## Reproducibility

Every output folder records the BuDDI version, git commit, script MD5, package versions, the command line, the SLURM job ID, and the MD5 of every input image and of the sample key. The analysis has no random steps: the same image, pixel size and mode always give identical numbers. The only batch-dependent output is the QC flag, which compares each gland with its batch median.

Only commit code to the repository: `runs/`, image files and `site.conf` are ignored by git.

## Citation

If you use BuDDI, please cite the associated publication (under review; citation to be added on publication), and the software it builds on: OpenCV (Bradski, 2000), scikit-image (van der Walt et al., 2014) and NetworkX (Hagberg et al., 2008).

## Use of AI tools

BuDDI's code was written with AI assistance (Claude Opus 5.5, Anthropic, accessed through claude.ai in 2026). The authors designed the analysis; defined the biological rules (branch points, buds, tertiary branches, the 1.2 mm tertiary limit and the branched area); calibrated the thresholds against manually marked examples; decided each change between versions; checked the overlays after every change; and validated the output against blinded manual counts. The authors reviewed the code and take responsibility for it.

## Licence

BuDDI is free software released under the GNU General Public License v3.0 (GPL-3.0). See [`LICENSE`](LICENSE) for the full text.

## Contact

Please open an issue on this repository.

## References

- Bradski, G. (2000). The OpenCV Library. *Dr. Dobb's Journal of Software Tools*.
- Hagberg, A. A., Schult, D. A. & Swart, P. J. (2008). Exploring network structure, dynamics, and function using NetworkX. *Proceedings of the 7th Python in Science Conference*, 11–15.
- van der Walt, S. et al. (2014). scikit-image: image processing in Python. *PeerJ*, 2, e453.
