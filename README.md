# sci-Plex Explorer v1

An interactive, web-based view of the sci-Plex 3 single-cell drug perturbation
screen: 188 compounds, 4 doses, 3 cancer cell lines (A549, MCF7, K562).
Course project for BMI 706, Data Visualization for Biomedical Applications.

**v1** combines the full explorer with v0: the single-cell view draws every one of
the 680,036 cells (as v0 did) instead of a sample, vehicle (control) cells can be
shown or hidden, a drug can be found by name, and **12,917 genes** (every human gene
detected in at least 1% of cells) can be selected, not only the 60 featured ones. Both data files were rebuilt
from `sciplex3_pca_umap.h5ad` with `preprocessing/preprocess.py`.

**Live prototype:** https://jingyiwang6.github.io/BMI706_Final_Project/

Team: Yiyang Zhang, Jingyi Wang, Zihan Zhou, Xiaofeng Li

## Implementation

- **Preprocessing:** Python with Scanpy and AnnData. The script reads our
  `.h5ad` file directly and writes one small data file for the browser.
  - You can download the original h5ad file `sciplex3_pca_umap.h5ad` from this google drive link: https://drive.google.com/file/d/1isXvueufPFgCe8HElacJiqcsbHbQSwIm/view?usp=sharing.
    - The data was downloaded from the https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4150378 and processed using the jupyter notebooks in the `data_preprocess` folder.
  - The notebook  `data_preprocess/sciPlex3_combine.ipynb` combines these files into an AnnData object. Then `data_preprocess/sciPlex3_preprocess.ipynb` removes cells with fewer than 200 detected genes and genes detected in fewer than three cells, and selects 3,000 highly variable genes. Counts are normalized and log-transformed before computing 50 principal components, a 15-neighbor graph, and a 2D UMAP. The resulting `sciplex3_pca_umap.h5ad` supplies the coordinates and metadata.
- **Visualization:** JavaScript with Plotly.js. Two linked plots; a selection
  in one updates the others.
- **Deployment:** GitHub Pages. The site is static; nothing is computed at
  view time and the full expression matrix is never loaded in the browser.

## What it shows

Two linked views share one selection (cell line, drug, gene, dose), shown in
the bar at the top.

| View | Shows | Click to |
|---|---|---|
| Single cells (top) | Every cell on the UMAP, with the v0 controls: color by cell line, compound, dose or the selected gene (sampled cells); filter by cell line, compound and dose; show or hide vehicle cells in gray. Drag to pan, scroll to zoom. | Click a cell to show its cell line in the heatmap; the filters also set the cell line and drug of the heatmap |
| Dose x gene (bottom) | For the selected drug and cell line: change vs vehicle of each gene at each dose. Red is up, blue is down. | Pick a gene and dose |

The Gene box above the heatmap selects a gene by name. Hovering a
mark shows its value and the number of cells behind it.

## Tasks supported

1. **Compare compounds within a cell line.** Pick drugs in turn and compare their dose x gene matrices.
2. **Compare responses across cell lines.** Switch the Cell line filter and compare the matrix.
3. **Explore dose-dependent responses.** The dose x gene matrix, and the UMAP colored by dose.
4. **Explore single-cell heterogeneity.** Color the cells of the selected drug by gene expression or by dose.
5. **Assess evidence.** Cell counts in every tooltip, and empty rings for conditions with too few cells. There is no dedicated QC view.

## Run locally

Open `index.html` in a browser, or serve the folder:

```bash
python -m http.server 8000
```

No internet connection is needed: Plotly.js is bundled in `lib/`.

## Files

| Path | Role |
|---|---|
| `index.html`, `style.css`, `app.js` | The application (JavaScript, Plotly.js) |
| `lib/plotly-2.35.2.min.js` | Plotly.js 2.35.2 (MIT license) |
| `data/data.js` | Per-condition averages, plus sampled cells with gene expression |
| `data/cells.js` | UMAP position, cell line, drug and dose of every cell (v1) |
| `data/genes/NNNNN.js` | One file per searchable gene (v1, 12,917 files, 387 MB), loaded when the gene is selected |
| `preprocessing/preprocess.py` | Scanpy script that builds `data/data.js` and `data/cells.js` |
| `preprocessing/requirements.txt` | Python dependencies |

## Data and preprocessing

Source: sci-Plex 3, GEO [GSM4150378](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4150378)
(series GSE139944).

Our input is one AnnData file, `sciplex3_pca_umap.h5ad` (5 GB, not stored in
this repository). It was built with Scanpy from three GEO files (the UMI count
matrix, `pData` and the gene annotations) and holds:

- `obs`: the GEO cell annotations (cell line, drug, dose, vehicle, replicate, time point, pathway);
- `layers['counts']`: raw UMI counts for 798,538 cells and 65,090 genes;
- `obsm['X_umap']`: UMAP of all cells (3,000 highly variable genes, 50 principal components, 15 neighbors).

`preprocess.py` runs directly on that file:

```bash
pip install -r preprocessing/requirements.txt
```

```bash
python preprocessing/preprocess.py path/to/sciplex3_pca_umap.h5ad
```

It reads the counts in chunks of 20,000 cells, so the matrix is never fully in
memory; a run takes about one minute. Steps:

1. Keep cells treated for 24 h that have a cell line and a treatment; drop mouse genes.
2. Normalise each cell to 10,000 counts (`scanpy.pp.normalize_total`).
3. Average per cell line x drug x dose and take log2(1 + mean): the **expression level**. The same is done for each of the two replicates.
4. Subtract the vehicle level of the same cell line: the **expression change**.
5. Select the 60 genes shown: expressed genes with the largest mean absolute change.
6. Keep a random sample of single cells (25 per condition, 1,500 vehicle cells per cell line) with their UMAP position, cell line, drug, dose and expression of the 60 genes.
7. (v1) For every gene detected in at least 1% of the kept cells (`--gene-min-frac 0.01`), write `data/genes/NNNNN.js`: its expression level in every condition and replicate, and its expression in the sampled cells (zlib-compressed, base64). The page loads only the selected gene.
8. (v1) Write the UMAP position, cell line, drug and dose of every kept cell to `data/cells.js`. Both files use raw UMAP coordinates and the same drug numbering.

Conditions with fewer than 5 cells are left empty. The shipped data were
built from 680,036 cells; all are drawn, and 60,863 sampled cells carry gene expression.

Options: `--n-genes 60`, `--genes CDKN1A,MKI67` (always include these genes),
`--cells-per-condition 25`, `--min-cells 5`. If the file has no
`obsm['X_umap']`, or with `--recompute-umap`, the script runs the Scanpy UMAP
pipeline on the sampled cells instead.

## Deploy and release

1. Push this folder to the `main` branch of a GitHub repository.
2. In the repository: Settings, Pages, Source "Deploy from a branch", branch `main`, folder `/ (root)`.
3. After a minute the site is at `https://YOUR-USERNAME.github.io/YOUR-REPO/`. Put that URL at the top of this file.
4. Tag the release:

```bash
git tag -a v0.1 -m "Prototype for the user study"
```

```bash
git push origin v0.1
```

Then on GitHub: Releases, "Draft a new release", choose tag `v0.1`, publish.

When `app.js`, `style.css` or the files in `data/` change, raise the `?v=` number in
`index.html` so browsers do not show a cached copy.

## Known limitations

- 12,917 genes can be selected; genes detected in fewer than 1% of cells are left out. The dose x gene matrix shows the 60 featured genes (chosen from the data), plus the selected gene as an extra column.
- Gene files are loaded with `DecompressionStream`, which needs a recent browser (Chrome 80+, Firefox 113+, Safari 16.4+).
- Values are averages over cells; with few cells in a condition they are noisy. Check the cell count in the tooltip.
- Positions on the UMAP are for orientation. Distances between clusters are not quantitative.
- Each dose has two replicates, so no error bars are drawn.
- The 72 h subset of A549 in the original data is not included.

## Use of AI tools

The preprocessing script and the front-end code were written with the help of
an AI coding assistant (Claude, Anthropic) and reviewed by the team.  <!-- TODO: adjust to the course policy -->

## References

Srivatsan, S. R., et al. (2020). Massively multiplex chemical transcriptomics at
single-cell resolution. *Science, 367*(6473), 45–51. https://doi.org/10.1126/science.aax6234

NCBI Gene Expression Omnibus. GSE139944; GSM4150378: sciPlex3_A549_MCF7_K562_screen.
