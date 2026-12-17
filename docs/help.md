# Mutation Cluster Proximity Pipeline — Help

## Getting Started

### Input Files

The pipeline requires two input data files. Use the **Browse** buttons on the Pipeline tab to select each one — the app copies the file into the correct folder automatically, validates that it actually has the expected columns (not just the right file extension), and never overwrites your existing file until the new one is confirmed valid:

| Input | Description | Source |
|-------|-------------|--------|
| **COSMIC** | Mutant Census TSV (~600 MB) | [COSMIC](https://cancer.sanger.ac.uk/cosmic) |
| **PTMD** | Disease-associated PTMs TSV | [PTMD 2.0](https://ptmd.biocuckoo.cn/download.php) |

Each input folder should contain exactly **one** file. Browsing a new file replaces the previous one.

**ClinVar (optional):** needed only with ClinVar as the mutation source (see **Mutation source** below). Download `variant_summary.txt.gz` from [ClinVar's FTP site](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/) and pick it with **Browse** next to ClinVar. It works zipped or unzipped (about 4 GB unzipped, so copying it in takes a moment). Replace it with a newer download the same way.

**PhosphoSitePlus (optional):** PTM Proximity can use a PhosphoSitePlus download as its PTM sites instead of PTMD (see **PTM source** below). Click **Browse** next to PhosphoSitePlus and pick the download *folder*. The app finds the files it needs by their columns (not their names), checks them, and copies them in. The `*_site_dataset` files are required, and `Disease-associated_sites` is optional. A newer download can replace an older one the same way.

A third input — the **14-3-3 confirmed interactors** spreadsheet — is bundled with the app rather than something you provide. It's small and rarely updated, so it isn't part of the Input Files section.

Before a run starts, the app also checks that your chosen output files aren't locked (e.g. open in Excel) and that your COSMIC/PTMD files pass the same content checks as the Browse dialog — so problems are caught upfront rather than partway through a run.

---

## Pipeline Modes

### PTM Proximity (default)

Finds recurrent cancer mutations that cluster in 3D space near post-translational modification (PTM) sites. Runs all 4 steps.

**PTM source:** a toggle under the mode selector picks where the PTM sites come from:

- **PTMD** (default): PTMD 2.0's disease-associated PTM sites.
- **PhosphoSitePlus**: every human site in your PhosphoSitePlus download, with each site's evidence counts (LTP, HTP, CST) and any disease associations. This is many more sites than PTMD, so runs take longer.

Each source writes its own output files (PhosphoSitePlus's start with `psp_`), so running one never overwrites the other.

**PhosphoSitePlus filters** (shown only when PhosphoSitePlus is selected) narrow which sites are used, before any other step runs:

- **LTP** and **HTP**: inclusive ranges for each site's evidence counts. The default is 0 to no limit, which keeps every site; leave the maximum blank for no upper limit.
- **Disease-associated sites only** (off by default): keeps only sites PhosphoSitePlus lists a disease for. Needs the `Disease-associated_sites` file.

The run log records the filters used and how many sites they kept.

### Mutation Clustering

Finds recurrent cancer mutations that cluster together in 3D space, with no PTM requirement. Runs all 4 steps; step 4 annotates with PolyPhen-2, AIUPred, and InterPro only (14-3-3 and kinase predictions are PTM-site-specific and don't apply here).

### Single Protein

Analyze a single protein by selecting its CIF structure file. The UniProt ID is auto-detected from the file, or you can enter one directly if it isn't. Results can be appended to an existing output database.

Accepts the same **Cutoff**, **Min pLDDT**, and **Max PAE** settings as the main pipeline. **Min samples** is also available, but can only tighten the hotspot threshold already applied when the input TSV was built — mutations below that original threshold aren't in the data to filter in the first place. If you are planning on appending this data to the output database, it is recommended you do not change these variables so they are consistent with the rest of the database.

---

## Pipeline Steps

### Step 1: Filter and Merge Data

Merges PTM sites (PTMD's disease-associated sites, or every PhosphoSitePlus site) with the mutation source's recurrent mutations. With COSMIC, a mutation must appear in at least a minimum number of distinct samples (3 by default — configurable via the **Min samples** field) with confirmed somatic status to be included. With ClinVar, the same field is the minimum number of ClinVar submitters.

**Mutation source:** PTM Proximity and Mutation Clustering can take their mutations from COSMIC (the default: recurrent somatic cancer mutations) or from ClinVar (missense variants from any disease). For ClinVar, the **ClinVar classes** checkboxes choose which classifications count — Pathogenic and Likely pathogenic by default (about 4,400 genes; about 2,200 meet the default Min samples of 3). Adding Uncertain significance makes the run far larger. Only GRCh38 single-residue substitutions are used, and a mutation's count is the number of ClinVar submitters, summed over variants giving the same protein change. Each source has its own output files (ClinVar's start with `clinvar_`), and the Results tab has a matching **COSMIC / ClinVar** toggle. Count columns keep their names ("Patients", "Total gene pts") but hold ClinVar submitter counts.

### Step 2: Download Structures

Fetches AlphaFold CIF structure models and PAE (Predicted Aligned Error) files for each protein. Downloaded files are cached in `cif_models/` and reused on subsequent runs; the pipeline checks AlphaFold DB for a newer model version each time and re-downloads only what's changed.

### Step 3: Find Nearby Mutations

Computes 3D distances between PTM sites and mutation hotspots using the AlphaFold structures. The default distance cutoff is **10 Ångströms** (configurable via the **Cutoff** field), with optional **Min pLDDT** and **Max PAE** filters to exclude low-confidence structural regions and low-confidence residue pairs.

### Step 4: Annotate Results

In PTM Proximity mode, adds five types of annotations to each PTM site:

- **14-3-3 binding predictions** — Queries the 14-3-3-Pred API and cross-references experimentally confirmed interactors (Ser/Thr sites only)
- **PolyPhen-2 scores** — Queries myvariant.info for pathogenicity predictions on each mutation
- **Kinase predictions** — Uses the Kinase Library to predict the top 5 upstream kinases for each phosphorylation site (Ser/Thr/Tyr sites only). It runs in its own environment, which the first run sets up automatically (about a minute). If that fails, the log says why, and those sites are retried on the next run.
- **AIUPred disorder predictions** — Predicts intrinsic disorder and disordered-binding-region propensity, both for the PTM residue and for each nearby mutation's residue. Scores are computed on your computer using the AIUPred package, which runs in its own environment. The first run downloads it (PyTorch, a few minutes); the log says "downloading dependencies" while this happens. Proteins with no usable AlphaFold sequence, or every protein if the local setup fails, use the AIUPred web server instead. A protein neither can score gets blank score columns and blank Disordered?/Binding? flags (never "no", which would mean "scored, and not disordered"), isn't cached so the next run retries it, and the reason is printed at the end of step 4 and written to `Output/logs/aiupred_failures.tsv`.
- **InterPro functional domains** — Queries the InterPro REST API for curated domain/family/site entries on each protein, then reports which entry (if any) contains the PTM site's or mutation's specific residue position

Mutation Clustering mode also runs this step, applying the PolyPhen-2, AIUPred, and InterPro annotations above to the anchor mutation and its nearby mutations — 14-3-3 and kinase predictions are skipped, since both require a curated PTM site that this mode has no concept of.

These annotations run at the same time rather than one after another, so step 4 takes about as long as its slowest annotation. Its progress bar shows their average. The 14-3-3 predictions are the slowest to fetch (about 7.5 seconds per protein, and only proteins with a Ser/Thr site are requested). In PTM Proximity mode they're fetched in the background during steps 2–3, and step 4 fetches whatever wasn't reached. Pausing or cancelling the pipeline pauses or stops that background fetch too. On a first run over many new proteins, local AIUPred scoring can take as long (roughly 1,000 residues per second on a CPU, so a couple of thousand proteins take around half an hour); its scores are cached, so later runs skip it.

---

## Understanding the Output

### File Encoding

All output TSVs (`ptm_mutation_proximity_db.tsv`, `mutation_cluster_db.tsv`, and their `_long.tsv` companions) are UTF-16 encoded. This is deliberate: it's the encoding Excel reliably auto-detects as tab-delimited when a file is opened directly (double-clicked), unlike plain UTF-8 with or without a BOM. If you're reading these files programmatically instead (pandas, R, etc.), specify the encoding explicitly, or you'll get a decode error or garbled columns: `pd.read_csv(path, sep="\t", encoding="utf-16")` in pandas, or `read.delim(path, fileEncoding="UTF-16")` in R.

### Results Tab

A **PTM Proximity / Mutation Clusters** toggle at the top switches which mode's results are shown. In PTM Proximity, a second **PTMD / PhosphoSitePlus** toggle switches between the two PTM sources' results, if you've generated both. Columns only one source fills in (such as LTP/HTP for PhosphoSitePlus) are hidden while the other source is shown. Each shows two linked tables: PTM Proximity mode shows **PTM Sites** (one row per PTM site) and **Mutation Details** (one row per nearby mutation, for whichever PTM site is selected above); Mutation Clustering mode shows the equivalent **Anchor Mutations** and **Nearby Mutations** tables. All four tables have far more columns than are shown by default; click **Columns** on any table to show/hide columns, and hover the **?** badge next to any column name for an explanation of exactly what it means and how it's computed. That in-app reference is the authoritative, up-to-date column list — it isn't duplicated here since column definitions change more often than this document does.

**Hotspot p-values.** The PTM Sites table has **Hotspot p** and **Hotspot FDR** columns. They test whether the PTM site sits in a 3D mutation hotspot, meaning more mutated patients within 10 Å than chance would give for that protein. The Mutation Details table has the same values for each mutation's own residue (**Mut hotspot p/FDR**) and repeats the PTM site's. FDR < 0.05 marks a significant hotspot. To keep only those rows, use the **Filter** button with **Hotspot FDR < 0.05**; rows without a value are dropped by that filter. The values come from the same permutation test as the Heatmaps tab's hotspot significance heatmap (see Methods). In Mutation Clustering mode the Anchor table has the same **Hotspot p** and **Hotspot FDR** columns for the anchor mutation's residue, and the Nearby Mutations table has **Mut hotspot p/FDR** for each nearby mutation and repeats the anchor's (hidden by default). They're filled in by Steps 1 and 3, so results from before this feature need those steps re-run. A protein with fewer than two mutation hits shows them blank.

Large tables are shown 2,000 rows at a time, with ◀ / ▶ page buttons below them. A Mutation Clustering run with Min samples 1, for example, can produce over 200,000 anchor mutations. Search, filters and column sorting always cover every row, not just the page on screen. Results load in the background, so the app stays usable while a large run's files are read.

The **Export** button on the Mutation Details table writes every row matching the active search and filters, in the current sort order and across all pages, to a TSV in the output folder. It uses the same UTF-16 encoding as the pipeline's own output files.

### Mutation Tags

Mutations shown in the PTM Sites table's raw mutation-list columns include inline tags:

- **(isoform?)** — The mutation couldn't be placed on the canonical sequence AlphaFold models (it sits in sequence only another isoform has, or no isoform explains its reference residue), or its reference amino acid doesn't match the structure at this position. Mutations COSMIC numbers by a different isoform are otherwise moved to their canonical position automatically; the **COSMIC label** column shows COSMIC's own label for any mutation that was moved. The same check runs for ClinVar mutations, and for ClinVar results that column reads **ClinVar label**. The method is described in full in `docs/methods.md`.
- **(PP:D,0.999)** — PolyPhen-2 prediction: **D** = Probably Damaging, **P** = Possibly Damaging, **B** = Benign. The number is the confidence score (0-1)
- **(PAE:2.1)** — AlphaFold's Predicted Aligned Error for the residue pair. Lower = higher structural confidence

### Kinase Predictions

Format: `KINASE(log2_score, percentile%)`

- **Log2 score** — Raw motif match strength (higher = better match, can be negative)
- **Percentile** — How the score ranks against a background phosphoproteome (e.g. 95% means better than 95% of all known phosphosites for that kinase)

Only phosphorylation sites (Ser/Thr/Tyr) receive kinase predictions. Other PTM types will have a blank kinase predictions column.

### AIUPred Disorder Scores

A 0-1 score; above 0.5 is treated as "yes" for the corresponding Disordered?/Binding? column. A residue with no score leaves both its score and its yes/no column blank. **General** disorder is intrinsic disorder propensity; **binding** disorder specifically flags regions predicted to be disordered in isolation but become ordered upon binding a partner protein.

### Visualization Tab

Selecting a PTM site (or anchor mutation, in Mutation Clustering mode) in the Results tab and clicking **Visualize** draws a lollipop (needle) plot of its nearby mutations here, colored by PolyPhen-2 classification — or pick one directly via the tab's own search/dropdown. The dropdowns list at most 500 entries, so for a large run, type in the search box to narrow them down. A **Data** toggle switches between PTM Proximity and Mutation Clusters results, independent of whichever mode the Results tab is currently showing.

- **View: Single PTM / Whole protein** — Single PTM shows one site's lollipop plot; Whole protein stacks every PTM site/anchor mutation on that protein into one scrollable view, each with its own domain map.
- **Show: All mutations / Unique per position** — All mutations lists every substitution individually; Unique per position collapses same-residue substitutions into one merged lollipop (colored by the most severe PolyPhen class among them).
- Each plotted cluster shows its total and unique mutation counts on the left for quick reference, and a domain map (from InterPro) above the lollipop marks functional domains and the PTM/anchor position.
- **Save PNG** exports the current plot to the output folder.

---

## Structure Heatmaps

**Source: Database / Upload CIF file** — Database (the default) works from a list of proteins by gene symbol or UniProt accession, resolving each against AlphaFold DB. Upload CIF file instead exports a single specific `.cif` you already have — e.g. a seeded [AlphaFold Server](https://alphafoldserver.com) prediction you generated yourself via the CIF Variance tool's **Generate AlphaFold Seeds JSON** option, if a particular seed looked better than the canonical model and you want heatmaps/coordinates for that one instead. Nothing is downloaded and nothing is added to the shared structure cache; the Proteins list doesn't apply, and the file is always treated as single-fragment. The UniProt ID field auto-fills from the CIF's own metadata when possible — edit it if detection fails or looks wrong. You can select several CIF files of one protein at once; only the hotspot significance heatmap uses more than the first. Every option below applies the same way regardless of source.

Exports alpha-carbon coordinates for every residue of one or more proteins, plus ready-to-open ChimeraX scripts. This tab is separate from the Pipeline modes and doesn't use their outputs: it works from any protein you list, or from one CIF you upload. Each protein is added by **gene symbol** or **UniProt accession** to a list (**+ Add** button or Enter), then exported as a batch with the same options applied to every one. Each entry is validated as soon as you add it: the gene/UniProt accession is resolved and checked against AlphaFold DB for a canonical entry, the same "catch it upfront" validation Radius Sweep's own gene list uses, so an unresolvable gene or a typo is rejected with an explanation immediately instead of only failing partway through a run. A protein spanning multiple AlphaFold fragments is still accepted (coordinates are exported for every fragment) but flagged with a warning, since the ChimeraX heatmap/marker scripts below are single-fragment only.

**Mutation source: COSMIC / ClinVar** — where the mutation counts come from, the same choice as on the Pipeline tab. COSMIC counts distinct patient samples from the COSMIC Mutant Census. ClinVar counts submitters on ClinVar's missense variants, over the classifications you tick under **ClinVar classes** (Pathogenic and Likely pathogenic by default). The count columns and heatmap attributes keep their `patients_*` names for either source, but a ClinVar run's color keys say "Submitters". ClinVar outputs are written with a `clinvar_` file prefix, so exporting the same protein from both sources keeps both sets of files side by side.

**PTM source: PTMD / PhosphoSitePlus** — which source **Mark PTM sites** reads its PTM positions from. It uses that source's Step-1 data, so run the Pipeline tab's Step 1 with the same PTM source first; if there is no data for the chosen source, the app asks before exporting without PTM markers. It only matters when **Mark PTM sites** is ticked. Scripts marked with PhosphoSitePlus sites are written with a `psp_` prefix so they don't overwrite PTMD-marked ones.

Each protein's output goes in its own `{gene}_{UniProt}/` folder (e.g. `TP53_P04637`) inside the **Output folder** (`Output/3D Modeling/` by default): `all_ca.tsv` (every residue's coordinates, plus its AlphaFold pLDDT confidence and a nearby-count column) and `mutation_ca.tsv` (the same columns, only at mutation positions from the chosen mutation source). If the AlphaFold structure for a protein is only a fragment (very large proteins are split by AlphaFold into multiple fragments), the app warns you upfront rather than silently analyzing an incomplete structure, and the ChimeraX outputs below are skipped for it.

**Heatmaps** — for single-fragment proteins, also produces ChimeraX scripts you can open directly to reproduce the view with no manual steps:

- **Mutation heatmap (patients within 10 Å)** (off by default) — colors the structure by the patient count (COSMIC) or submitter count (ClinVar) within 10 Å of each residue, a red heatmap, so a residue near a hotspot is colored even if it isn't mutated itself.
- **Mutation heatmap (patients at residue only)** (off by default) — colors the structure by the patient count at each residue's own position only, with no neighbors counted. Only mutated residues stand out; every other residue stays at the low color. It's written to its own script, so it can be used alone or alongside the 10 Å heatmap.

  The scale colors and two sub-options apply to both mutation heatmaps: **Log-scale** (compresses heavily skewed patient counts so lower-count regions stay visible instead of being crushed toward one flat color) and **Dim low-confidence residues** (fades each residue in proportion to how low its AlphaFold confidence is, so a hotspot in a poorly-modeled region reads as less certain than an equally hot one in a well-modeled region).
- **pLDDT heatmap** — colors the structure by AlphaFold's own per-residue confidence score, using the same color scheme AlphaFold DB itself uses.
- **Hotspot significance heatmap (permutation test)** — tests whether each residue has more mutated patients (COSMIC) or submitters (ClinVar) within 10 Å than chance would give. The counts are shuffled across the structure 9,999 times. Each residue's p-value is the fraction of shuffles that put at least as many patients around it, and a Benjamini-Hochberg FDR is taken across the protein. Residues are colored by that FDR on a fixed scale: white when not significant (FDR ≥ 0.05), then light to dark red from FDR 0.05 to 0.0001, the smallest value 9,999 shuffles allow. Every residue's p-value and FDR is also written to `hotspot_significance.tsv`. Below the checkbox, choose **Color by FDR** (the default) or **Color by p-value**. FDR corrects for testing every residue, so only about 1 in 20 red residues is expected to be a false alarm, but on long or lightly mutated proteins it can leave everything white. The p-value view shows weaker clusters FDR hides, but isn't corrected: about 5% of residues turn red by chance alone, so treat its red as a lead to follow up. It's written to its own script, `hotspot_significance_pvalue_view.cxc`, so both views can sit side by side. This is Dr. Piccolo's method (see Methods). Its p-values can differ slightly from his R output, because the shuffles are drawn by a different random number generator. With **Upload CIF file** you can select several CIF files of the same protein, such as AlphaFold Server seeds. Each is tested, and every residue's p-values are combined with the harmonic mean p-value. Per-structure values go to `hotspot_significance_by_structure.tsv`, and the heatmap is drawn on the first file. Expect a few seconds per protein.

Any combination of heatmaps can be on at once — each is written as its own script, since ChimeraX can only show one coloring at a time on a single open structure. Each heatmap script also draws an on-screen color key with a title label, so a screenshot of the view is self-explanatory. The key is a three-color gradient (low → middle → high), approximating the default red/AlphaFold scheme when colors haven't been customized, with a label at each color. For the mutation heatmaps the labels are 0, half the maximum, and the protein's actual maximum patient count. With the log scale on, the middle label is the count at the log scale's midpoint, and all labels are real counts. The pLDDT key always reads 0, 50 and 100.

**Markers** — layered on top of whichever heatmap(s) are generated (or a plain, uncolored structure if neither is), without overwriting the heatmap's own color at that residue:

- **Mark PTM sites** — a small sphere (green by default) at each known PTM site's position, from the PTM source chosen above. Requires the Pipeline tab's Step 1 to have been run at least once with that PTM source, since that's where PTM position data comes from.
- **Show mutation markers** — a colored stick (orange by default) at each mutation position from the chosen mutation source.

**Colors** — every heatmap's three scale colors (low → middle → high) and every marker's flat color can be changed. Click a color swatch (next to each option above) to open the OS color picker; the swatch always shows the current selection, and a **↺** button next to it resets that color (or a heatmap's three colors) back to the defaults. A heatmap keeps using ChimeraX's real named palette until you change any of its three colors. Only then does it switch to a custom scale built from your chosen colors, running from 0 to the maximum patient count (mutation heatmap) or from 0 to 100 (pLDDT), with the middle color at the halfway point.

When a run finishes, the results area on the right lists each exported protein with a ✓ (or a ✗ and the reason it failed) and an **Open folder** button that opens that protein's own folder.

**Output folder** — where the per-protein folders are written; defaults to `Output/3D Modeling/`. **Browse** changes it, **Reset** restores the default, and **Open Folder** opens it.

---

## Analysis Tools

A separate tab for two standalone structural-analysis tools, independent of the main pipeline modes above. A toggle at the top switches between them — each keeps its own settings and plot when you switch away and back. Set parameters, click **Run**, then **Save PNG** to export the resulting plot to that tool's own output folder. **Show Details** reveals a log panel with the tool's console output (elbow points, warnings, etc.).

Each tool has its own **Output folder** field, independent of the Pipeline tab's and of each other's — click **Browse** to change it, or **Open Folder** to jump straight to it in your file manager.

### Radius Sweep

Tests a range of distance cutoffs (not just one fixed value) for one or more genes/proteins, to see how the set of nearby mutations changes as the cutoff changes. At each radius it computes the average number of nearby mutations per PTM site, compares that against a random-placement baseline (mutations shuffled across the same protein), and marks the "elbow" of each curve — the point of diminishing returns.

- **Genes / UniProt IDs** — add one or more proteins, by gene symbol or UniProt accession (**+ Add** button or Enter). Each entry is validated upfront: it must already have hotspot mutation data (from PTM Proximity or Mutation Clustering mode's Step 1) and a downloaded AlphaFold structure (Step 2), or it's rejected with an explanation instead of failing later at Run. A protein spanning multiple AlphaFold fragments is accepted but flagged — only fragment 1 is analyzed, so results may be incomplete for it.
- **Radius range (Å)** — start, stop, and step size for the sweep (default 4–20, step 1). The proximity search re-runs at every radius in this range.
- **Min samples** — minimum distinct COSMIC samples for a mutation to count as a hotspot (default 3). This is computed live from the raw COSMIC file and is independent of whatever **Min samples** value the main pipeline's Step 1 used to build its intermediate file — it can only be tightened or loosened within what that file already contains.
- **Include unfiltered COSMIC comparison** — also sweeps every COSMIC missense mutation for the same genes, not just the recurrent hotspot ones, so hotspot-filtered results can be compared against the full mutation set at each radius. Produces a 4-panel plot instead of 2.
- **Output folder** — where `radius_sweep.tsv` and (via Save PNG) `radius_sweep_plot.png` are written; defaults to the app's main `Output/` folder.

**Reading the plots.** Every curve is one protein, drawn in the same color in every panel. The x-axis is the radius in Å: the distance, measured between alpha carbons, within which a mutation counts as "nearby" a PTM site.

- **Hotspot-Filtered Mutations (top left)** — the raw result. At each radius, it counts the distinct hotspot *residue positions* (positions mutated in at least **Min samples** distinct COSMIC samples) within that distance of a PTM site, then averages that count over all of the protein's PTM sites. The y-axis is "Avg Mutations per PTM Site". The legend gives each protein's number of hotspot positions.
- **Hotspot - Size Normalized (bottom left)** — the same curves divided by the protein's length in residues and multiplied by 1000, so the y-axis is "Avg Muts per PTM (per 1000 res)". A long protein naturally has more residues, and so more mutated positions, near any given site, which makes raw counts hard to compare across proteins. Normalizing puts proteins of different sizes on one scale. Use the top panel to see the actual counts for each protein and the bottom panel to compare proteins with each other.
- **Dashed lines** — a random-placement baseline for the same protein: the same number of mutated positions placed on randomly chosen residues (100 shuffles, averaged). A solid curve well above its dashed line means the hotspot mutations sit closer to PTM sites than chance would predict at that radius. Both panels have baselines; the bottom panel's are normalized the same way.
- **Diamonds and the red line** — each protein's *elbow*, the point of diminishing returns where adding radius stops adding many more nearby mutations (found on the raw curve, so diamonds appear only in the top panel). The red dotted vertical line is the average of the proteins' elbows. It is calculated once from the raw curves and drawn at the same position in the normalized panel below it, which is why only the top panel carries the "Avg elbow" label. The unfiltered panels have their own average elbow, calculated from the unfiltered curves. The gray dashed vertical line marks 10 Å for reference.
- **Right-hand panels (only with Include unfiltered COSMIC comparison)** — the same two plots repeated using every COSMIC missense mutation instead of only hotspots: "All COSMIC Mutations (unfiltered)" on top and "Unfiltered - Size Normalized" below.

Output is written to `radius_sweep.tsv` (raw per-radius data) in the Output folder above, and to `radius_sweep_plot.png` there too if you use Save PNG; elbow points and the average optimal radius are also printed to the run log.

### CIF Variance

Compares multiple AlphaFold CIF files for the *same* protein — e.g. different model versions, seeds, or predicted fragments — by aligning the structures to an iteratively-refined average reference and computing per-residue positional variance and pLDDT agreement, to see which regions of a prediction are most consistent or most uncertain across models.

- **Input folder** — directory containing two or more `.cif` files for the same protein (default `data/cif_comparison/`), set via **Browse**. A live count below the field confirms how many CIFs were found there.
- **Top N residues** — number of most structurally-variable residues to report (default 10).
- **Report range** — restrict the reported output to a residue range (e.g. start `50`, end `630`). Leave both blank to report every residue.
- **Align range** — use only this residue range for structural alignment, rather than the whole protein; defaults to the Report range if left blank. Useful for excluding disordered regions from alignment while still reporting their variance.
- **UniProt override** — UniProt accession to use for PTM/mutation cross-referencing; auto-detected from the CIF file if left blank.
- **Gene override** — gene symbol used to look up the UniProt ID from the pipeline's intermediate data, only consulted if the UniProt override above is left blank.
- **Output folder** — where the analysis output, any Save PNG plot, and any generated AlphaFold Seeds JSON are written; defaults to `Output/cif_variance/`.

Output (written to the Output folder above, `Output/cif_variance/` by default):

- **`variance_plot.png`** — per-residue positional variance and pLDDT (mean ± std) across structures, with PTM and mutation sites marked; the same plot shown in-app
- **`variance_data.tsv`** — per-residue variance, pLDDT stats, and PTM/mutation flags
- **`pairwise_rmsd.tsv`** — RMSD matrix between every pair of input structures

**Generate AlphaFold Seeds JSON** — writes a batch job file for [AlphaFold Server](https://alphafoldserver.com) requesting one separate prediction of a protein's sequence per seed (seeds 1 through the number in the **Seeds** field, 10 by default), using the same UniProt/gene resolution as the fields above. Upload it at alphafoldserver.com, then drop the resulting CIFs into the input folder above to compare their variance with this tool.

---

## Controls

### Stop / Resume / Cancel

- **Stop** — Freezes the pipeline immediately (mid-step). The process is suspended, not killed.
- **Resume** — Continues exactly where it was frozen. No data is lost or re-processed.
- **Cancel** — Kills the pipeline and restores the previous output file from a backup.

### Output Folder

The Output folder section (and the **Open Output Folder** button at the bottom of the Pipeline tab) is shared by all of the Pipeline tab's modes, since they read and write the same output DB files. It defaults to `Output/`. Use **Change** to pick a custom directory; **Reset** returns it to the default.

Radius Sweep and CIF Variance (Analysis Tools tab) and the Heatmaps tab each have their own **Output folder** field and **Open Folder** button too, independent of the Pipeline tab and of each other — Radius Sweep defaults to `Output/`, CIF Variance to `Output/cif_variance/`, and Structure Heatmaps to `Output/3D Modeling/`.

---

## Caching

The pipeline caches data to speed up subsequent runs:

| Cache | Location | Purpose |
|-------|----------|---------|
| Gene → UniProt mappings | `data/cache/uniprot_gene_mapping.tsv`, `data/cache/gene_to_uniprot_mapping.tsv` | Gene symbol / UniProt accession lookups |
| Isoform sequences | `data/cache/uniprot_isoform_sequences.tsv` | Every UniProt isoform sequence per protein, used to put COSMIC's mutation numbering onto the canonical AlphaFold sequence |
| CIF structures | `cif_models/` | AlphaFold structure and PAE files |
| 14-3-3 predictions | `data/cache/1433pred/` | Per-protein API responses |
| PolyPhen-2 scores | `data/cache/polyphen.tsv` | Per-mutation pathogenicity |
| Kinase predictions | `data/cache/kinase_predictions.tsv` | Per-sequence-window kinase scores |
| AIUPred disorder | `data/cache/aiupred_disorder.tsv` | Per-residue disorder/binding scores (computed locally; web server as fallback) |
| InterPro domains | `data/cache/interpro_domains.tsv` | Per-protein functional domain/family/site entries |

All caches are automatically populated on first run and reused on subsequent runs. Use **Manage Cache** on the Pipeline tab to clear individual caches (or all of them) and force fresh lookups.
