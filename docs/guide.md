# Misha Genome Browser — Usage & Architecture Guide

## 1. Per-Track Bin Size & Aggregation

Every signal track exposes its own **bin size** and **aggregation function** directly in its left control gutter:

- **`Auto`**: Picks a pixel-matched bin size (`ceil(span / (width_px * 1.25))`). Dense tracks stay at `>= native_bin_size`; sparse tracks automatically snap to `1 bp` when zoomed to `≤ 2 kb`.
- **`Native`**:
  - On **sparse tracks** (e.g., 1 bp ChEC-seq cuts): uses `iterator=<track_name>` to stream only the stored non-empty coordinates without scanning empty bins (up to 500 kb / 50,000 points).
  - On **dense tracks**: uses the track's stored `bin_size` (e.g., `20 bp`).
- **Explicit bin sizes** (`1 bp` through `10 kb`, or `Custom...`): Locks the track to that resolution. If `span / binsize > 25,000`, the backend automatically clamps to a safe bin size and shows an amber badge (e.g., `1bp→40bp`) until you zoom back in.
- **Aggregators**: `sum` (default for sparse count tracks), `avg` (default for dense continuous tracks), `max`, `min`, `stdev`, `lse` (on ML model virtual tracks, `stdev` and `stddev` are accepted as aliases and normalized to `stddev`, alongside `first` and `last`).

All active tracks that resolve to the same effective bin size are combined into a **single C++ `pm.gextract(...)` pass**.

---

## 2. Virtual Tracks & Live Expressions

### Virtual Track Builder (`+ Add → Virtual track` or track `⚙ → + Derive Virtual Track`)
Virtual tracks run in C++ via `pm.gvtrack_create(...)` and remain available across the session for both direct plotting and composition inside Live Expressions:

1. **Signal Window**: Aggregate a DB track (`sum`, `avg`, `max`, `min`, `stdev`, `lse`) over symmetric flanking chips (`±100 bp` to `±5 kb`) or custom asymmetric `sshift` / `eshift` offsets.
2. **Feature Distance**: `distance`, `distance.edge`, or `distance.center` relative to any DB interval set (e.g. `tss`, `cres`, `cgi`).
3. **Interval Cover**: `coverage` (0..1 fraction) or `exists` (0/1 indicator) over an interval set.
4. **DNA k-mer**: `kmer.frac` or `kmer.count` over reference sequence (`src=None`), with strand selection (`strand=1` recommended for palindromes like `CG` or `GATC` to avoid double-counting).

### Live Expressions
Expressions follow `pymisha` Python/NumPy element-wise semantics:
- Supported: track names, session virtual track names, arithmetic, comparisons, `&`, `|`, `~`, `abs`, and NumPy element-wise functions (`np.log2`, `np.where`, `np.isnan`, `np.minimum`, `np.maximum`, `np.fmin`, `np.fmax`).
- Avoid R functions (`ifelse`, `is.na`, `pmin`) and whole-array reducers (`min(track)`, `np.mean(track)`).

Examples:
```python
np.log2(track_a + 1) - np.log2(track_b + 1)
np.where(np.isnan(track_a), 0, track_a)
np.where(np.isnan(a), b, np.where(np.isnan(b), a, (a + b) / 2))
```

---

## 3. PSSM / PWM Motif Scanning

Open the **Motifs** tab or click **`+ Add → Motif scan (PSSM)`** to scan motifs against the DB's reference genome:

- **Input sources**: Built-in starter motifs, IUPAC strings (`CAGCTG`, `GGGYGKGG`), pasted 4-column A/C/G/T matrices, or uploaded/pasted **JASPAR**, **MEME**, and **HOMER** files (parsed via `pm.gseq_read_jaspar`, `pm.gseq_read_meme`, `pm.gseq_read_homer`). Any `.jaspar` / `.pfm` / `.meme` / `.motif` files inside `<GROOT>/pssms/` are auto-loaded on startup. Re-importing via `POST /api/pssms` replaces existing `custom` motifs with the same ID while auto-suffixing (`_2`, `_3`, ...) on collisions with builtin or DB motifs; `DELETE /api/pssms/{id}` removes any motif entry matching `id` for the current session (including builtin or DB motifs, until reload).
- **Oriented Motif Hits (`+ Hits`)**: Scans forward (`strand=+1, bidirect=False`) and reverse (`strand=-1, bidirect=False`) strands independently with `pm.gseq_pwm`, rendering oriented `+` (cyan `▶`) and `−` (rose `◀`) arrows with a live `% of consensus` threshold slider. Above `250 kb`, automatically switches to binned C++ `pwm.count` density.
- **Continuous PWM Score (`+ Score`)**: Plots `pwm.max`, `pwm` (LSE), or `pwm.count` at any bin size (using the fast `gseq_pwm` path at `1 bp` and C++ PWM virtual tracks at coarser bins).

### Region Motif Scanning (`moodspy`)

When optional `moodspy` is installed (or `MOODSPY_DIR` / `--moodspy-dir` points to a local checkout), open **`+ Add → Region motif scan (moodspy)`** or choose **`Scan motifs (moodspy)…`** from the **Region** selector menu to scan a region (up to `200 kb`; up to `5,000` hits returned, default `2,000`) against multiple PWMs at once:

- **Motif sources**: Select from the browser's loaded PWMs (built-in, DB, and custom PSSMs) or from external **JASPAR**, **MEME**, **HOMER**, **HOCOMOCO**, **TRANSFAC**, and **PFM** collections (plain or `.gz`). Any motif files (or symlinks) placed in **`<GROOT>/motifs/`** are auto-loaded lazily as DB-scoped `moodspy` collections on startup, reload, and live DB switch (keeping `<GROOT>/pssms/` lightweight for curated sidebar logos). You can also load collections via file upload or pasted text (up to `10M` characters), server path discovery/load (on non-loopback hosts, gated by `--motifs-root` / `--models-root` / `--allow-model-load`), or CLI `--motifs [ALIAS=]PATH`. Individual motifs from an external collection can be promoted to session PSSMs directly from the results table to add a standard single-motif hits track.
- **Scan controls**:
  - **p-value cutoff**: presets `1e-3`–`1e-6` or custom (`5e-5` default; valid range `1e-10`–`0.1`).
  - **Background**: `even` (uniform) or `subject` (target region base composition).
  - **Overlaps**: collapse `opposite`-strand overlaps (default), `any`-strand overlaps, or keep all (`none`).
  - **Strand**: scan `both` (`+`/`−`), forward (`fwd`), or reverse (`rev`).
- **Combined multi-motif track (`Plot as Track`)**: Adds a single strand-resolved `moodspy_hits` annotation track coloring hits by motif (respecting an active motif-filter chip), with a quick rescan button in its gutter and **`Alt+Click`** on any hit to open the in-silico perturbation / KO dialog.
- **Exports**: Copy filtered or full results from the modal as **TSV**, **BED6**, or a reproducible **`moodspy` + `pymisha` Python snippet**. Active `moodspy_hits` tracks also export directly in **`Copy pygenomic_tracks plot code`** (see section 5); in the plain `pymisha` snippet they emit a reminder comment pointing to the modal's **Copy Python** button.

---

## 4. Peak / `gscreen` Navigator

Open the **Peaks** sidebar tab to browse candidate regions rapidly:

1. **`gscreen` mode**: Select a track + quantile (`99%`–`99.99%`) and click **Fill** to compute a threshold via `pm.gquantiles(..., percentiles=...)`, then click **Run gscreen**. Matching intervals are canonicalized (`gintervals_canonic`) and ranked descending by max signal.
2. **Paste / BED mode**: Paste `chr:start-end` loci or tab-delimited BED rows (or upload a `.bed` / `.tsv` file).
3. Step through the queue with the top-bar `◀ 1 / N ▶` controls or **`[`** / **`]`** keys, with adjustable flanking padding (`±500 bp` to `±25 kb`).

---

## 5. Multi-Track Heatmaps, Shareable URLs & `misha.browser` YAML

- **Multi-Track Heatmaps**: Hover any sidebar folder (`2–200` tracks) and click **`+ hm`**, or click **`+ New Multi-Track Heatmap`** to pick tracks by substring or `/regex/`. All rows in a heatmap are extracted in one batched `pm.gextract(...)` pass sharing a single coordinate array. Configure colormap (`viridis`, `magma`, `inferno`, `whiteRed`, `blues`, `rdbu`), scaling (`0–98th %ile`, `min–max`, `per-row`, or `fixed`), and `log2` / per-row `z-score` transforms in the track `⚙` popover. `Alt+Click` any heatmap row to pop it out as a full wiggle track below.
- **Shareable URLs**: The URL hash automatically keeps `#chrom:start-end&v=<compressed-view>` in sync with your active tracks, virtual tracks, and display settings (and also accepts simple hand-written `#chr1:1000-2000&tracks=trackA,trackB` links). Click **Share** (or **Export ▾ → Copy shareable view link**) to copy a link that restores the exact view.
- **`tanaylab/misha.browser` YAML Interop**:
  - **Export**: Use the **▾** menu next to **Share** → **Download → `misha.browser` YAML file** (or **Copy → `misha.browser` YAML**) to generate a valid [`misha.browser`](https://github.com/tanaylab/misha.browser) config (`profiles`, `start.coords`, `plot`, `vtracks`, `panels`, `colors`, `transforms`, `hlines`) for rendering publication figures with `ggplot2`.
  - **Import**: Load existing YAML configs via **Sessions ▾ → Import `misha.browser` YAML...** or start the browser directly with `misha-browser --config path/to/config.yaml [--profile local|server]`. Note that `--profile` only selects which YAML profile's `misha_root` supplies `--db` (unless `--db` or `MISHA_BROWSER_SERVER_ROOT` is set); specifying a profile name that does not exist raises an error.
- **Auto-save & JSON Presets**: Active views are automatically saved in `localStorage` per DB path. Use **Sessions ▾** to save named presets or export/import a portable `.json` session file.
- **Share ▾** (the caret next to **Share**):
  - **Copy shareable view link**
  - **Copy locus coordinates**
  - **Copy DNA sequence (FASTA)** (up to `50 kb`)
  - **Copy `pymisha` Python snippet** reproducing the current locus, virtual tracks, and unified `gextract` call(s)
  - **Copy `pygenomic_tracks` plot code**: a script that redraws the current view as a matplotlib figure (see below)
  - **Export / Copy `misha.browser` YAML**
  - **Download viewport PNG** (high-DPI composite image)

### Plot code for scripts and notebooks

**Copy `pygenomic_tracks` plot code** puts a self-contained Python script on the clipboard. It
extracts the data with `pymisha` exactly as the `pymisha` snippet does, then draws one
[`pygenomic_tracks`](https://github.com/vmindel/pygenomic_tracks) axis per visible track, top to bottom:

| Browser track | Generated code |
|---|---|
| Signal, expression, model prediction | `pygt.signal(...)` with the track's colour (and the browser's negative colour for values below zero), label, fixed y-range and reference lines, including mean, median and quantile lines; smoothing, log and z-score are applied with a small `browser_transform` helper; tracks sharing a group scale get `pygt.shared_ylim(...)` |
| PWM score | the motif matrix as a DataFrame, a `pwm` / `pwm.max` / `pwm.count` virtual track, then `pygt.signal(...)` |
| Motif hits | a `motif_hits(...)` helper (same threshold and strand rules as the browser), then `pygt.intervals(..., strand="strand")` in the browser's two strand colours |
| Moodspy hits | a `moodspy_hits(...)` helper that recomputes the scan from scratch via `moodspy.read_motifs(...)` (file-backed collections) or `moodspy.Motif.from_probabilities(...)` (browser PSSMs) + `moodspy.match_motifs(...)` / `remove_overlaps(...)`, then `pygt.intervals(..., color_by="motif", palette=..., strand="strand", label_by="motif", label=...)` (uploaded collections without a path on disk fall back to embedding overlapping hits) |
| Interval set | `pm.gintervals_load(...)` and `pygt.intervals(...)`; when the track is coloured by a column, `color_by=` with the browser's colour for each category in view; `label_by=` when the browser prints feature names; a colour scale beside the track for a numeric column |
| Genes | `pygt.genes("<genome>", ...)` from the UCSC annotation that `pygt download <genome>` caches |
| Heatmap | a `heatmap_rows(...)` helper drawn with matplotlib on the shared axis, with a colour scale beside it |
| Fragment V-plot | `pyvplot`: the store is loaded for the viewed chromosome only, `store.locus_vplot(...)` extracts the window, and a `vplot_track(...)` helper draws it on the shared axis, as points or as a binned heatmap (with a colour scale), whichever the browser is showing |
| Sequence (≤ 400 bp views) | `pygt.sequence(...)` |
| In-silico edits | `pygt.highlight(...)` over all axes |

Loaded models are rebuilt with `pymisha_nn` (`CutHeadV4Runner`, `CherimoyaRunner`, `AlphaGenomeRunner`).
Model-predicted V-plots and Hi-C maps are not drawn: the Hi-C data is still extracted, predicted V-plots get commented lines, and both are
listed under `# Not drawn` at the end of the script. Tracks inside a collapsed group are left out.
The gene track comes from the UCSC annotation, not from the database's own gene intervals, so
transcript models can differ from what the browser shows. An interval set with no category column is
drawn in its track colour; the browser tints such a set by strand.

### Region selector

Select part of the view to act on just that part. Either hold `Alt` (`Option` on a Mac) and drag
across the ruler or any track, or click **Region** in the top bar and then drag. Where the desktop
takes `Alt` + drag for itself (some Linux window managers), use the button.

The selection is kept in genomic coordinates (0-based, half-open, like every coordinate in the
browser), so it stays on its bases while you pan and zoom, and it is drawn across every track. A menu
opens where the drag ended; the **Region** button reopens it and shows the region's size.

| Menu item | What it does |
|---|---|
| Coordinate box | Type exact coordinates (`chr17:35506000-35508500`, or just `35506000-35508500`) and press `Enter` |
| Zoom to region | Navigates to the region and clears the selection |
| Coordinates | Copies `chrom:start-end` |
| DNA sequence | Copies the region's FASTA (≤ 50 kb), exactly the selected bases even under 10 bp |
| `pymisha` Python snippet | The same snippet as the Share menu, with the region as the window |
| `pygenomic_tracks` plot code | The same plot script, drawing only the region |
| Scan motifs (moodspy)… | Opens the `moodspy` multi-PWM region scanner (section 3) with the region filled in |
| Mutate this region… | Opens the in-silico edit dialog (section 6) with the region filled in |
| Select another region | Arms the next drag |
| Clear selection | Also `Esc` |

Code copied for a region uses the bin sizes the browser itself would use at that zoom: it asks the
server for the region's tracks as a zoom to it would (tracks that run a model are worked out without
running the model). While a region is selected, the Share menu's whole-view `pygenomic_tracks` code
marks it with `pygt.highlight`.

`Shift` + drag is unchanged: it zooms to the dragged span straight away. `Alt` + click on a motif hit
or heatmap row also still works; only an `Alt` *drag* selects. The selection is not part of saved
sessions or share links, and switching database clears it.

---

## 6. Live ML Model Virtual Tracks & In-Silico Perturbations

With `pymisha >= 0.31.0` (and optionally [`pymisha_nn`](https://github.com/vmindel/pymisha_nn_plugin) + `torch`), click **`+ Add → ML model`** or open the **Models** sidebar tab to turn trained PyTorch sequence models into live virtual tracks:

- **Supported loaders**:
  - **`CutHeadV4`** (`--cuthead [alias=]PATH` or `--cuthead-runs RUN_ROOT`): single `.best.pt` checkpoints, run directories, or entire multi-construct run ladders via `pmnn.discover_cuthead_runs` (override source dir with `--cuthead-dir` / `CUTHEAD_PKG_DIR` and `pymisha_nn` checkout with `--pymisha-nn-dir` / `PYMISHA_NN_DIR`). Exposes the top predicted 1D cleavage profile group (`cuts_1d`, `cuts_left`, `cuts_right` — expected fragment-end counts/bp, `expm1(log1p_count) * prob_left/right`), plus grouped biophysical, multiscale (`G_*_tilde`), local DNA-only fast (`⚡`), motif-bank (`occ_dna:*`), and scalar heads with static introspection (zero forward passes on load) and legacy `bias_center` validation.
  - **`Cherimoya`** (`--cherimoya [alias=]PATH`): `.torch` checkpoints (`profile_counts`, `profile_prob`, `profile`, `count`). Safe loading delegates to `pymisha_nn.CherimoyaRunner(..., allow_unsafe_pickle=...)`; passing `--allow-unsafe-pickle` enables legacy pickled `0.2.0` checkpoints **only** for CLI-loaded `--cherimoya` startup arguments (it is never inherited by runtime HTTP `POST /api/models/load` calls).
  - **AlphaGenome** (`--alphagenome [alias=]PATH`): pretrained PyTorch weights via `pymisha_nn.AlphaGenomeRunner`; see [AlphaGenome workflow](#alphagenome-workflow).
  - **Custom models** (`--model-loader [alias=]file.py:factory`): CLI-only hook accepting any object implementing `pymisha`'s model protocol (`seq_len`, `bin_size`, `track_names`, `score(codes)`).
- **Performance & responsiveness safeguards**:
  - **Session caching**: `ModelRunner.cache_key` caches scored 1D windows on `pymisha`'s chromosome-origin grid, so panning within cached tiles and zooming in/out requires zero re-inference (`Clear cache` calls `pm.gvtrack_cache_clear()` and clears the 2D V-plot LRU cache). Predicted 2D V-plot caching is likewise gated on `runner.cache_key is not None` (when `cache_key` is `None`, 2D tiles bypass the cache and re-run).
  - **Shared forward passes**: Plotting multiple heads from one checkpoint (or comparing a shared head across constructs in a heatmap) runs one forward pass per window.
  - **Decoupled fetching**: Fast C++ disk tracks render immediately while live ML tracks run in a debounced, separately-cancellable fetch (`X-View-Client: <id>:ml`).
  - **Window budget guard**: 1D viewports needing more than `--model-max-windows` (default `128`, editable live in the Models tab) display a clickable *"Zoom in to run live model"* banner instead of stalling the server. Predicted 2D V-plots apply a tighter window cap: `cap_2d = max(1, min(max_model_windows, max(32, max_model_windows // 4)))`, halved in `diff_mode` (since both WT and Edited windows are evaluated).
  - **CUDA batch sizing**: Defaults to `--model-batch-size 32` so `CutHeadV4Runner` / `CherimoyaRunner` (`pad_batch=True` on CUDA) keeps single-shape Triton compilation without padding small viewports to 128 windows.
- **Predicted 2D Fragment / V-Plot Tracks (`CutHeadV4.predict_2d_vplot`)**:
  - Any loaded model exposing `predict_2d_vplot` displays a **`+ 2D V-plot`** button in the **Models** tab.
  - Tiles and LRU-caches 2D left/right cut-end and midpoint predictions across the viewport, resampling the model's trained length grid (`40–296 bp`, 4-bp bins) via exact overlap projection onto any requested Y-axis range (`20–300 bp` default) so observed `pyvplot` fragments and predicted 2D V-plots stack pixel-for-pixel.
  - Toggle **`full` vs `no-bias`** (MNase-bias-free), **`Expected counts` vs `Probability`**, and **Contrast Gain** right from the track gutter/popover.
  - Works with **In-Silico Sequence Edits**: click **`Δ1D`** on any edit card to plot paired `WT`, `Edited`, and `Edited − WT` expected 1D cut profiles (`cuts_1d` by default), or click **`Δ2D`** (or check the 2D box in **+ Perturb**) to plot both the Edited 2D V-plot and a signed diverging **`Δ 2D` (`Edited − WT`)** heatmap (red = gained cuts, blue = lost cuts).
- **Interactive In-Silico Perturbations (`edits=`)**:
  - Click **+ Perturb** (or **`Alt+Click` any motif hit** in a Motif Hits track) to create a `shuffle` (deterministic k-mer-preserving via `pm.gseq_shuffle`), `delete`, `implant`, `insert`, or `revcomp` edit.
  - **Multi-motif edits**: append multiple motif knockouts, deletions, or sequence edits into a single edit set to test simultaneous multi-site perturbations in one `edits=` pass, and remove individual sites from the edit set before re-running.
  - Automatically registers paired WT and Edited model vtracks (`pm.gvtrack_create(..., edits=..., anchor=...)`), plots them group-autoscaled together alongside a live `edited - wt` **Delta** track (with 1-click **`Δ1D`** and **`Δ2D`** shortcuts on every edit card), and highlights the edited coordinates across the ruler and tracks.

### AlphaGenome workflow

1. **Requirements**: `torch`, a `pymisha_nn` that provides `AlphaGenomeRunner` (installed, or located with `--pymisha-nn-dir` / `PYMISHA_NN_DIR`), and the `alphagenome_pytorch` package, plus a weights file.
2. **Load** at startup:
   ```bash
   misha-browser --db /path/to/misha_db \
     --alphagenome ag=/path/to/model_all_folds.safetensors \
     --ag-organism auto --ag-window 131072 --ag-resolution 1
   ```
   or at runtime with **`+ Add → ML model`**, choosing the AlphaGenome adapter (the usual `--models-root` / `--allow-model-load` rules apply). In the loader, the weights path is pre-filled from `ALPHAGENOME_WEIGHTS` or a built-in lab default when that file exists, and directory scans list `.safetensors` and `.pth` files.
   - `--ag-organism auto` picks `mouse` or `human` from the DB's genome name, falling back to the length of `chr1`.
   - The loader offers 16 kb, 131 kb (default) and 524 kb context windows, which output the central 8, 65 and 262 kb.
   - `128` bp resolution skips the 1 bp decoder; splice-site tracks then stay disabled.
   - Reverse-complement averaging is off by default (`--ag-rc-average` turns it on).
   - Organism, context window and resolution can also be changed on the loaded model's card in the **Models** tab, without reloading the weights. Changing the organism removes that model's tracks.
3. **Find and plot tracks**: the model card has a text filter (biosample, TF, histone mark, ...) and modality pills (summary, Hi-C, DNase, ATAC, histone, TF, RNA, CAGE, PRO-cap, splicing). **`+`** plots a track; **`KO`** opens the perturbation dialog on it.
4. **Contact maps**: **`+ Hi-C`** on the model card, or **`+`** on a Hi-C row in the catalog, adds a predicted 2D map (2048 bp bins). See [2D Hi-C / Contact Maps](#8-2d-hi-c--contact-maps).
5. **In-silico edits**: edits work as above. For models with contact maps, tick **Also plot predicted Hi-C contact map** to show the wild-type map together with an inverted `Δ Hi-C` (`Edited − WT`) map.

Each AlphaGenome model has its own viewport cap (32, 16, 8 or 4 windows as the context window grows, and never above `--model-max-windows`), so zoom in when the *"Zoom in to run live model"* banner appears.

---

## 7. 2D Fragment Cut-End & V-Plot Tracks (`pyvplot`)

When `pyvplot` is installed (or `PYVPLOT_DIR` points to a local checkout), you can plot 2D paired-end fragment cut-end and V-plot tracks directly from `.frags.npz` `FragmentStore` files alongside your Misha DB tracks:

- **Loading**: Pass `--frags [alias=]path.frags.npz` or `--frags-dir DIR` on startup, or click **`+ Add → 2D fragments`** in the top bar / Tracks sidebar to scan a directory and load stores at runtime.
- **Independent lock & zero DB changes**: Fragment queries run under a dedicated `_frag_lock` via `np.searchsorted` on sorted `int32` coordinate arrays, so they never block `pymisha` C++ queries and require no Misha DB writes. Chromosome names are matched across exact, case-insensitive, and `chr`-prefixed/stripped aliases.
- **Visual modes**:
  - **Cut ends (`L/R cuts`, `Left only`, `Right only`)**: Left cut-ends (`start`) in red, right cut-ends (`end`) in blue, Y-axis = fragment length (`20–300 bp` default; presets `20–150`, `20–300`, `20–500` in the track `⚙` popover).
  - **Midpoints**: Fragment midpoints vs. fragment length.
  - **Auto / Dots / Density**: Exact count-weighted scatter dots (`1 - (1 - α)^c` with multi-count pillars drawn on top) when zoomed in; automatically switches to a dual-channel 2D density grid on wide viewports (`> 50 kb`, or saturated scatter windows `> 12 kb`).
- **Snippet & Shareable URLs**: **Copy `pymisha` Python snippet** emits `pv.FragmentStore.load(...).locus_vplot(...)` lines for active 2D fragment tracks, and **Share** URLs preserve fragment track settings (`fragAlias`, `feature`, length range, render mode, dot size/opacity).

---

## 8. 2D Hi-C / Contact Maps

Two kinds of contact track share one renderer. Both show cis (same-chromosome) contacts for the viewed region and treat the matrix as symmetric.

- **Native misha 2D tracks** (rectangles or points): click a track under **2D / Hi-C Tracks** in the **Tracks** sidebar.
- **Predicted AlphaGenome contact maps**: added from a loaded model (see [AlphaGenome workflow](#alphagenome-workflow)). The map covers at most the model's context window, so a wider viewport is only partly filled. An already computed window that covers the view is reused while panning.

**Display** (track `⚙` popover):
- **Style**: triangle heatmap (45° rotated), curved arcs, or triangle + arcs overlay.
- **Orientation**: upright, or inverted (mirrored), which is convenient for stacking two maps face to face.
- **Arcs**: the number of arcs drawn (10–500, default 80) and their ranking. *Distance-enriched* (default) ranks a bin pair by how far it exceeds the mean at the same separation, which brings out loops; *raw* ranks by contact value. O/E and `Δ` maps are always ranked by their positive or absolute values respectively.
- **Max distance**, **colormap** (`fall` by default, blue–white–red for O/E and `Δ` maps), **contrast gain**, **value transform** (linear or `log1p`), and **colour scale** (98th or 95th percentile, min–max, or fixed; diverging maps use a scale symmetric about zero, set from the percentile or maximum of the absolute values, where the percentiles count non-zero bins only).
- Hovering a heatmap pixel draws dashed guide lines at its two anchors across the ruler and the other tracks.

**Binning** (native tracks): the bin size is `Auto` (chosen from the viewport width) or fixed, and is coarsened when the view would need more than about 256 bins. The aggregator `auto` means `avg` for rectangles tracks and `sum` for points tracks (`sum` on a rectangles track is evaluated as `weighted.sum`). Predicted maps use the model's 2048 bp bins, pooled 2×2 when more than 256 would be shown.

**Normalisation** (native tracks only): **Distance-normalized Observed / Expected** plots `log2((observed + ε) / (expected + ε))`, where *expected* is the mean of all bins at the same separation and `ε` is a small pseudocount (5% of that mean). If the track already contains negative values, the mean is subtracted instead.

> **Limitation:** the expected value is computed **from the visible window only**, not from the whole chromosome or genome. The same pair of loci can therefore get a different O/E value after panning or zooming, and separations near the window width are estimated from very few bins. Do not compare O/E values between views.

Hi-C track settings are kept in sessions and share links. **Copy `pymisha` Python snippet** emits a 2D `pm.gextract(...)` call for native tracks and a commented `predict_contact_maps(...)` line for predicted ones.

---

## 9. Track Groups

A group keeps related tracks together under one header.

- **Create**: **`+ Add → Track group`** or **`+ Group`** in the **Tracks** sidebar (pick tracks by substring or `/regex/`), **`+ grp`** on a sidebar folder with 2–60 tracks, or **+ New group…** in a track's `⚙` popover. A group holds up to 60 tracks.
- **Header**: drag to move the whole group (or use the arrows), click the title or chevron to collapse, double-click the title or click the pencil to edit, click the colour dot to recolour, ungroup into loose tracks, or remove the group with its tracks.
- **Sync Y**: shares one autoscaled Y-axis across the group's signal tracks (DB tracks, expressions, PWM scores and model tracks).
- **Membership**: drag a track into or out of a group, or set its group in the `⚙` popover.

Tracks in a collapsed group are not fetched, and are left out of PNG exports. Groups are saved in sessions, share links, and `misha.browser` YAML exports (via `x_mishadb_track_groups` / `x_mishadb_group_id`).

---

## 10. REST API Overview

| Method & Path | Purpose |
|---|---|
| `GET /api/meta` | Genome info, chromosomes, 1D and 2D tracks, interval sets, vtracks, ML models/edits, 2D fragment stores, PSSMs |
| `POST /api/reload` | Calls `pm.gdb_reload()` and refreshes catalog |
| `GET /api/db` | Return runtime DB switching and dataset mounting capabilities (`db_caps`) |
| `POST /api/db/discover` | Scan an allowlisted `--db-root` directory for Misha databases and datasets (`403` if disallowed or outside root) |
| `POST /api/datasets/load` | Mount a single extra Misha dataset (`path`) via `gdataset_load` mid-run and refresh the catalog (`403` if disallowed or outside `--db-root`) |
| `POST /api/datasets/unload` | Unmount a runtime-loaded Misha dataset (`gdataset_unload`) and refresh the catalog (`403` if disallowed or outside `--db-root`) |
| `POST /api/db/switch` | Switch the active root Misha DB (`<GROOT>`); enabled on loopback by default, or on non-loopback when `--db-root` or `--allow-db-switch` is set (`403` otherwise) |
| `GET /api/track/{track_name:path}` | Return metadata for a single track (`404` if not found) |
| `POST /api/signals` | Batched signal extraction for `track`, `expr`, `pwm`, `heatmap`, and `model` tracks |
| `GET /api/models` | List ML capabilities, loaded models, model vtracks, and active sequence edits |
| `POST /api/models/discover` | Scan a directory for `CutHeadV4` runs, `Cherimoya` `.torch` files and AlphaGenome `.safetensors`/`.pth` weights (`403` if runtime loading is disabled or path escapes `--models-root`) |
| `POST /api/models/load` | Load a `CutHeadV4`, `CutHeadV4` run ladder, `Cherimoya` checkpoint, or AlphaGenome weights (`403` if disabled or outside `--models-root`; CLI `--allow-unsafe-pickle` is never inherited) |
| `PATCH /api/models/{alias}` | Update `stride`, `rc_average`, `batch_size`, `cond`, `track_idx`, or (AlphaGenome) `organism`, `in_window`, `out_span`, `resolution` without reloading weights |
| `DELETE /api/models/{alias}` | Unload model and remove its registered virtual tracks |
| `POST /api/models/{alias}/vtracks` | Register one or more heads (optionally with `edit_id`) as `pymisha` virtual tracks |
| `POST /api/models/cache/clear` | Clear `pymisha`'s session cache (`pm.gvtrack_cache_clear()`) and 2D V-plot cache |
| `POST /api/models/settings` | Update live `max_model_windows` viewport limit |
| `POST /api/models/vplot2d` | Tile, cache (when `runner.cache_key is not None`), and return predicted 2D fragment maps (and signed `KO − WT` 2D deltas); enforces `cap_2d` window cap |
| `POST /api/hic` | Contact matrices for native misha 2D tracks and predicted AlphaGenome contact maps (including `Edited − WT` deltas) |
| `GET/POST/DELETE /api/edits` | List, create/update, or delete in-silico sequence edit sets |
| `GET /api/fragments` | List `pyvplot` capabilities and loaded 2D fragment stores |
| `POST /api/fragments/discover` | Scan a directory for `.frags.npz` fragment stores (`403` if runtime loading is disabled or path escapes `--frags-root` / `--models-root`) |
| `POST /api/fragments/load` | Load one or more `.frags.npz` fragment stores from a file or directory (`403` if disabled or outside `--frags-root` / `--models-root`) |
| `DELETE /api/fragments/{alias}` | Unload a 2D fragment store from memory |
| `POST /api/fragments/query` | Query one or more 2D fragment tracks (scatter or 2D density grid) for the viewport |
| `POST /api/config/export-yaml` | Export current browser session as a `tanaylab/misha.browser` YAML config |
| `POST /api/config/import-yaml` | Parse a `tanaylab/misha.browser` YAML config into a browser session |
| `GET /api/sequence` | Reference DNA sequence (`≤ 50 kb`) |
| `GET /api/cytobands` | Chromosome ideogram cytobands |
| `GET /api/genes` | Composite gene models grouped from `exons` |
| `GET /api/intervals` | Interval items (or binned density when `> 3,000` items in view) |
| `GET /api/search` | Gene symbol autocomplete & coordinate parsing |
| `GET/POST/DELETE /api/vtracks` | List, create/overwrite, or delete session virtual tracks; `DELETE /api/vtracks/{name}` also deletes ML model virtual tracks (returning refreshed `model_vtracks` and `models`) |
| `GET/POST/DELETE /api/pssms` | List, import, or delete PSSMs (`POST` replaces matching custom IDs and suffixes on builtin/DB collisions; `DELETE /api/pssms/{id}` deletes any PSSM by ID including builtin/DB) |
| `GET /api/pssm/hits` | Strand-resolved motif hits (or `pwm.count` density `> 250 kb`); defaults to `rel_thresh=0.82` and normalizes `strand_mode` (`both`/`bidirect`, `fwd`/`+`, `rev`/`-`) |
| `GET /api/moodspy` | Return `moodspy` capabilities and loaded external motif collections |
| `GET /api/moodspy/collections` | List loaded external motif collections |
| `GET /api/moodspy/collections/{collection_id}/motifs` | List or search motifs inside a loaded collection (`q`, `limit`) |
| `POST /api/moodspy/collections/discover` | Scan a directory for motif files (`403` if runtime loading is disabled or path escapes `--motifs-root` / `--models-root`) |
| `POST /api/moodspy/collections/load` | Load a server-side motif file or directory (`403` if disabled or outside `--motifs-root` / `--models-root`) |
| `POST /api/moodspy/collections/import` | Import uploaded or pasted motif collection text (`≤ 10M` chars) |
| `POST /api/moodspy/collections/promote` | Promote a motif from an external collection into session PSSMs |
| `DELETE /api/moodspy/collections/{collection_id}` | Remove a loaded external motif collection |
| `POST /api/moodspy/scan` | Run a `moodspy` multi-PWM scan across a region (`≤ 200 kb`) using browser PSSMs or an external collection |
| `POST /api/quantile` | Compute `pm.gquantiles(..., percentiles=...)` |
| `POST /api/screen` | Run `pm.gscreen` and rank matching regions |

---

## 11. Design Notes (pymisha Safety & Responsiveness)

- `pm.CONFIG["multitasking"] = False` is set inside the web server and all interactive `pymisha` calls are serialized via an `RLock` to prevent fork deadlocks and global state races.
- **Slow jobs run in a worker process.** `gscreen` and `gquantiles` (which can scan a whole genome for minutes) run in a single spawned worker process with its own `gsetroot` and a synced copy of the session's virtual tracks, so panning and zooming stay responsive meanwhile. A job that runs longer than `--heavy-query-timeout` (default 300 s; `0` = no limit) is stopped and the worker replaced. If the worker cannot be started, they run in-process as a fallback, without a time limit.
- **Superseded viewport requests are skipped.** The browser tags each viewport refresh with `X-View-Client` / `X-View-Seq` headers. Requests queued behind the lock that have since been superseded by a newer refresh from the same page are answered with `409` instead of being computed.
- **Peak ranking** scores every screened region (up to 1,000,000); beyond that, or when a rank expression yields no scores, the response carries a `rank_note` and the UI shows it instead of silently returning unranked regions.
- **Host & CSRF protection:** only `localhost` / `127.0.0.1` / `::1` `Host` headers are accepted by default via `TrustedHostMiddleware`, and state-changing methods (`POST`, `PUT`, `PATCH`, `DELETE`) enforce same-origin CSRF checks via `SameOriginCSRFMiddleware` (`Origin` and `Sec-Fetch-Site`; see README, *Security*).
- The browser is strictly **read-only** with respect to the connected Misha DB on disk—all live expressions, virtual tracks, and custom PSSMs live in memory for the session. `POST /api/pssms` never overwrites builtin or DB motifs with the same ID (it appends a numeric suffix), though `DELETE /api/pssms/{id}` can remove any motif entry by ID for the session until reload.
- **Reload** (`POST /api/reload`) re-reads chromosomes, tracks, interval sets, annotation sets (cytoband / exons / TSS), DB motifs, and rebuilds the gene search index.
