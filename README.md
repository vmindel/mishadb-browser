# Misha Genome Browser (`mishadb-browser`)

An interactive, IGV-style genome browser backed directly by a connected [`pymisha`](https://github.com/tanaylab/pymisha) track database—no BigWig conversion, no intermediate files, and full access to misha's C++ streaming engine, virtual tracks, live expressions, `gscreen`, and PWM motif scanning.

## Highlights

- **Live ML Model Virtual Tracks, Predicted 1D/2D Cleavage & In-Silico Perturbations (`pymisha >= 0.31` + `pymisha_nn`)**: Load `CutHeadV4` checkpoints / multi-construct run ladders (`--cuthead`, `--cuthead-runs`), `Cherimoya` `.torch` checkpoints (`--cherimoya`), or custom Python `pymisha` model factories (`--model-loader`) directly as live 1D virtual tracks—including 1-click predicted 1D expected cuts (`cuts_1d`, `cuts_left`, `cuts_right`)—and **predicted 2D fragment cut-end / V-plot heatmaps** (`predict_2d_vplot`, full or MNase-bias-free, Y-axis aligned with observed `pyvplot` tracks). Supports session LRU window caching, shared forward passes, decoupled panning fetches, viewport window caps, and interactive **In-Silico Sequence Edits** (`shuffle` / `delete` / `implant` / `insert` / `revcomp`, including **multi-motif simultaneous knockouts / deletions** appended into one edit set) with 1-click **`Δ1D` & `Δ2D`** buttons on edit cards for live 1D `WT` / `Edited` / `Delta` tracks and signed **2D `Δ` V-plots** (`Alt+Click` any motif hit to knock it out).
- **AlphaGenome**: Load pretrained AlphaGenome PyTorch weights (`--alphagenome`, or **+ Add → ML model**) through `pymisha_nn.AlphaGenomeRunner`: a searchable catalog of its DNase, ATAC, histone/TF ChIP, RNA, CAGE, PRO-cap and splicing tracks plotted as live virtual tracks, predicted 2D contact maps, and `WT` / `Edited` / `Δ` comparisons for in-silico sequence edits ([workflow](docs/guide.md#alphagenome-workflow)).
- **2D Hi-C / Micro-C Tracks**: Plot native misha 2D tracks, or predicted AlphaGenome contact maps, as a 45° triangle heatmap, contact arcs, or both, upright or inverted, with optional observed/expected normalisation (computed from the visible window) for native tracks ([details](docs/guide.md#8-2d-hi-c--contact-maps)).
- **Track Groups**: Bundle up to 60 tracks under one collapsible, colour-coded header that can be dragged as a unit and can optionally share a Y-scale; groups are saved in sessions and share links.
- **2D Fragment Cut-End & V-Plot Tracks (`pyvplot` `.frags.npz`)**: Plot experimental paired-end cleavage cut-ends `(left=red, right=blue)` and fragment midpoints vs. fragment length directly from `pyvplot.FragmentStore` `.frags.npz` files (`--frags`, `--frags-dir`, or **+ Add → 2D fragments** in the UI) without importing 2D data into Misha DB—with sub-millisecond binary-search slicing, pillar-preserving deduplicated scatter rendering, and automatic 2D density switching on wide windows.
- **Direct `pymisha` C++ streaming & Runtime DB Switching**: Active tracks sharing the same effective bin size are evaluated jointly in a single `pm.gextract(...)` pass, with GZip response compression, lazy-rendered sidebar trees built for 160k+ track databases, and **`+ Add → Datasets / root DB`** (tabs **`Mount Datasets`** / **`Switch Root DB`**) for mid-run Misha dataset mounting and live root DB switching (enabled by default on loopback hosts; on non-loopback hosts enabled by `--db-root` or `--allow-db-switch`).
- **Multi-Track Heatmap Rows**: Stack up to 200 tracks (e.g., ~40+ metacell ATAC tracks) into one compact canvas heatmap row fetched in a single `gextract` pass, with one-click **`+ hm`** from any sidebar folder, regex/substring picker, 6 colormaps (`viridis`, `magma`, `inferno`, `whiteRed`, `blues`, `rdbu`), `0–98th %ile` / per-row / fixed scaling, `log2` and row `z-score` transforms, and `Alt+Click` to pop any row out as a wiggle track.
- **Shareable View URLs**: The URL hash encodes the locus **and** active tracks, virtual tracks, and track settings (deflate-compressed base64url, plus simple `#chr1:1000-2000&tracks=a,b` links) so any view can be shared via the **Share** button.
- **`tanaylab/misha.browser` YAML Interop**: Export the current interactive view as a [`misha.browser`](https://github.com/tanaylab/misha.browser) YAML config for publication-quality `ggplot2` figures, import existing YAML configs from **Sessions ▾**, or launch directly with `misha-browser --config view.yaml`.
- **Per-track bin-size & aggregator selection**: Choose `Auto` (pixel-matched), `Native` (exact stored sparse coordinates via `iterator=<track>`—ideal for 1 bp ChEC-seq tracks), `1 bp` through `10 kb`, or custom bp. Includes a zoom-clamp safeguard (`25,000` bin cap with amber indicator badge) and per-pixel min/max canvas envelope rendering so 1 bp spikes never disappear to sub-pixel aliasing.
- **Guided Virtual Track Builder (`gvtrack_create`)**: 4 dedicated modes (**Signal Window**, **Feature Distance**, **Interval Cover**, **DNA k-mer**) with searchable source picker, flanking window chips (`±100 bp` to `±5 kb`), auto-suggested identifiers, and a live `pm.gvtrack_create(...)` preview.
- **Live Expressions**: Plot on-the-fly element-wise Python/NumPy misha formulas (`np.log2(a + 1) - np.log2(b + 1)`, NaN-safe means, virtual track combinations) with per-track error isolation and positive/negative split coloring.
- **PSSM / PWM Motif Scanning**: Built-in starter motifs + IUPAC consensus, matrix paste, and JASPAR / MEME / HOMER file import (via `gseq_read_jaspar`, `gseq_read_meme`, `gseq_read_homer`) with a live DNA Sequence Logo preview, strand-resolved **Motif Hits** (`+`/`−` oriented arrows with a gutter threshold slider and zoomed-out `pwm.count` density), continuous **PWM Score** tracks (`pwm.max`, `pwm` LSE, `pwm.count`), and optional **`moodspy` region multi-PWM scanning** (from the **Region** selector menu or **`+ Add → Region motif scan (moodspy)`**) across browser PWMs or external JASPAR / MEME / HOMER / HOCOMOCO / TRANSFAC collections (`.gz` supported), plotted as a combined multi-motif annotation track (`Alt+Click` to KO) with TSV / BED6 / Python export.
- **Peak / `gscreen` Navigator**: Run live `pm.gscreen(...)` queries directly from the browser (with `gquantiles(..., percentiles=...)` threshold calibration and max-signal ranking) or paste/upload BED/locus lists and step through peaks with `[` and `]`.
- **IGV Essentials & Productivity**:
  - Real `cytoband` chromosome ideogram (click/drag to jump), coordinate ruler (compact `kb` / `Mb` tick labels when zoomed out), and base-colored reference DNA sequence (`≤ 400 bp`, with soft-mask dimming).
  - Composite gene models (`exons` supporting both RefSeq `name`/`geneName` and UCSC knownGene `kgID`/`geneSymbol` columns + introns + directional chevrons + isoform toggle) and O(log N) cached interval sets (with a per-track **colour-by** column picker — categories such as cCRE class get distinct colours and a legend, numeric columns a gradient — and zoomed-out density mode).
  - **Group Autoscale** (`A` / `B` / `C`), Fixed Y-scale, 99th-percentile Y-max helper, rolling **smooth**, `log2(|x|+1)`, viewport **z-score**, horizontal **reference lines**, and in-expression `NaN → 0`.
  - Auto-saved sessions (`localStorage`), named presets, portable **Session JSON** & **`misha.browser` YAML** export/import, **Copy DNA FASTA** (`≤ 50 kb`), **Copy `pymisha` Python snippet**, **Copy `pygenomic_tracks` plot code**, dark/light themes, bookmarks, and **PNG export**.

---

## Quick Start

Requires Python `>= 3.10` and a local Misha track database.

```bash
git clone https://github.com/vmindel/mishadb-browser.git
cd mishadb-browser
```

Install into either a fresh virtual environment or an existing conda environment:

```bash
# venv
python3 -m venv .venv
source .venv/bin/activate
pip install -e .

# or conda (use an environment with Python >= 3.10)
conda activate <env>
pip install -e .
```

Then launch, connected to your Misha DB:

```bash
misha-browser --db /path/to/your/misha_db --port 8765
```

Without activating the environment, call it by full path (`.venv/bin/misha-browser`, or `/path/to/conda/envs/<env>/bin/python -m misha_browser.cli`). On a shared cluster, do not launch it on the login node; submit it as a job (see the cluster instructions below).

> **Tip (project symlink convention):** Create a symlink `ln -s /path/to/your/misha_db db` in the repo root, then simply run `misha-browser` (defaults to `--db db`).

### CLI Options

| Flag | Default | Description |
|---|---|---|
| `--db PATH` | `db` | Path to the Misha database root (`<GROOT>`); falls back to `misha_root` from `--config` if given |
| `--config PATH` | *(none)* | Optional `tanaylab/misha.browser` YAML config to load on startup |
| `--profile NAME` | *(auto)* | Optional profile name inside `--config` YAML (`local`, `server`, etc.); selects which profile's `misha_root` supplies `--db` (errors if an explicit profile is missing) |
| `--dataset PATH` | *(none)* | Optional extra Misha dataset directory (`gdataset_load`, repeatable) |
| `--db-root DIR` | *(none)* | Allowlisted directory root for discovering/mounting extra datasets and switching root DBs from **`+ Add → Datasets / root DB`** (**`Mount Datasets`** / **`Switch Root DB`**). Setting `--db-root` alone enables **both** dataset mounting/unmounting and root DB switching confined to `DIR` (including on non-loopback hosts); not granted by `--models-root` or `--allow-model-load` |
| `--allow-db-switch` | `false` | Enables runtime root DB switching and dataset mounting/unmounting from **`+ Add → Datasets / root DB`** on non-loopback hosts (unrestricted paths, with a stderr warning if `--db-root` is unset; both are already enabled by default on loopback hosts) |
| `--host HOST` | `127.0.0.1` | Bind address |
| `--port PORT` | `8765` | Bind port (`1..65535`) |
| `--allowed-host NAME` | *(none)* | Extra `Host` header value to accept (repeatable; `*` accepts any). Needed for remote access when binding to a non-loopback address |
| `--no-open` | `false` | Do not auto-open a browser tab on launch |
| `--heavy-query-timeout SECONDS` | `300` | Time limit for one genome-wide job (`gscreen` / quantiles) in the worker process; a job that exceeds it is stopped and the worker replaced. `0` removes the limit. The limit does not apply when the worker cannot be started and the job runs in-process |
| `--cuthead [ALIAS=]PATH` | *(none)* | Load a `CutHeadV4` `.best.pt` checkpoint or run directory (repeatable) |
| `--cuthead-runs DIR` | *(none)* | Auto-discover and load all `CutHeadV4` run subdirectories under a parent directory (repeatable) |
| `--cherimoya [ALIAS=]PATH` | *(none)* | Load a `Cherimoya` `.torch` checkpoint (repeatable) |
| `--alphagenome [ALIAS=]PATH` | *(none)* | Load an AlphaGenome `.safetensors` / `.pth` weights file or directory (repeatable; the default alias is `ag_<organism>`, so give distinct aliases when loading more than one) |
| `--ag-organism ORG` | `auto` | Organism for `--alphagenome` models: `auto` (from the DB genome), `mouse`, or `human` |
| `--ag-window BP` | `131072` | Input context window in bp for `--alphagenome` (multiple of 2048) |
| `--ag-resolution BP` | `1` | Output resolution for `--alphagenome`: `1` (all 1D tracks) or `128` (faster, skips the 1 bp decoder) |
| `--ag-metadata PATH` | *(auto)* | `track_metadata_{mouse,human}.parquet` for `--alphagenome` (auto-detected if omitted) |
| `--ag-rc-average` | `false` | Enable reverse-complement averaging on `--alphagenome` models (off by default for interactive speed) |
| `--model-loader [ALIAS=]SPEC` | *(none)* | Load a custom `pymisha` model object via `file.py:factory` or `pkg.mod:factory` (CLI-only, repeatable) |
| `--device DEV` | `auto` | Torch device for ML models: `auto` (`cuda → mps → cpu`), `cuda`, `cuda:<n>`, `mps`, or `cpu` |
| `--amp MODE` | `auto` | AMP precision on CUDA: `auto` (`bf16`/`fp16`), `bf16`, `fp16`, or `none` |
| `--model-batch-size N` | `32` | Batch size for live browser inference (`1..1024`; keeps CUDA Triton compilation fast on small viewports). `--alphagenome` models choose their own batch size instead |
| `--model-max-windows N` | `128` | Max model windows per viewport before prompting to zoom in (`1..4096`). AlphaGenome models are capped further by context window: 32 windows, or 16 / 8 / 4 for windows of at least 32768 / 131072 / 524288 bp |
| `--no-rc-average` | `false` | Disable reverse-complement averaging on `--cuthead` / `--cherimoya` models (AlphaGenome uses `--ag-rc-average`) |
| `--pymisha-nn-dir DIR` | *(auto)* | Optional path to a local `pymisha_nn` checkout if not pip-installed (env: `PYMISHA_NN_DIR`) |
| `--cuthead-dir DIR` | *(auto)* | Optional path to the `vplot2d` directory containing `cuthead_v4.py` (env: `CUTHEAD_PKG_DIR`) |
| `--models-root DIR` | *(none)* | Allowlisted directory root for runtime ML checkpoint loading from **`+ Add → ML model`** (validates resolved/symlink targets); on non-loopback hosts, also enables runtime 2D fragment loading (defaulting `--frags-root` to `--models-root` unless `--frags-root` is set), but never grants DB/dataset switching |
| `--allow-model-load` | `false` | Enables runtime ML checkpoint **and** 2D fragment loading from the UI on non-loopback hosts (prints stderr warnings if `--models-root` / `--frags-root` are unset; never grants DB/dataset switching) |
| `--allow-unsafe-pickle` | `false` | Allow loading legacy pickled `Cherimoya` 0.2.0 `.torch` checkpoints passed via `--cherimoya` at CLI startup **only** (never inherited by runtime HTTP `POST /api/models/load` calls) |
| `--frags [ALIAS=]PATH` | *(none)* | Load a `pyvplot.FragmentStore` `.frags.npz` file as a 2D cut-end / V-plot track (repeatable) |
| `--frags-dir DIR` | *(none)* | Discover and load all `.frags.npz` files in a directory (repeatable) |
| `--frags-root DIR` | *(none)* | Allowlisted directory root for loading `.frags.npz` files from **`+ Add → 2D fragments`** (defaults to `--models-root`) |
| `--motifs [ALIAS=]PATH` | *(none)* | Load an external PWM/motif file (JASPAR, MEME, HOMER, HOCOMOCO, TRANSFAC, PFM, `.gz`) or directory of motif files for `moodspy` region scanning (repeatable; files in `<GROOT>/motifs/` are also auto-loaded per DB on startup, reload, and DB switch) |
| `--motifs-root DIR` | *(none)* | Allowlisted directory root for loading server-side motif files from the UI (defaults to `--models-root`; on non-loopback hosts, `--motifs-root`, `--models-root`, or `--allow-model-load` enables runtime motif file loading, confined to `DIR` when set) |
| `--moodspy-dir DIR` | *(auto)* | Optional path to a local `moodspy` checkout if not pip-installed (env: `MOODSPY_DIR`) |
| `--token TOKEN` | *(auto)* | Access token required by every request (env: `MISHA_BROWSER_TOKEN`, which unlike the flag is not visible in `ps`; characters `A-Z a-z 0-9 . _ ~ -`). Auto-generated on non-loopback binds; off on loopback binds unless given |
| `--no-token` | `false` | Disable token authentication, including on non-loopback binds (prints a warning) |
| `--debug` | `false` | Show the full traceback when a model fails to load at startup |

### Running with GPU Models on WEXAC (Viewing Locally on Mac)

You do **not** need to copy or tunnel the Misha DB or checkpoints to your Mac. Submit `misha-browser` as a `short-gpu` **batch** LSF job on WEXAC (never run it on the login node), then forward port `8765` over a single-hop SSH tunnel from your Mac:

```bash
# 1. On the WEXAC login node, create a private logs/ (the job log contains the access token)
#    and save serve_browser.sh:
mkdir -p logs && chmod 700 logs
cat <<'EOF' > serve_browser.sh
#!/bin/bash
#BSUB -J misha-browser
#BSUB -q short-gpu
#BSUB -gpu "num=1:j_exclusive=no:gmem=16G"
#BSUB -R "rusage[mem=32000]"
#BSUB -M 32000
#BSUB -R "affinity[thread*4]"
#BSUB -oo logs/misha_browser.%J.log
#BSUB -eo logs/misha_browser.%J.err
set -euo pipefail

PY=/home/labs/barkailab/vovam/miniconda/envs/seqtfun031/bin/python
export PYTHONNOUSERSITE=1 TORCHDYNAMO_DISABLE=1

exec "$PY" -m misha_browser.cli \
  --db /home/labs/barkailab/vovam/mm10 \
  --cuthead klf5=/path/to/KLF5FULL_v4_3_K64_s0/best.pt \
  --models-root /home/labs/barkailab \
  --frags-root /home/labs/barkailab \
  --db-root /home/labs/barkailab \
  --device cuda --amp bf16 --no-open \
  --host 0.0.0.0 --port 8765
EOF
bsub < serve_browser.sh

# 2. Check which GPU node the job landed on (e.g. wexac-gpu-12), and once the server is up
#    read its tokenised URL from the running job's output:
bjobs -w <JOBID>
bpeek <JOBID> | grep 'token='

# 3. On your Mac (in a separate terminal), open a single-hop SSH tunnel:
ssh -N -L 8765:<gpu-node>:8765 <user>@login1.wexac.weizmann.ac.il

# 4. In your Mac's browser, open the URL with the token from step 2:
#    http://localhost:8765/?token=<TOKEN>
```

Key networking & cluster details:
- **Access token:** because the server listens on `0.0.0.0`, it generates a random token at launch and rejects every request without it. Opening the `?token=` URL once stores the token in a cookie and removes it from the address bar, so **Share** links do not contain it. Scripts can send `Authorization: Bearer <TOKEN>` instead. A requeued or restarted job gets a new token; to keep one, export `MISHA_BROWSER_TOKEN` in `serve_browser.sh` from a file only you can read (e.g. `export MISHA_BROWSER_TOKEN="$(cat ~/.misha_browser_token)"`, `chmod 600`).
- **Why `--host 0.0.0.0` without `--allowed-host`?** The single-hop SSH tunnel connects from `login1.wexac.weizmann.ac.il` to the compute node's port `8765`, so the server must listen on `0.0.0.0` rather than loopback `127.0.0.1`. Leaving `--allowed-host` **unset** keeps `TrustedHostMiddleware` strictly enforcing `Host: 127.0.0.1` / `localhost` (which matches your Mac's browser request over the tunnel and still blocks DNS-rebinding attacks). The Host check alone does **not** stop other cluster users, who can reach the node and send `Host: localhost` themselves; the access token does.
- **Why `--models-root` / `--frags-root` / `--db-root`?** On loopback binds (`127.0.0.1`, `localhost`, `::1`), runtime model, 2D fragment, dataset, and DB switching are enabled by default. On non-loopback binds (e.g., `--host 0.0.0.0`), all runtime loaders and switchers default to **OFF** for safety:
  - `--db-root DIR` alone enables **both** dataset mounting/unmounting and root DB switching (`+ Add → Datasets / root DB` → **`Mount Datasets`** / **`Switch Root DB`**) confined to `DIR`. `--allow-db-switch` alone enables unrestricted DB/dataset switching (with a stderr warning if `--db-root` is unset).
  - `--models-root DIR` confines runtime model loading (`+ Add → ML model`, including symlink target validation) to `DIR` **and** also enables runtime 2D fragment loading (`+ Add → 2D fragments`, defaulting `--frags-root` to `--models-root` unless `--frags-root` is set). `--allow-model-load` also enables both model and fragment loading (with stderr warnings if roots are unset). Neither grants DB/dataset switching.
  - `--allow-unsafe-pickle` applies **only** to CLI-loaded `--cherimoya` checkpoints at startup and is never inherited by runtime HTTP `POST /api/models/load` requests.
- **Auto-detected checkouts:** Local `VOVA_MODULES/pymisha_nn`, `vplot2d` (`cuthead_v4.py`), and `VOVA_MODULES/pyvplot/src` checkouts are discovered automatically (override with `--pymisha-nn-dir` / `PYMISHA_NN_DIR`, `--cuthead-dir` / `CUTHEAD_PKG_DIR`, or `PYVPLOT_DIR`).
- **`short-gpu` preemption & cleanup:** `short-gpu` jobs have a 6 h limit and can be preempted/requeued onto a different GPU node. If the tunnel suddenly reports `Connection refused`, run `bjobs -w <JOBID>` and restart the `ssh -N -L` tunnel pointing at the new host. When finished, stop the job with `bkill <JOBID>`.

For local Mac usage (CPU or Apple Silicon MPS), install `torch` + `pymisha_nn` into `.venv` and pass `--device auto` (or load checkpoints directly from the **Models** sidebar tab).

> **Security:** binding to a non-loopback address turns on token authentication: every request needs the token printed at launch (cookie, `Authorization: Bearer` header, or `?token=`). Loopback binds have **no** authentication unless you pass `--token` / set `MISHA_BROWSER_TOKEN`; do so on a machine shared with other users, who can also reach `127.0.0.1`. Traffic is plain HTTP, so use an SSH tunnel over untrusted networks. The `Host`-header check does not stop other cluster users, because any client can send `Host: localhost`. By default the server binds to `127.0.0.1` and only accepts requests whose `Host` header is `localhost` / `127.0.0.1` / `::1` (blocking DNS-rebinding attacks from web pages you visit). State-changing requests (`POST`/`PUT`/`PATCH`/`DELETE`) also enforce same-origin CSRF checks via `Origin` and `Sec-Fetch-Site`. Over an SSH tunnel (`--host 0.0.0.0` with `--allowed-host` omitted, as above), non-localhost `Host` headers are still rejected; pass `--allowed-host <your-hostname-or-ip>` only if you intentionally need direct access on a trusted network. Runtime loaders/switchers default to OFF on non-loopback hosts (see above), and `--allow-unsafe-pickle` applies only to CLI-loaded `--cherimoya` checkpoints at startup.

---

## Controls & Keyboard Shortcuts

| Action | Gesture / Key |
|---|---|
| Pan left / right | Click + drag on any track or ruler, horizontal scroll, or `←` / `→` |
| Zoom in / out | Mouse wheel / pinch (anchored under cursor), `+` / `-`, or double-click |
| Box zoom | `Shift` + drag across ruler or any track |
| Select a region | `Alt` / `Option` + drag across ruler or any track, or click **Region** and drag. A menu offers zoom, copy coordinates / FASTA / `pymisha` or `pygenomic_tracks` code for the region, and in-silico mutation. `Esc` clears |
| Jump along chromosome | Click or drag on the top chromosome ideogram |
| Search gene or locus | `/` (accepts gene symbols like `Hand1` or coordinates like `chr1:3,670,000-3,680,000`) |
| Previous / Next peak | `[` / `]` (when a `gscreen` or BED peak queue is loaded) |
| Toggle left explorer | `b`, or click the active section icon in the explorer rail |
| Reorder tracks | Drag a track by the grip at the left of its label (drop it inside or outside a group to move it in or out) |
| Reorder / collapse a track group | Drag the group header's grip / click the group title |
| Resize explorer / track label column | Drag the column edge (double-click to reset) |
| Show all shortcuts | `?` |

**Coordinates** are misha-native: 0-based, half-open (`chr1:1000-2000` covers bases 1000…1999 in 0-based terms). This is what `pymisha` uses, and what the *Copy `pymisha` snippet* export emits; note that IGV and the UCSC browser *display* 1-based starts, so a locus copied from them is off by one at the start.

---

## Tests

With the environment activated:

```bash
pip install -e '.[dev]'
pytest -rs
```

On a shared cluster, never run the tests on the login node; submit them as a job, calling the environment's Python by full path. On WEXAC (LSF), from the repo root:

```bash
bsub -q short -R "rusage[mem=8000]" -M 8000 -o pytest.%J.log \
  "/path/to/conda/envs/<env>/bin/python -m pytest -rs"
```

No external database is needed: the tests build small synthetic databases in temporary directories. `tests/test_api.py` runs against a real DB instead if `MISHA_BROWSER_TEST_DB=/path/to/db` is set or `./db` exists (it expects an mm10-like DB: a `chr1` of at least 4 Mb and `exons`, `cytoband`, and `cres` or `rmsk` interval sets).

Parts of the suite need packages that the `dev` extra does not install:

- **Node.js** on `PATH` for the JavaScript checks of the frontend (skipped without it).
- **`torch`** for `tests/test_alphagenome_browser.py` (not collected without it) and the AlphaGenome / PyTorch model tests (skipped; native Misha 2D Hi-C tests in `tests/test_hic_tracks.py` run without `torch`).
- **`pymisha_nn`** for the end-to-end AlphaGenome tests, **`pyvplot`** for the fragment-store tests, and **`moodspy`** for the region motif-scanning tests (skipped without them).

GitHub Actions (`.github/workflows/tests.yml`) runs the suite with Node.js and CPU-only `torch`.

---

## Documentation & Architecture

See [docs/guide.md](docs/guide.md) for:
- Per-track bin size & sparse `Native` mode behavior
- Virtual Track modes, Live Expression syntax, and PSSM scanning details
- Session JSON portability, `gscreen` Peak Navigator, and backend REST API reference

### Project Layout

```text
misha_browser/
├── cli.py                 # CLI launcher (`misha-browser`)
├── engine.py              # MishaEngine assembly, catalog, user vtracks & stale-viewport tracking
├── engine_common.py       # Shared exceptions, cache keys, logger & numeric helpers
├── engine_trackfiles.py   # Chromosome-name ordering & on-disk track header/attribute readers
├── engine_db.py           # DB reload, dataset mount/unmount, live DB switch & rollback
├── engine_heavy.py        # Heavy-query worker lifecycle, gquantiles & gscreen
├── engine_inference.py    # Inference lock ordering (_infer_lock -> _lock), staleness & window caps
├── engine_models.py       # ML model registry, model virtual tracks & in-silico sequence edits
├── engine_signals.py      # Batched 1D signal, expression, PWM & multi-track heatmap queries
├── engine_intervals.py    # Cytobands, interval sets, composite gene models & locus search
├── engine_intervalsets.py # Off-lock, byte-budgeted LRU store for single-file interval sets
├── engine_motifs.py       # Reference sequence extraction, PSSMs & oriented motif hits
├── engine_moodspy.py      # External motif collections & moodspy region scanning
├── engine_fragments.py    # 2D fragment store loading & query orchestration
├── engine_vplot.py        # Tiled & cached model-predicted 2D V-plot queries
├── engine_hic.py          # Native Misha 2D & AlphaGenome predicted Hi-C contact maps
├── models.py              # ML checkpoint adapters (CutHeadV4 / Cherimoya / AlphaGenome) & edit builders
├── fragments.py           # Optional pyvplot.FragmentStore (.frags.npz) 2D cut-end / V-plot query engine
├── moodspy_scan.py        # Optional moodspy region multi-PWM scanner & motif collection loader
├── worker.py              # Separate process for slow genome-wide jobs (gscreen, gquantiles)
├── pssm.py                # Built-in motifs, IUPAC/JASPAR/MEME/HOMER parsers, score calibration
├── yaml_interop.py        # Import/export for tanaylab/misha.browser YAML configs
├── server.py              # FastAPI application, token auth, CSRF, GZip & REST API
└── static/
    ├── index.html         # Browser layout & modals
    ├── styles.css         # Dark & light themes
    ├── renderer.js        # High-DPI HTML5 Canvas renderers (ideogram, DNA, signals, heatmaps, Hi-C, genes, motifs, logos)
    ├── utils.js           # Pure constants, formatting, sanitizers, track-tree builder, BED parser & session defaults
    ├── fetch.js           # Viewport fetch controller, API JSON client, decoupled ML/2D/Hi-C schedulers & resize refetch
    ├── groups.js          # Track group management, contiguity normalization & drag-and-drop reordering
    ├── region.js          # Region selection math, interactive overlay menu & region-scoped code/FASTA actions
    ├── codegen.js         # pymisha and pygenomic_tracks Python snippet generators
    ├── sessions.js        # Sessions, presets, shareable URL hash codec, autosave & misha.browser YAML import/export
    ├── popover.js         # Per-track settings popover for signal, heatmap, fragment, Hi-C, motif & interval tracks
    ├── sidebar.js         # Lazy track-tree, Hi-C, fragment store, PSSM logo & virtual track sidebar views
    ├── modals.js          # Expression, virtual track, PSSM, heatmap & track group modal editors
    ├── models_ui.js       # ML model cards, checkpoint loader, run discovery & in-silico perturbation UI
    ├── db_modal.js        # Runtime dataset mounting, discovery & live root DB switcher modal
    ├── moodspy.js         # moodspy region multi-PWM scanning modal & TSV/BED/Python export helpers
    └── app.js             # Module wiring, core state, track list, pan/zoom, tooltips, search, peaks, events & bootstrap
tests/
├── conftest.py                     # pymisha state isolation, synthetic DB, optional-dependency skips
├── test_api.py                     # End-to-end API tests (synthetic DB by default)
├── test_pssm.py                    # Motif parser/calibration unit tests (no DB required)
├── test_feedback_features.py       # Synthetic-DB tests (chroms, knownGene, gzip, heatmaps, YAML, interval colour-by)
├── test_db_runtime.py              # Runtime dataset mounting, live root DB switching & security policy tests
├── test_ml_models.py               # End-to-end ML model vtrack, caching, window cap & in-silico edit tests
├── test_multi_motif_edits.py       # Multi-motif / multi-site in-silico edit set & 2D delta tests
├── test_fragments.py               # End-to-end pyvplot 2D FragmentStore scatter, density & policy tests
├── test_wexac_defaults.py          # Unit tests for VOVA_MODULES default search paths & resolution
├── test_alphagenome_browser.py     # AlphaGenome adapter, CLI flags & edit lifecycle tests
├── test_hic_tracks.py              # Native Misha 2D & predicted AlphaGenome Hi-C query and renderer tests
├── test_track_groups_and_ruler.py  # Track group and compact kb/Mb ruler frontend tests
├── test_pygt_snippet.py            # Copy pygenomic_tracks / pymisha code-generation tests
├── test_region_selector.py         # Region selector coordinates, FASTA, codegen & UI tests
├── test_audit_regressions.py       # Regression tests for security, concurrency, query & rendering fixes
├── test_fix_auth_security.py       # Token authentication, CSRF, host & CLI security tests
├── test_fix_engine_concurrency.py  # Engine lock ordering, inference concurrency & worker timeout tests
├── test_fix_engine_correctness.py  # Chrom ordering, track headers, motif hits & V-plot alignment tests
├── test_fix_interval_loading.py    # Off-lock single-file interval-set LRU & error-path tests
├── test_fix_yaml_interop.py        # YAML hardening, untrusted input & R colour-mapping tests
├── test_fix_frontend.py            # Unified fetch scheduler, session restore & resize-refetch tests
├── test_fix_followups.py           # Follow-up regression checks across backend & renderer
├── test_fix_engine_review2.py      # Engine track-attributes, inference, worker, interval & reload fixes
├── test_fix_models_hic_review2.py  # Hi-C clipping/folding, V-plot caps, cache eviction & edit validation tests
├── test_fix_server_yaml_review2.py # CSRF scheme, YAML alias guard/round-trip, CLI & API validation tests
└── test_moodspy_region_scan.py     # moodspy region scanning, motif collections & policy tests
```
