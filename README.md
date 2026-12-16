# Misha Genome Browser (`mishadb-browser`)

An interactive, IGV-style genome browser backed directly by a connected [`pymisha`](https://github.com/tanaylab/pymisha) track database—no BigWig conversion, no intermediate files, and full access to misha's C++ streaming engine, virtual tracks, live expressions, `gscreen`, and PWM motif scanning.

## Highlights

- **Direct `pymisha` C++ streaming**: Active tracks sharing the same effective bin size are evaluated jointly in a single `pm.gextract(...)` pass, with GZip response compression and lazy-rendered sidebar trees built for 160k+ track databases.
- **Multi-Track Heatmap Rows**: Stack up to 200 tracks (e.g., ~40+ metacell ATAC tracks) into one compact canvas heatmap row fetched in a single `gextract` pass, with one-click **`+ hm`** from any sidebar folder, regex/substring picker, 6 colormaps (`viridis`, `magma`, `inferno`, `whiteRed`, `blues`, `rdbu`), `0–98th %ile` / per-row / fixed scaling, `log2` and row `z-score` transforms, and `Alt+Click` to pop any row out as a wiggle track.
- **Shareable View URLs**: The URL hash encodes the locus **and** active tracks, virtual tracks, and track settings (deflate-compressed base64url, plus simple `#chr1:1000-2000&tracks=a,b` links) so any view can be shared via the **Share** button.
- **`tanaylab/misha.browser` YAML Interop**: Export the current interactive view as a [`misha.browser`](https://github.com/tanaylab/misha.browser) YAML config for publication-quality `ggplot2` figures, import existing YAML configs from **Sessions ▾**, or launch directly with `misha-browser --config view.yaml`.
- **Per-track bin-size & aggregator selection**: Choose `Auto` (pixel-matched), `Native` (exact stored sparse coordinates via `iterator=<track>`—ideal for 1 bp ChEC-seq tracks), `1 bp`, `5 bp`, `10 bp`, `20 bp`, `100 bp`, `1 kb`, or custom bp. Includes a zoom-clamp safeguard (`25,000` bin cap with amber indicator badge) and per-pixel min/max canvas envelope rendering so 1 bp spikes never disappear to sub-pixel aliasing.
- **Guided Virtual Track Builder (`gvtrack_create`)**: 4 dedicated modes (**Signal Window**, **Feature Distance**, **Interval Cover**, **DNA k-mer**) with searchable source picker, flanking window chips (`±100 bp` to `±5 kb`), auto-suggested identifiers, and a live `pm.gvtrack_create(...)` preview.
- **Live Expressions**: Plot on-the-fly element-wise Python/NumPy misha formulas (`np.log2(a + 1) - np.log2(b + 1)`, NaN-safe means, virtual track combinations) with per-track error isolation and positive/negative split coloring.
- **PSSM / PWM Motif Scanning**: Built-in starter motifs + IUPAC consensus, matrix paste, and JASPAR / MEME / HOMER file import (via `gseq_read_jaspar`, `gseq_read_meme`, `gseq_read_homer`) with a live DNA Sequence Logo preview, strand-resolved **Motif Hits** (`+`/`−` oriented arrows with a gutter threshold slider and zoomed-out `pwm.count` density), and continuous **PWM Score** tracks (`pwm.max`, `pwm` LSE, `pwm.count`).
- **Peak / `gscreen` Navigator**: Run live `pm.gscreen(...)` queries directly from the browser (with `gquantiles(..., percentiles=...)` threshold calibration and max-signal ranking) or paste/upload BED/locus lists and step through peaks with `[` and `]`.
- **IGV Essentials & Productivity**:
  - Real `cytoband` chromosome ideogram (click/drag to jump), coordinate ruler, and base-colored reference DNA sequence (`≤ 400 bp`, with soft-mask dimming).
  - Composite gene models (`exons` supporting both RefSeq `name`/`geneName` and UCSC knownGene `kgID`/`geneSymbol` columns + introns + directional chevrons + isoform toggle) and O(log N) cached interval sets (with ENCODE cCRE color coding and zoomed-out density mode).
  - **Group Autoscale** (`A` / `B` / `C`), Fixed Y-scale, 99th-percentile Y-max helper, rolling **smooth**, `log2(|x|+1)`, viewport **z-score**, horizontal **reference lines**, and in-expression `NaN → 0`.
  - Auto-saved sessions (`localStorage`), named presets, portable **Session JSON** & **`misha.browser` YAML** export/import, **Copy DNA FASTA** (`≤ 50 kb`), **Copy `pymisha` Python snippet**, dark/light themes, bookmarks, and **PNG export**.

---

## Quick Start

Requires Python `>= 3.10` and a local Misha track database.

```bash
git clone https://github.com/vmindel/mishadb-browser.git
cd mishadb-browser

python3 -m venv .venv
.venv/bin/pip install -e .

# Launch connected to your Misha DB
.venv/bin/misha-browser --db /path/to/your/misha_db --port 8765
```

> **Tip (project symlink convention):** Create a symlink `ln -s /path/to/your/misha_db db` in the repo root, then simply run `.venv/bin/misha-browser` (defaults to `--db db`).

### CLI Options

| Flag | Default | Description |
|---|---|---|
| `--db PATH` | `db` | Path to the Misha database root (`<GROOT>`); falls back to `misha_root` from `--config` if given |
| `--config PATH` | *(none)* | Optional `tanaylab/misha.browser` YAML config to load on startup |
| `--profile NAME` | *(auto)* | Optional profile name inside `--config` YAML (`local`, `server`, etc.) |
| `--dataset PATH` | *(none)* | Optional extra Misha dataset directory (`gdataset_load`, repeatable) |
| `--host HOST` | `127.0.0.1` | Bind address |
| `--port PORT` | `8765` | Bind port |
| `--allowed-host NAME` | *(none)* | Extra `Host` header value to accept (repeatable; `*` accepts any). Needed for remote access when binding to a non-loopback address |
| `--no-open` | `false` | Do not auto-open a browser tab on launch |

> **Security:** the server has no authentication. It binds to `127.0.0.1` and only accepts requests whose `Host` header is `localhost` / `127.0.0.1` (this blocks DNS-rebinding attacks from web pages you visit). Binding to `0.0.0.0` exposes every track in the DB to your network; do it only on a trusted network, together with `--allowed-host <your-hostname-or-ip>`.

---

## Controls & Keyboard Shortcuts

| Action | Gesture / Key |
|---|---|
| Pan left / right | Click + drag on any track or ruler, horizontal scroll, or `←` / `→` |
| Zoom in / out | Mouse wheel / pinch (anchored under cursor), `+` / `-`, or double-click |
| Box zoom | `Shift` + drag across ruler or any track |
| Jump along chromosome | Click or drag on the top chromosome ideogram |
| Search gene or locus | `/` (accepts gene symbols like `Hand1` or coordinates like `chr1:3,670,000-3,680,000`) |
| Previous / Next peak | `[` / `]` (when a `gscreen` or BED peak queue is loaded) |
| Toggle left explorer | `b` |

**Coordinates** are misha-native: 0-based, half-open (`chr1:1000-2000` covers bases 1000…1999 in 0-based terms). This is what `pymisha` uses, and what the *Copy `pymisha` snippet* export emits; note that IGV and the UCSC browser *display* 1-based starts, so a locus copied from them is off by one at the start.

---

## Tests

```bash
.venv/bin/pip install -e '.[dev]'
.venv/bin/pytest
```

`tests/test_pssm.py` needs no database. `tests/test_api.py` runs end-to-end against the mm10 DB this project was developed with (`./db` or `MISHA_BROWSER_TEST_DB=/path/to/db`) and is skipped when it is absent.

---

## Documentation & Architecture

See [docs/guide.md](docs/guide.md) for:
- Per-track bin size & sparse `Native` mode behavior
- Virtual Track modes, Live Expression syntax, and PSSM scanning details
- Session JSON portability, `gscreen` Peak Navigator, and backend REST API reference

### Project Layout

```text
misha_browser/
├── cli.py           # CLI launcher (`misha-browser`)
├── engine.py        # Thread-safe pymisha query engine, caching, gextract & heatmap batching
├── worker.py        # Separate process for slow genome-wide jobs (gscreen, gquantiles)
├── pssm.py          # Built-in motifs, IUPAC/JASPAR/MEME/HOMER parsers, score calibration
├── yaml_interop.py  # Import/export for tanaylab/misha.browser YAML configs
├── server.py        # FastAPI application, GZip middleware & REST API
└── static/
    ├── index.html   # Browser layout & modals
    ├── styles.css   # Dark & light themes
    ├── renderer.js  # High-DPI HTML5 Canvas renderers (ideogram, DNA, signals, heatmaps, genes, motifs, logos)
    └── app.js       # State, pan/zoom, shareable URLs, lazy sidebar, sessions, peak navigator, export/copy
tests/
├── test_pssm.py              # Motif parser/calibration unit tests (no DB required)
├── test_feedback_features.py # Synthetic-DB tests (chroms, knownGene, gzip, heatmaps, YAML interop)
└── test_api.py               # End-to-end API tests against a local Misha DB
```

## Running Tests

With a Misha DB symlinked at `./db`:

```bash
.venv/bin/pip install httpx
.venv/bin/python tests/test_api.py
```
