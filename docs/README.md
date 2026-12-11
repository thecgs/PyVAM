# PyVAM Web

This static web companion loads Pyodide from its CDN, then loads bundled PyVAM source and calls PyVAM's own `draw_circos_MT`, `draw_linear_MT`, and `draw_linear_MT_nonproportional` functions. Selected GenBank files stay in the visitor's browser; they are written only to Pyodide's in-memory virtual filesystem.

It supports selecting multiple files, circular maps, proportional linear maps, gene-order comparison, config-defined themes, config-defined alignment markers, gene-level colour overrides, and SVG, PDF, PNG, JPG, TIFF and EPS export. The image is a Matplotlib SVG emitted by PyVAM, rather than a JavaScript reimplementation.

At startup, a loading overlay shows progress while the runtime loads, and all input and plotting controls remain disabled until it is ready. The default source is `cdn.jsdelivr.net`. Script download, Python initialization and package loading each have a 45-second deadline on this source. A failure or timeout triggers a logged two-second countdown, then reloads the page using `fastly.jsdelivr.net`. Reloading discards partially initialized WASM. Fastly has 120-second script/Python deadlines and a 180-second package deadline; if it also fails, the overlay shows the error and a retry button without switching again. Application-source errors do not trigger CDN switching.

The runtime source selector remains available during loading and applies to both startup and the rendering worker. Explicit Fastly and local selections do not fall back to another source. After automatic fallback the URL contains `runtime-source=fastly`; remove that parameter or select jsDelivr to try the default again. The Fastly-specific hostname is an official jsDelivr testing endpoint, rather than its recommended production endpoint (see https://github.com/jsdelivr/jsdelivr/issues/18656). Resource completion messages help diagnose stalled downloads.

Each render opens a timestamped **Rendering log** below the preview. It shows runtime preparation, input order, drawing output, warnings and completion, cancellation or failure. Logs stay visible after rendering and reset when the next render starts; the panel can be collapsed.

Loading your own inputs and editing settings do not render automatically. Click **Render view** to draw or update the preview. The button keeps this name when settings change; the preview note indicates unapplied changes. During rendering, the same button becomes **Cancel rendering** and stops the background Web Worker immediately, including during its initialization. Completed SVG output remains available after cancellation; render again to enable the other export formats. Subsequent renders reuse the worker until it is cancelled or the inputs are cleared.

**Load example** retrieves 18 NCBI accessions and selects **Gene order**, the **gggenes** theme and **ND2** as the alignment anchor, with **Force reorientation for linear genomes** and **Add accession ID to species label** enabled. The example renders automatically once downloading finishes. Further parameter changes require clicking **Render view**.

The **INPUT GENOMES** list lets you rename loaded files and download each GenBank file separately or all files in one ZIP. Renames change the browser's Pyodide filename, so **Use filename as species name** uses the edited name without its extension. Drag a file or use its up/down controls to reorder genomes; render inputs and ZIP entries follow the list from top to bottom.

The export menu beside the preview defaults to **SVG** and supports **PDF**, **PNG**,
**JPG**, **TIFF** and **EPS**. Click the single **Export** button to download the
selected format. The **DPI** selector appears only for PNG/JPG/TIFF, defaults to
**300**, and supports 72, 150, 300, 600 and 1200 dpi. Changing format or DPI does
not redraw the preview. SVG/PDF/EPS are vector formats; JPG uses a white background.
Exports always reflect the displayed figure, including when settings have pending
changes. EPS does not preserve transparency.

Basic options, Labels, Legend, Circular appearance and GC content ring are
collapsed by default; expand each section to edit its settings. **Show feature labels**
controls gene text in all three views, including Gene order. Turning it off leaves
gene shapes, species names and the independently controlled legend intact. In
Linear view, **Show X axis** controls the coordinate scale row; turning it off
keeps the same genomic range and visible gene shapes.

## Circular rotation and linear-genome breaks

Choose **Circular**, select a gene in **Rotate / align at**, and click **Render view**.
Circular genomes rotate to the chosen gene by default. For a linear GenBank record,
check **Force reorientation for linear genomes** below the gene selector to allow
rotation. This changes the displayed origin, not the sequence strand or topology.
The 18-degree gap follows the original linear ends; gene bars, backbone and GC ring
share that gap. GC windows crossing the break are split and measured separately.
The artificial cut at the selected gene does not introduce a second physical gap.
If the gene is absent, the record retains its original orientation.

The Python API is `draw_circos_MT(path, start="ND1", force_reoriented=True)` in
`pyvam/drawMT.py`. The new argument defaults to `False` for linear genomes.

## Circular and linear label placement

In Circular mode, expand **Labels** to find **Gene label position**, offering
**All outside**,
**All inside**, and **By strand: + outside / − inside**. **Show label connector
lines** works with all three modes. Turning connectors off places text directly
beside the appropriate gene edge; text direction stays readable around the circle.
These settings change labels without moving gene tracks or the physical break.
**Show feature labels** still hides all gene text and its connectors.
In proportional **Linear** mode, the same controls offer **All above**, **All below**,
and **By strand: + above / − below**. Linear labels move horizontally during
avoidance and connectors remain attached to the original gene positions.
The controls stay in **Labels** and are hidden in **Gene order** mode.
Circular defaults to `outer` with connectors and overlap avoidance on. Linear
defaults to `strand` with both off. Switching modes restores their defaults.
Click **Render view** to apply changes.

Python callers can use `gene_label_position="outer"`, `"inner"` or `"strand"`,
in either `draw_circos_MT` or `draw_linear_MT`. Only these three position values
are accepted. Circular defaults to `gene_label_position="outer"`,
`show_label_lines=True`, and `avoid_label_overlap=True`; Linear defaults to
`gene_label_position="strand"`, `show_label_lines=False`, and `avoid_label_overlap=False`.

**Label gap (pt)** controls the vertical gap for Linear and radial gap for Circular,
with or without connectors. With connectors on, defaults are 6 pt (Linear) and
18 pt (Circular); with connectors off, both default to 2 pt. Leave it empty
for the default (`label_gap=None` in Python). The field is available whenever
labels are shown; switching modes
clears the field and restores the corresponding default. Python callers pass
`label_gap=10`, for example. Values must be finite and non-negative.
This controls spacing, not the total length of a slanted connector; it also
applies during overlap avoidance. These controls are listed first in **Labels**.
Use `GC_radius` (default 15), or the GC ring radius control on the webpage, to
leave room for inside labels. GC positioning is manual, not measured automatically.

**Avoid overlapping labels** applies only when labels and connector lines are
shown. Enable both checkboxes to use it. In Circular mode it spreads crowded groups along the circle in
the style of OGDRAW, preserving circular order and the original gene anchors.
Inner and outer groups are laid out separately using the rendered text size.
Connectors fan through the space between genes and labels to avoid cutting
through neighbouring text in dense inner groups.
Font sizes, names, abbreviation settings and figure dimensions are never changed.
The GC ring, centre information and gap are not avoidance constraints. If the
circumference cannot accommodate all labels, all remain visible and a warning
is logged; complete separation cannot be guaranteed in that case.
Python callers enable it with `show_label_lines=True, avoid_label_overlap=True`.

## Preview navigation

The preview toolbar provides zoom out/in, **Fit to window**, **100%** and
**Fullscreen**. New renders start at **100%**; use Fit to window to see the whole image. At 100%, the SVG uses its intrinsic dimensions in CSS
pixels; this is independent of export DPI. Zoom reaches 800%.

Drag the image to pan, or hold Ctrl/Command while scrolling to zoom around the
pointer. Ordinary scrolling still moves through the image. With the viewport
focused, use +/− to zoom, 0 for 100%, Home to fit, and arrow keys to scroll.
Fit mode follows viewport size changes. Fullscreen retains the toolbar; use its
exit button or Escape to return. Browsers without native fullscreen expand the
preview within the page instead. Touch users can drag to pan and use the zoom
buttons.

Preview navigation does not re-render the figure or modify downloads. A new
successful render resets to 100%; failed/cancelled renders retain the old preview.

For real-browser geometry and interaction checks, install Python Playwright and
Chromium (or set `BROWSER_PATH`), then run `python tests/web/preview-browser.py`.
The test uses a known-size SVG and requires no Pyodide downloads.

## Persistent runtime caching

On HTTPS (including GitHub Pages) or localhost, a Service Worker caches successfully
downloaded Pyodide 0.27.5 CDN resources: JavaScript, WASM, the standard library,
package metadata and Python dependencies. Subsequent visits and rendering workers
reuse these files from Cache Storage without requesting them again. The first visit
still needs downloads, and every refresh still initializes Python and imports packages;
this cache does not preserve a running interpreter or uploaded genomes.

Cache entries are scoped to this site's URL and runtime version. jsDelivr and Fastly
remain separate so source switching can recover from a bad source. Application files,
NCBI requests and mutable self-hosted `runtime/` files retain normal HTTP behavior.
Build metadata and the small bundled PyVAM source files are fetched without HTTP
caching. The page passes its exact source snapshot to every rendering worker,
including replacements after cancellation, to avoid mixing renderer versions.
Gene-order label hiding also supports older drawing functions without the
`show_gene_label` parameter. This is not a full offline-site cache. When upgrading
Pyodide, update the version in `sw.js` together with the page/worker runtime URLs.

If Service Workers or storage are unavailable, loading continues normally. Browsers
may evict stored resources under storage pressure. Startup failures offer **Clear
runtime cache and reload**; browser site-data settings can also remove cached files.
Cache setup waits at most four seconds before allowing normal startup to proceed.

Run `node --test tests/runtime-cache.test.mjs tests/web.test.mjs` for cache policy
and existing interaction regression tests.

## Local preview and local runtime

Run these commands from the repository root with Python 3.10 or newer. No pip installation is needed to prepare the site:

```bash
python scripts/prepare_web.py --output /tmp/pyvam-web --download-runtime
python -m http.server 8000 --bind 127.0.0.1 --directory /tmp/pyvam-web
```

Open **http://localhost:8000/?runtime-source=local**. The script downloads the official full Pyodide **0.27.5** release (200+ MB), extracts it into `/tmp/pyvam-web/runtime/`, and checks the runtime version plus all transitive Matplotlib/Biopython package files. Main-page Python and the rendering worker both load from this directory. See the [official deployment documentation](https://pyodide.org/en/0.27.5/usage/downloading-and-deploying.html). The `pyodide-core` archive is insufficient for offline drawing.

If automatic downloading is unavailable, download **pyodide-0.27.5.tar.bz2** from the [official release](https://github.com/pyodide/pyodide/releases/tag/0.27.5) on a connected machine, transfer it locally, and run:

```bash
python scripts/prepare_web.py --output /tmp/pyvam-web --runtime-archive /path/to/pyodide-0.27.5.tar.bz2
python -m http.server 8000 --bind 127.0.0.1 --directory /tmp/pyvam-web
```

You can use a persistent output directory instead of `/tmp/pyvam-web`. To update only the website, run `python scripts/prepare_web.py --output /tmp/pyvam-web` again; it preserves an installed runtime. Without runtime installation, that same command prepares a CDN-backed preview; open `http://localhost:8000/` in that case. Use HTTP, not `file://`. If the server runs on a remote machine, access it through an SSH port forward (`ssh -L 8000:127.0.0.1:8000 user@server`).

For a self-hosted deployment, serve the prepared directory, including `runtime/`, and open it with `?runtime-source=local`. This is separate from the default GitHub Pages build, which does not bundle the large runtime. Local GenBank upload, plotting and export work without external CDN requests in local mode. **Load example** and NCBI accession retrieval still need access to NCBI.

## Interaction regression tests

Run `node --test tests/web.test.mjs` from the repository root with Node.js 24. These offline tests use a minimal DOM fixture and real Worker threads with a simulated Python backend to verify manual rendering, parameter snapshots, cancellation during Worker startup and CPU-bound rendering, recovery, exports, automatic example rendering and startup control locking. They do not replace a browser smoke test with the actual Pyodide runtime. The Python test suite separately checks PyVAM rendering and the embedded web runtime.

## Deploy with GitHub Pages

The included workflow deploys this directory after a push to `main`. In the repository's **Settings → Pages**, set **Source** to **GitHub Actions** once. For a fork using another default branch, update `.github/workflows/pages.yml` accordingly.
