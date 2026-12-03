# PyVAM Web

This static web companion loads Pyodide from its CDN, then loads bundled PyVAM source and calls PyVAM's own `draw_circos_MT`, `draw_linear_MT`, and `draw_linear_MT_nonproportional` functions. Selected GenBank files stay in the visitor's browser; they are written only to Pyodide's in-memory virtual filesystem.

It supports selecting multiple files, circular maps, proportional linear maps, gene-order comparison, config-defined themes, config-defined alignment markers, gene-level colour overrides, and PDF, SVG, PNG and JPG export. The image is a Matplotlib SVG emitted by PyVAM, rather than a JavaScript reimplementation.

At startup, a loading overlay shows progress while the runtime loads, and all input and plotting controls remain disabled until it is ready. The default source is `cdn.jsdelivr.net`. Script download, Python initialization and package loading each have a 45-second deadline on this source. A failure or timeout triggers a logged two-second countdown, then reloads the page using `fastly.jsdelivr.net`. Reloading discards partially initialized WASM. Fastly has 120-second script/Python deadlines and a 180-second package deadline; if it also fails, the overlay shows the error and a retry button without switching again. Application-source errors do not trigger CDN switching.

The runtime source selector remains available during loading and applies to both startup and the rendering worker. Explicit Fastly and local selections do not fall back to another source. After automatic fallback the URL contains `runtime-source=fastly`; remove that parameter or select jsDelivr to try the default again. The Fastly-specific hostname is an official jsDelivr testing endpoint, rather than its recommended production endpoint (see https://github.com/jsdelivr/jsdelivr/issues/18656). Resource completion messages help diagnose stalled downloads.

Each render opens a timestamped **Rendering log** below the preview. It shows runtime preparation, input order, drawing output, warnings and completion, cancellation or failure. Logs stay visible after rendering and reset when the next render starts; the panel can be collapsed.

Loading your own inputs and editing settings do not render automatically. Click **Render view** to apply all selected options. During rendering, the same button becomes **Cancel rendering** and stops the background Web Worker immediately, including during its initialization. Completed SVG output remains available after cancellation; render again to enable PDF/PNG/JPG export. Subsequent renders reuse the worker until it is cancelled or the inputs are cleared.

**Load example** retrieves 18 NCBI accessions and selects **Gene order**, the **gggenes** theme and **ND2** as the alignment anchor, with **Force reorientation for linear genomes** and **Add accession ID to species label** enabled. The example renders automatically once downloading finishes. Further parameter changes still require clicking **Render view**.

The **INPUT GENOMES** list lets you rename loaded files and download each GenBank file separately or all files in one ZIP. Renames change the browser's Pyodide filename, so **Use filename as species name** uses the edited name without its extension. Drag a file or use its up/down controls to reorder genomes; render inputs and ZIP entries follow the list from top to bottom.

Download buttons are ordered **PDF**, **SVG**, **PNG**, **JPG**. The **PNG / JPG DPI** selector above them defaults to **300** and supports 72, 150, 300, 600 and 1200 dpi. It controls raster exports without redrawing the preview; PDF and SVG retain vector output. JPG uses a white background.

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
