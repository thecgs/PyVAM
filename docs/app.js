const RUNTIME_SOURCES = {
  jsdelivr: "https://cdn.jsdelivr.net/pyodide/v0.27.5/full/",
  fastly: "https://fastly.jsdelivr.net/pyodide/v0.27.5/full/",
  local: new URL("./runtime/", window.location.href).href,
};
const requestedSource = new URL(window.location.href).searchParams.get("runtime-source");
const runtimeSource = Object.hasOwn(RUNTIME_SOURCES, requestedSource) ? requestedSource : "jsdelivr";
const PYODIDE_URL = RUNTIME_SOURCES[runtimeSource];
let runtimeSwitchPending = false;
const PYVAM_SOURCE_REVISION = "20261211labelgap";
const PYVAM_FILES = ["config.py", "parserGB.py", "drawMT.py"];
let PYVAM_VERSION = "v1.0.3";
let PYVAM_COMMIT = "unknown";
const EXAMPLE_ACCESSIONS = ["MK804158","MK804156","MK804154","MK804151","MK804150","MK804153","MK804152","MK804164","MK784108","MK804148","MK804159","MK804149","MK804157","MK804155","MK804160","MK804163","MK804162","MK804161"];
const $ = (s) => document.querySelector(s);
const el = { files: $("#file-input"), selectedFiles: $("#selected-files"), inputTitle: $("#input-title"), chooseFiles: $("#choose-files"), accessions: $("#accession-input"), addAccessions: $("#add-accessions"), status: $("#runtime-status"), summary: $("#file-summary"), title: $("#plot-title"), note: $("#plot-note"), stats: $("#stats"), plot: $("#plot"), render: $("#render-button"), exportButton: $("#export-button"), exportFormat: $("#export-format"), downloadGenbanks: $("#download-genbanks"), cancel: $("#cancel-button"), progress: $("#task-progress"), reset: $("#reset-button"), theme: $("#theme"), customColors: $("#custom-colors"), start: $("#start-feature"), labels: $("#show-labels") };
const state = { pyodide: null, sources: {}, ready: false, files: [], inputs: [], nextInputId: 0, image: null, options: null, classOverrides: {}, exampleTask: null, cancelRequested: false, ncbiController: null, cpThemeDefaultApplied: false, renderer: null, renderTask: null, exportTask: null, archiveTask: null, figureAvailable: false, renderedView: null, revision: 0 };
const preview = createPlotPreview(document);
const EXPORT_FORMATS = {
  svg: { mime: "image/svg+xml", raster: false },
  pdf: { mime: "application/pdf", raster: false },
  png: { mime: "image/png", raster: true },
  jpg: { mime: "image/jpeg", raster: true },
  tiff: { mime: "image/tiff", raster: true },
  eps: { mime: "application/postscript", raster: false },
};
const mode = () => document.querySelector('input[name="view"]:checked').value;
const status = (text) => { el.status.textContent = text; };
const esc = (text) => String(text).replace(/[&<>"']/g, (c) => ({ "&":"&amp;", "<":"&lt;", ">":"&gt;", '"':"&quot;", "'":"&#039;" })[c]);
function hexTextColour(hex) { const value = hex.replace("#", ""); const brightness = (Number.parseInt(value.slice(0, 2), 16) * 299 + Number.parseInt(value.slice(2, 4), 16) * 587 + Number.parseInt(value.slice(4, 6), 16) * 114) / 1000; return brightness > 160 ? "#172a32" : "#ffffff"; }

const runtime = String.raw`
import base64, inspect, json, os, warnings
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pyvam import get_features, draw_circos_MT, draw_linear_MT, draw_linear_MT_nonproportional
from pyvam.config import (MTColors, CommonNamesDict, CommonNamesDict_cp, FullName2AbbrName,
                          CPColors_by_OGDRAW, CPColorGroups, cp_gene_group)
from pyvam.parserGB import RotationWarning, ChloroplastWarning

GENE_CLASSES = {
    "Complex I (NADH dehydrogenase)": ["ND1", "ND2", "ND3", "ND4L", "ND4", "ND5", "ND6"],
    "Complex IV (Cytochrome c oxidase)": ["COX1", "COX2", "COX3"],
    "ATP synthase": ["ATPase6", "ATPase8"],
    "Cytochrome b": ["Cytb"],
    "transfer RNA": [name for name in next(iter(MTColors.values())) if name.startswith("tRNA-")],
    "ribosomal RNA": ["12S rRNA", "16S rRNA"],
    "D-loop (Non-coding region)": ["D-loop"],
    "Other genes": ["Other genes"],
}

CP_GENE_CLASSES = {group: [name for name in CPColors_by_OGDRAW
                           if name != "source" and cp_gene_group(name) == group]
                   for group, color, pattern in CPColorGroups}

def classes_for_theme(theme):
    return CP_GENE_CLASSES if theme == "OGDRAW_CP" else GENE_CLASSES


def pyvam_options():
    return json.dumps({
        "themes": sorted(MTColors),
        "markers": sorted(set(CommonNamesDict.values()), key=str.casefold),
        "cp_markers": sorted(set(CommonNamesDict.values()) | set(CommonNamesDict_cp.values()), key=str.casefold),
        "marker_labels": {name: f"{name} = {abbr}" for name, abbr in FullName2AbbrName.items() if name.startswith("tRNA-")},
        "class_colours": {theme: {klass: palette.get(members[0], palette.get("Other genes", "#808080"))[:7] for klass, members in classes_for_theme(theme).items() if members} for theme, palette in MTColors.items()},
    })

def pyvam_describe(paths_json):
    paths = json.loads(paths_json)
    result = []
    for path in paths:
        features = get_features(path, isfilename2species=True)
        source = features[0] if features else None
        result.append({
            "name": source.name if source is not None else os.path.basename(path),
            "length": len(source.location) if source is not None else 0,
            "features": max(len(features) - 1, 0),
            "is_cp": source is not None and source.organelle == "chloroplast",
        })
    return json.dumps(result)

def pyvam_render(*args):
    global _web_warnings
    _web_warnings = []
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always", RotationWarning)
        warnings.simplefilter("always", ChloroplastWarning)
        result = _pyvam_render(*args)
    _web_warnings = list(dict.fromkeys(str(item.message) for item in captured))
    return result

def _pyvam_render(paths_json, view, theme, start, labels, custom_colors_json, options_json):
    # The image comes from PyVAM's public drawing API, not browser-side SVG code.
    paths = json.loads(paths_json)
    print(f"Drawing {view} view for {len(paths)} genome(s)", flush=True)
    plt.close("all")
    class_colours = json.loads(custom_colors_json)
    # Preserve each PyVAM theme exactly (including RGBA alpha) unless the user
    # explicitly changes a class colour in the web UI.
    colors = theme
    if class_colours:
        colors = dict(MTColors[theme.upper()])
        for klass, colour in class_colours.items():
            for gene in classes_for_theme(theme)[klass]: colors[gene] = colour
    web = json.loads(options_json)
    options = dict(colors=colors, start=start or None, isfilename2species=web["isfilename2species"],
                   abbr=web["abbr"], add_id=web["add_id"], remove_NCR=web["remove_ncr"], dpi=150)
    legend_position = web["legend_position"]
    if legend_position is not None: options["legend_postion"] = tuple(legend_position)
    if web["legend_size"] is not None: options["legend_size"] = web["legend_size"]
    if view == "circular":
        columns = min(3, len(paths)); rows = (len(paths) + columns - 1) // columns
        fig, axes = plt.subplots(rows, columns, subplot_kw={"projection": "polar"}, figsize=(7 * columns, 7 * rows), squeeze=False)
        for index, (path, axis) in enumerate(zip(paths, axes.flat)):
            print(f"Drawing genome {index + 1}/{len(paths)}: {os.path.basename(path)}", flush=True)
            circos_options = dict(options, show_gene_label=labels,
                                  force_reoriented=web["force_reoriented"],
                                  show_legend=web["show_legend"] and index == len(paths) - 1,
                                  show_GC_circos=web["show_gc_circos"],
                                  gene_label_position=web.get("gene_label_position") or "outer",
                                  show_label_lines=web.get("show_label_lines", True),
                                  avoid_label_overlap=web.get("avoid_label_overlap", True),
                                  show_info=web["show_info"], direction=web["direction"],
                                  tidyname=web["tidyname"])
            if web.get("label_gap") is not None: circos_options["label_gap"] = web["label_gap"]
            if web["gene_label_size"] is not None: circos_options["gene_label_size"] = web["gene_label_size"]
            for key in ("radius", "info_fontsize", "GC_circos_height", "GC_circos_bin", "GC_circos_step", "GC_radius"):
                if web[key] is not None: circos_options[key] = web[key]
            circos_options["GC_circos_color"] = web["GC_circos_color"]
            draw_circos_MT(path, axes=axis, **circos_options)
        for axis in list(axes.flat)[len(paths):]: axis.set_visible(False)
    elif view == "linear":
        linear_options = dict(options, show_gene_label=labels, show_legend=web["show_legend"],
                              force_reoriented=web["force_reoriented"], show_info=web["show_info"],
                              show_xaxis=web["show_xaxis"], tidyname=web["tidyname"],
                              gene_label_position=web.get("gene_label_position") or "strand",
                              show_label_lines=web.get("show_label_lines", False),
                              avoid_label_overlap=web.get("avoid_label_overlap", False))
        for key in ("gene_label_size", "gene_label_color", "species_label_size", "species_label_color",
                    "info_fontsize", "xaxisfontsize", "hspace", "subplot_height_cex"):
            if web[key] is not None: linear_options[key] = web[key]
        if web.get("label_gap") is not None: linear_options["label_gap"] = web["label_gap"]
        fig, _ = draw_linear_MT(paths, **linear_options)
    else:
        order_options = dict(options, gene_label_size=web["gene_label_size"] if web["gene_label_size"] is not None else 9,
                             show_legend=web["show_legend"], force_reoriented=web["force_reoriented"])
        supports_labels = "show_gene_label" in inspect.signature(draw_linear_MT_nonproportional).parameters
        if supports_labels: order_options["show_gene_label"] = labels
        for key in ("gene_label_color", "species_label_size", "species_label_color", "height"):
            if web[key] is not None: order_options[key] = web[key]
        fig, order_axes = draw_linear_MT_nonproportional(paths, **order_options)
        if not supports_labels and not labels:
            # Older renderers only create gene labels in axes.texts. Species
            # tick labels and the separately controlled legend remain visible.
            for text in order_axes.texts: text.set_visible(False)
    global _web_figure
    try: plt.close(_web_figure)
    except NameError: pass
    _web_figure = fig
    output = "/home/pyvam-output.svg"
    print("Saving SVG preview…", flush=True)
    fig.savefig(output, format="svg", bbox_inches="tight", dpi=150)
    with open(output, "rb") as handle: return base64.b64encode(handle.read()).decode("ascii")

def pyvam_export(output_format, dpi=300):
    if "_web_figure" not in globals(): raise ValueError("render a PyVAM figure before exporting")
    output = f"/home/pyvam-output.{output_format}"
    kwargs = {"format": output_format, "bbox_inches": "tight"}
    if output_format in ("png", "jpg", "tiff"): kwargs["dpi"] = dpi
    if output_format == "jpg": kwargs.update(facecolor="white", transparent=False)
    _web_figure.savefig(output, **kwargs)
    with open(output, "rb") as handle: return base64.b64encode(handle.read()).decode("ascii")

def pyvam_archive(paths_json):
    import io, zipfile
    output = io.BytesIO()
    used = set()
    with zipfile.ZipFile(output, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for path in json.loads(paths_json):
            name = os.path.basename(path)
            stem, extension = os.path.splitext(name)
            number = 2
            while name.casefold() in used:
                name = f"{stem} ({number}){extension}"
                number += 1
            used.add(name.casefold())
            archive.write(path, arcname=name)
    return base64.b64encode(output.getvalue()).decode("ascii")
`;

function updateAnchorOptions(theme) {
  if (!state.options) return;
  const options = state.options;
  const selected = el.start.value;
  const markers = theme === "OGDRAW_CP" ? options.cp_markers : options.markers;
  el.start.innerHTML = `<option value="">GenBank origin</option>${markers.map((name) => `<option value="${esc(name)}">${esc(options.marker_labels[name] || name)}</option>`).join("")}`;
  el.start.value = markers.includes(selected) ? selected : "";
  el.start.disabled = false;
}

function colourEditors(theme) {
  updateAnchorOptions(theme);
  state.classOverrides = {};
  const palette = state.options.class_colours[theme] || {};
  el.customColors.innerHTML = Object.entries(palette).map(([name, colour]) => `<label class="colour-row" style="--class-color:${esc(colour)}"><span class="class-name">${esc(name)}</span><input class="hex-colour" type="color" value="${esc(colour)}" data-class-colour="${esc(name)}" aria-label="${esc(name)} colour" /></label>`).join("");
}

function populatePyvamOptions(options) {
  state.options = options;
  el.theme.innerHTML = options.themes.map((name) => `<option value="${esc(name)}">${esc(name)}</option>`).join("");
  el.theme.value = "MITOFISH";
  el.theme.disabled = false;

  colourEditors(el.theme.value);
}

function applyExampleOptions() {
  document.querySelector('input[name="view"][value="order"]').checked = true;
  $("#force-reoriented").checked = true;
  $("#add-id").checked = true;
  if (state.options) {
    el.theme.value = "GGGENES";
    colourEditors(el.theme.value);
    el.start.value = "ND2";
  }
  updateViewOptions();
  markPendingRender();
}

function startupLog(message) {
  const output = $("#startup-log");
  output.textContent += `[${new Date().toLocaleTimeString()}] ${String(message)}\n`;
  output.scrollTop = output.scrollHeight;
}

async function startupStage(message, operation, timeoutMs = 120000) {
  status(message);
  $("#loading-detail").textContent = message;
  startupLog(message);
  let timer;
  try {
    return await Promise.race([
      Promise.resolve().then(operation),
      new Promise((_, reject) => {
        timer = setTimeout(() => reject(new Error(`${message} Timed out after ${timeoutMs / 1000}s. Check access to ${PYODIDE_URL}`)), timeoutMs);
      }),
    ]);
  } finally { clearTimeout(timer); }
}

async function runtimeStage(message, operation, timeoutMs = 120000) {
  try {
    return await startupStage(message, operation, runtimeSource === "jsdelivr" ? 45000 : timeoutMs);
  } catch (error) {
    if (runtimeSource !== "jsdelivr") throw error;
    runtimeSwitchPending = true;
    startupLog(`jsDelivr failed: ${error.message}`);
    const messageText = "Switching to Fastly in 2 seconds…";
    startupLog(messageText);
    status(messageText);
    $("#loading-detail").textContent = messageText;
    // A fresh page discards partially initialized WASM and outstanding downloads.
    await new Promise(resolve => setTimeout(resolve, 2000));
    const url = new URL(window.location.href);
    url.searchParams.set("runtime-source", "fastly");
    url.searchParams.set("runtime-fallback", "jsdelivr");
    window.location.replace(url.href);
    throw error;
  }
}

async function initialise() {
  let resourceObserver;
  try {
    await enableRuntimeCache();
    startupLog(`Runtime source: ${PYODIDE_URL}`);
    if (runtimeSource === "fastly" && new URL(window.location.href).searchParams.get("runtime-fallback") === "jsdelivr") {
      startupLog("Automatically switched from jsDelivr after a failed or timed-out startup. Retrying with Fastly.");
    }
    if (typeof PerformanceObserver !== "undefined") {
      resourceObserver = new PerformanceObserver((list) => {
        for (const entry of list.getEntries()) {
          if (entry.name.startsWith(PYODIDE_URL)) startupLog(`Resource request finished: ${entry.name.slice(PYODIDE_URL.length)} (${(entry.duration / 1000).toFixed(1)}s)`);
        }
      });
      resourceObserver.observe({ type: "resource", buffered: true });
    }
    try {
      const response = await startupStage("Reading site version…", () => fetch("./build-info.json", {cache: "no-store"}), 10000);
      if (response.ok) {
        const metadata = await response.json();
        if (typeof metadata.version === "string") PYVAM_VERSION = metadata.version;
        if (typeof metadata.commit === "string") PYVAM_COMMIT = metadata.commit;
      }
    } catch (error) { console.warn("Unable to load build version metadata", error); }
    await runtimeStage("Loading pyodide.js (local cache when available)…", () => new Promise((ok, fail) => {
      const tag = document.createElement("script"); tag.src = `${PYODIDE_URL}pyodide.js`;
      tag.onload = ok;
      tag.onerror = () => fail(new Error(`Unable to download ${tag.src}`));
      document.head.append(tag);
    }));
    state.pyodide = await runtimeStage("Initializing Python (WebAssembly and standard library)…", () => window.loadPyodide({ indexURL: PYODIDE_URL, stdout: startupLog, stderr: startupLog }));
    await runtimeStage("Loading Matplotlib and Biopython…", () => state.pyodide.loadPackage(["matplotlib", "biopython"]), 180000);
    state.pyodide.FS.mkdirTree("/home/pyvam");
    for (const name of PYVAM_FILES) {
      await startupStage(`Loading PyVAM source: ${name}…`, async () => {
        const response = await fetch(`./pyvam/${name}?v=${PYVAM_SOURCE_REVISION}`, { cache: "no-store" });
        if (!response.ok) throw new Error(`bundled PyVAM source unavailable: ${name} (HTTP ${response.status})`);
        const source = await response.text();
        state.sources[name] = source;
        state.pyodide.FS.writeFile(`/home/pyvam/${name}`, source);
      });
    }
    state.pyodide.FS.writeFile("/home/pyvam/__init__.py", "from .parserGB import get_features\nfrom .drawMT import draw_circos_MT, draw_linear_MT, draw_linear_MT_nonproportional\n");
    await state.pyodide.runPythonAsync("import sys; sys.path.insert(0, '/home')");
    await startupStage("Preparing PyVAM themes and drawing options…", () => state.pyodide.runPythonAsync(runtime));
    populatePyvamOptions(JSON.parse(await state.pyodide.runPythonAsync("pyvam_options()")));
    state.ready = true;
    document.querySelectorAll(".layout input, .layout select, .layout textarea, .layout button").forEach((node) => { node.disabled = false; });
    $("#app-layout").inert = false;
    $("#app-layout").setAttribute("aria-busy", "false");
    $("#startup-loading").hidden = true;
    updateActionButtons();
    status(`PyVAM ${PYVAM_VERSION} (${PYVAM_COMMIT.slice(0, 7)}) renderer ready`);
  } catch (error) {
    if (runtimeSwitchPending) return;
    startupLog(`Startup failed: ${error.message}`);
    state.ready = false;
    updateActionButtons();
    status("PyVAM runtime unavailable");
    $("#app-layout").inert = true;
    $("#startup-loading").hidden = false;
    $("#app-layout").setAttribute("aria-busy", "false");
    $("#loading-spinner").hidden = true;
    $("#loading-title").textContent = "Unable to load PyVAM";
    $("#loading-detail").textContent = `${error.message}. Check your connection and reload to try again.`;
    $("#reload-runtime").hidden = false;
    $("#clear-runtime-cache").hidden = false;
    el.summary.textContent = `Unable to load PyVAM: ${error.message}`;
    console.error(error);
  } finally { resourceObserver?.disconnect(); }
}

async function enableRuntimeCache() {
  if (typeof navigator === "undefined" || !navigator.serviceWorker || !window.isSecureContext) {
    startupLog("Persistent runtime cache unavailable; using normal browser caching.");
    return;
  }
  let timer;
  let onChange;
  let finished = false;
  const serviceWorker = navigator.serviceWorker;
  try {
    await Promise.race([
      (async () => {
        await serviceWorker.register("./sw.js", { scope: "./", updateViaCache: "none" });
        if (finished) return;
        if (!serviceWorker.controller) await new Promise(resolve => {
          onChange = resolve;
          serviceWorker.addEventListener("controllerchange", onChange);
          if (serviceWorker.controller) resolve();
        });
      })(),
      new Promise((_, reject) => { timer = setTimeout(() => reject(new Error("Cache setup timed out")), 4000); }),
    ]);
    startupLog("Runtime cache enabled. Downloaded Python libraries are reused on later visits; Python still initializes each time.");
  } catch (error) {
    startupLog(`Runtime cache not ready; continuing with normal downloads. ${error.message}`);
  } finally {
    finished = true;
    clearTimeout(timer);
    if (onChange) serviceWorker.removeEventListener("controllerchange", onChange);
  }
}

function updateStats(rows) {
  el.stats.innerHTML = rows.map((r) => `<div class="stat"><strong title="${esc(r.name)}">${esc(r.name)}</strong><span>${Number(r.length).toLocaleString()} bp · ${r.features} PyVAM features</span></div>`).join("");
}

function safeFilenamePart(value, fallback) {
  const cleaned = String(value || "").trim().replace(/[^A-Za-z0-9._-]+/g, "_").replace(/^[_\.]+|[_\.]+$/g, "");
  return cleaned || fallback;
}

function ncbiFilename(genbankText, accession) {
  const organism = genbankText.match(/^\s{2}ORGANISM\s+(.+)$/m)?.[1];
  const species = safeFilenamePart(organism, "species");
  const stableAccession = safeFilenamePart(accession.replace(/\.\d+$/, ""), "accession");
  return `${species}_${stableAccession}.gb`;
}

function syncFiles() {
  state.files = state.inputs.filter((item) => item.path && item.status !== "error").map((item) => item.path);
  markPendingRender();
}

function addInput(path, label, metadata = {}) {
  state.inputs.push({ id: ++state.nextInputId, path, label, originalLabel: label, status: "ready", ...metadata });
  syncFiles();
}

function renderSelectedFiles() {
  const count = state.inputs.length;
  el.inputTitle.textContent = `${count} GenBank file${count === 1 ? "" : "s"}`;
  if (!count) { el.selectedFiles.textContent = "No GenBank files selected."; return; }
  el.selectedFiles.innerHTML = state.inputs.map((item, index) => {
    const stateText = item.status === "downloading" ? "Downloading…" : item.status === "error" ? `Failed: ${item.error || "unknown error"}` : item.accession ? `NCBI: ${item.accession}` : "Ready";
    const retry = item.status === "error" && item.accession ? `<button class="retry-file" type="button" data-retry-id="${item.id}">Retry</button>` : "";
    const details = `Original: ${item.originalLabel || item.label}\n${stateText}`;
    const ready = item.path && item.status === "ready";
    const disabled = state.ncbiController || state.archiveTask ? " disabled" : "";
    const filename = ready
      ? `<input class="filename-input" type="text" value="${esc(item.path.split("/").pop())}" data-rename-id="${item.id}" aria-label="Filename for input ${item.id}" spellcheck="false"${disabled} />`
      : `<span>${esc(item.label)}</span>`;
    const download = ready ? `<button class="download-file" type="button" data-download-id="${item.id}"${disabled}>Download</button>` : "";
    const reorder = `<button class="reorder-file" type="button" data-drag-id="${item.id}" draggable="${!disabled}" title="Drag to reorder" aria-label="Drag to reorder ${esc(item.label)}"${disabled}>↕</button><button class="reorder-file" type="button" data-move-id="${item.id}" data-direction="-1" title="Move up" aria-label="Move ${esc(item.label)} up"${disabled || (index === 0 ? " disabled" : "")}>↑</button><button class="reorder-file" type="button" data-move-id="${item.id}" data-direction="1" title="Move down" aria-label="Move ${esc(item.label)} down"${disabled || (index === count - 1 ? " disabled" : "")}>↓</button>`;
    return `<div class="selected-file" data-file-id="${item.id}" title="${esc(details)}">${filename}<div class="file-actions">${reorder}<small>${esc(stateText)}</small>${retry}${download}<button class="remove-file" type="button" data-input-id="${item.id}" aria-label="Remove ${esc(item.label)}">×</button></div></div>`;
  }).join("");
}

function moveInput(id, newIndex) {
  if (!state.ready || state.ncbiController || state.archiveTask || !commitFilenames()) return;
  const oldIndex = state.inputs.findIndex((item) => item.id === id);
  if (oldIndex < 0 || newIndex < 0 || newIndex >= state.inputs.length || newIndex === oldIndex) return;
  const [item] = state.inputs.splice(oldIndex, 1);
  state.inputs.splice(newIndex, 0, item);
  syncFiles();
  renderSelectedFiles();
  void refreshInputs();
}

function commitFilename(input) {
  const item = state.inputs.find((entry) => entry.id === Number(input.dataset.renameId));
  if (!item?.path || item.status !== "ready") return true;
  const oldName = item.path.split("/").pop();
  let name = input.value.trim();
  try {
    if (!name || name === "." || name === ".." || /[\\/\x00-\x1f\x7f]/.test(name)) {
      throw new Error("Enter a filename without slashes or control characters.");
    }
    // Keep a real extension so PyVAM's filename-to-species option removes only
    // the extension, including for names such as H. sapiens.
    if (name !== oldName && !/\.(gb|gbk|genbank|txt)$/i.test(name)) name += oldName.match(/\.[^.]+$/)?.[0] || ".gb";
    if (!name.replace(/\.[^.]+$/, "").trim()) throw new Error("Enter a name before the file extension.");
    if (name !== oldName) {
      const path = item.path.slice(0, item.path.lastIndexOf("/") + 1) + name;
      if (state.inputs.some((entry) => entry !== item && entry.path === path)) throw new Error("Another input already uses this filename.");
      state.pyodide.FS.rename(item.path, path);
      item.path = path;
      item.label = name;
      syncFiles();
      const summaryName = el.stats.querySelectorAll(".stat strong")[state.files.indexOf(path)];
      if (summaryName) summaryName.textContent = summaryName.title = name.replace(/\.[^.]+$/, "").replace(/_/g, " ");
      input.closest(".selected-file").querySelector(".remove-file").setAttribute("aria-label", `Remove ${name}`);
    }
    input.value = name;
    input.setCustomValidity("");
    return true;
  } catch (error) {
    input.setCustomValidity(error.message);
    input.reportValidity();
    el.note.textContent = `Could not rename file: ${error.message}`;
    return false;
  }
}

function commitFilenames() {
  return [...el.selectedFiles.querySelectorAll("[data-rename-id]")].every(commitFilename);
}

function downloadGenbank(item) {
  const input = el.selectedFiles.querySelector(`[data-rename-id="${item.id}"]`);
  if (!input || !commitFilename(input)) return;
  const blob = new Blob([state.pyodide.FS.readFile(item.path)], { type: "application/octet-stream" });
  const url = URL.createObjectURL(blob);
  const link = Object.assign(document.createElement("a"), { href: url, download: item.path.split("/").pop() });
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

async function downloadGenbanks() {
  if (!state.ready || !state.files.length || state.ncbiController || state.archiveTask || !commitFilenames()) return;
  const task = {};
  state.archiveTask = task;
  updateActionButtons();
  try {
    const paths = JSON.stringify(state.files);
    const encoded = await state.pyodide.runPythonAsync(`pyvam_archive(${JSON.stringify(paths)})`);
    if (state.archiveTask !== task) return;
    const link = Object.assign(document.createElement("a"), { href: `data:application/zip;base64,${encoded}`, download: "pyvam-genbank-files.zip" });
    link.click();
  } catch (error) {
    if (state.archiveTask === task) el.note.textContent = `GenBank download failed: ${error.message}`;
  } finally {
    if (state.archiveTask === task) { state.archiveTask = null; updateActionButtons(); }
  }
}

function appendRenderLog(message) {
  const output = $("#render-log");
  const lines = `${output.textContent}[${new Date().toLocaleTimeString()}] ${String(message)}\n`.split("\n");
  output.textContent = lines.slice(-500).join("\n");
  output.scrollTop = output.scrollHeight;
}

function setTaskProgress(message) { el.progress.textContent = message; el.progress.hidden = !message; }
function beginTask(message) { state.cancelRequested = false; el.cancel.hidden = Boolean(state.renderTask); setTaskProgress(message); updateActionButtons(); }
function endTask() { el.cancel.hidden = true; setTaskProgress(""); updateActionButtons(); }
function ensureNotCancelled() { if (state.cancelRequested) throw new DOMException("Cancelled by user", "AbortError"); }

function updateActionButtons() {
  preview.updateControls();
  if (!state.ready) {
    document.querySelectorAll(".layout input, .layout select, .layout textarea, .layout button").forEach((node) => { node.disabled = true; });
    return;
  }
  el.render.textContent = state.renderTask ? "Cancel rendering" : "Render view";
  el.render.disabled = !state.renderTask && (!state.files.length || Boolean(state.ncbiController) || Boolean(state.exportTask) || Boolean(state.exampleTask));
  const format = el.exportFormat.value;
  const raster = Boolean(EXPORT_FORMATS[format]?.raster);
  $("#export-dpi-group").hidden = !raster;
  $("#export-dpi").disabled = !raster || Boolean(state.exportTask);
  el.exportFormat.disabled = Boolean(state.exportTask);
  el.exportButton.disabled = !state.image || Boolean(state.exportTask) ||
    (format !== "svg" && (!state.figureAvailable || Boolean(state.renderTask)));
  el.exportButton.textContent = state.exportTask ? `Exporting ${state.exportTask.format.toUpperCase()}…` : `Export ${format.toUpperCase()}`;
  el.addAccessions.disabled = Boolean(state.renderTask) || Boolean(state.ncbiController) || Boolean(state.exampleTask);
  if (el.example) el.example.disabled = el.addAccessions.disabled || Boolean(state.exportTask);
  el.downloadGenbanks.disabled = !state.files.length || Boolean(state.ncbiController) || Boolean(state.archiveTask);
  el.downloadGenbanks.textContent = state.archiveTask ? "Preparing GenBank ZIP…" : "Download all GenBank (.zip)";
  el.selectedFiles.querySelectorAll("[data-rename-id], [data-download-id]").forEach((node) => { node.disabled = Boolean(state.ncbiController) || Boolean(state.archiveTask); });
  el.selectedFiles.querySelectorAll("[data-drag-id], [data-move-id]").forEach((node) => {
    const index = state.inputs.findIndex((item) => item.id === Number(node.dataset.dragId || node.dataset.moveId));
    const destination = index + Number(node.dataset.direction || 0);
    node.disabled = Boolean(state.ncbiController) || Boolean(state.archiveTask) || destination < 0 || destination >= state.inputs.length;
    if (node.dataset.dragId) node.draggable = !node.disabled;
  });
}

function markPendingRender() {
  state.revision += 1;
  if (state.files.length) el.note.textContent = state.renderTask
    ? "Changes pending. After this render finishes, click Render view to apply them."
    : "Changes pending. Click Render view to apply the selected settings and inputs.";
  updateActionButtons();
}

function workerRequest(renderer, type, payload) {
  return new Promise((resolve, reject) => {
    if (renderer.stopped) { reject(new DOMException("Renderer stopped", "AbortError")); return; }
    const id = ++renderer.nextId;
    renderer.pending.set(id, { resolve, reject });
    try { renderer.worker.postMessage({ id, type, payload }); }
    catch (error) { renderer.pending.delete(id); reject(error); }
  });
}

function stopRenderer(renderer, error = new DOMException("Cancelled by user", "AbortError")) {
  if (!renderer || renderer.stopped) return;
  renderer.stopped = true;
  renderer.worker.terminate();
  for (const request of renderer.pending.values()) request.reject(error);
  renderer.pending.clear();
  if (state.renderer === renderer) { state.renderer = null; state.figureAvailable = false; }
}

function getRenderer() {
  if (state.renderer) return state.renderer;
  const renderer = { worker: new Worker(`./render-worker.js?v=${PYVAM_SOURCE_REVISION}`), pending: new Map(), nextId: 0, stopped: false };
  renderer.worker.onmessage = ({ data }) => {
    if (data.type === "log") {
      if (state.renderTask?.renderer === renderer && renderer.pending.has(data.id)) appendRenderLog(data.message);
      return;
    }
    const request = renderer.pending.get(data.id);
    if (!request) return;
    renderer.pending.delete(data.id);
    if (data.ok) request.resolve(data.result);
    else request.reject(new Error(data.error));
  };
  renderer.worker.onerror = (event) => {
    event.preventDefault();
    stopRenderer(renderer, new Error(event.message || "PyVAM renderer worker failed"));
    updateActionButtons();
  };
  renderer.worker.onmessageerror = () => {
    stopRenderer(renderer, new Error("Unable to read the PyVAM renderer response"));
    updateActionButtons();
  };
  renderer.ready = workerRequest(renderer, "init", { runtime, indexURL: PYODIDE_URL, sources: { ...state.sources } });
  state.renderer = renderer;
  return renderer;
}

function cancelRender() {
  const task = state.renderTask;
  if (!task) return;
  appendRenderLog("Rendering cancelled by user.");
  state.renderTask = null;
  stopRenderer(task.renderer);
  endTask();
  el.summary.textContent = "PyVAM rendering cancelled.";
  el.note.textContent = state.image
    ? "Rendering cancelled. The previous SVG is still available; render again to enable the other export formats."
    : "Rendering cancelled. Adjust the settings and click Render view to try again.";
  status(`PyVAM ${PYVAM_VERSION} renderer ready`);
}

function optionalNumber(id) {
  const raw = $(id).value.trim();
  return raw === "" ? null : Number(raw);
}

function webOptions() {
  const x = optionalNumber("#legend-x"), y = optionalNumber("#legend-y");
  const circular = mode() === "circular";
  return {
    abbr: $("#abbr").checked,
    isfilename2species: $("#filename-species").checked,
    force_reoriented: $("#force-reoriented").checked,
    remove_ncr: $("#remove-ncr").checked,
    add_id: $("#add-id").checked,
    show_legend: $("#show-legend").checked,
    legend_size: optionalNumber("#legend-size"),
    legend_position: x === null && y === null
      ? (circular && !state.cpThemeDefaultApplied ? [1, -0.15] : null)
      : [x === null ? (state.cpThemeDefaultApplied ? 0.5 : 1) : x,
         y === null ? (circular ? (state.cpThemeDefaultApplied ? -0.18 : -0.15) : (state.cpThemeDefaultApplied ? -0.12 : 0)) : y],
    gene_label_size: optionalNumber("#gene-label-size") ?? (circular ? 5 : null),
    gene_label_color: $("#gene-label-color").value,
    species_label_size: optionalNumber("#species-label-size"),
    species_label_color: $("#species-label-color").value,
    height: optionalNumber("#order-height"),
    radius: optionalNumber("#circos-radius"),
    gene_label_position: $("#gene-label-position").value,
    show_label_lines: $("#show-label-lines").checked,
    label_gap: optionalNumber("#label-gap"),
    avoid_label_overlap: $("#avoid-label-overlap").checked,
    show_info: $("#show-info").checked,
    info_fontsize: optionalNumber("#info-fontsize") ?? (circular ? 9 : null),
    show_xaxis: $("#show-xaxis").checked,
    xaxisfontsize: optionalNumber("#xaxis-fontsize"),
    hspace: optionalNumber("#linear-hspace"),
    subplot_height_cex: optionalNumber("#subplot-height-cex"),
    direction: Number($("#circos-direction").value),
    tidyname: $("#tidyname").checked,
    show_gc_circos: $("#show-gc-circos").checked,
    GC_radius: optionalNumber("#gc-circos-radius"),
    GC_circos_height: optionalNumber("#gc-circos-height"),
    GC_circos_color: $("#gc-circos-color").value,
    GC_circos_bin: optionalNumber("#gc-circos-bin"),
    GC_circos_step: optionalNumber("#gc-circos-step"),
  };
}

let previousView = null;
function updateViewOptions() {
  const view = mode();
  if (view !== previousView) {
    if (view === "linear" || view === "circular") {
      const circular = view === "circular";
      $("#show-label-lines").checked = circular;
      $("#avoid-label-overlap").checked = circular;
      $("#gene-label-position").value = circular ? "outer" : "strand";
      $("#label-gap").value = "";
    }
    previousView = view;
  }
  $("#label-gap").placeholder = $("#show-label-lines").checked ? (view === "circular" ? "18" : "6") : "2";
  $("#label-gap").disabled = view === "order" || !el.labels.checked;
  $("#avoid-label-overlap").disabled = view === "order" || !el.labels.checked || !$("#show-label-lines").checked;
  $("#gene-label-position option[value='outer']").textContent = view === "linear" ? "All above" : "All outside";
  $("#gene-label-position option[value='inner']").textContent = view === "linear" ? "All below" : "All inside";
  $("#gene-label-position option[value='strand']").textContent = view === "linear" ? "By strand: + above / − below" : "By strand: + outside / − inside";
  $("#gene-label-size").placeholder = view === "circular" ? "5" : "PyVAM default";
  $("#info-fontsize").placeholder = view === "circular" ? "9" : "10";
  $("#legend-y").placeholder = view === "circular" ? "-0.15" : "0";
  document.querySelectorAll(".linear-option").forEach((node) => { node.hidden = view === "circular"; });
  document.querySelectorAll(".linear-map-option").forEach((node) => { node.hidden = view !== "linear"; });
  document.querySelectorAll(".order-option").forEach((node) => { node.hidden = view !== "order"; });
  document.querySelectorAll(".circular-option").forEach((node) => { node.hidden = view !== "circular"; });
  document.querySelectorAll(".gc-option").forEach((node) => { node.hidden = view !== "circular" || !$("#show-gc-circos").checked; });
  document.querySelectorAll(".not-order-option").forEach((node) => { node.hidden = view === "order"; });
  document.querySelectorAll(".linear-axis-option").forEach((node) => { node.hidden = view !== "linear" || !$("#show-xaxis").checked; });
}

async function importFiles(files) {
  if (!state.ready) return;
  for (const [i, file] of files.entries()) {
    // Preserve the original basename for isfilename2species; a unique parent
    // directory prevents collisions between separately selected same-name files.
    const uploadDir = `/home/uploads/${Date.now()}-${i}`;
    const name = file.name.replace(/[\\/]/g, "_") || "genome.gbk";
    state.pyodide.FS.mkdirTree(uploadDir);
    const path = `${uploadDir}/${name}`;
    state.pyodide.FS.writeFile(path, new Uint8Array(await file.arrayBuffer()));
    addInput(path, file.webkitRelativePath || file.name, { status: "ready" });
  }
  renderSelectedFiles();
  await refreshInputs();
}

async function retrieveAccession(item, signal) {
  const clean = item.accession;
  item.status = "downloading"; item.error = ""; renderSelectedFiles();
  status(`Downloading ${clean} from NCBI…`);
  const endpoint = `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${encodeURIComponent(clean)}&rettype=gb&retmode=text`;
  const response = await fetch(endpoint, { signal });
  if (!response.ok) throw new Error(`NCBI returned HTTP ${response.status} for ${clean}`);
  const genbankText = await response.text();
  ensureNotCancelled();
  const name = ncbiFilename(genbankText, clean);
  const directory = `/home/ncbi/${Date.now()}-${item.id}`;
  state.pyodide.FS.mkdirTree(directory);
  item.path = `${directory}/${name}`;
  state.pyodide.FS.writeFile(item.path, genbankText);
  item.label = name; item.originalLabel = name; item.status = "ready";
  syncFiles(); renderSelectedFiles();
}

async function importAccessions(accessions) {
  if (!state.ready) return;
  if (state.ncbiController || state.renderTask) return;
  const unique = [...new Set(accessions.map((value) => value.trim()).filter(Boolean).map((value) => value.toUpperCase()))];
  const newAccessions = unique.filter((accession) => !state.inputs.some((item) => item.accessionKey === accession.replace(/\.\d+$/, "")));
  const skipped = unique.length - newAccessions.length;
  if (skipped) el.summary.textContent = `${skipped} duplicate NCBI accession${skipped === 1 ? " was" : "s were"} skipped.`;
  state.ncbiController = new AbortController();
  beginTask(`Preparing ${newAccessions.length} NCBI accession${newAccessions.length === 1 ? "" : "s"}…`);
  try {
    for (const [index, accession] of newAccessions.entries()) {
      const clean = accession.trim(); if (!clean) continue;
      const item = { id: ++state.nextInputId, path: null, label: `NCBI: ${clean}`, accession: clean, accessionKey: clean.replace(/\.\d+$/, ""), status: "downloading" };
      state.inputs.push(item); renderSelectedFiles();
      setTaskProgress(`Downloading NCBI accession ${index + 1}/${newAccessions.length}: ${clean}`);
      try { await retrieveAccession(item, state.ncbiController.signal); }
      catch (error) {
        if (error.name === "AbortError") { state.inputs = state.inputs.filter((entry) => entry.id !== item.id); syncFiles(); renderSelectedFiles(); throw error; }
        item.status = "error"; item.error = error.message; syncFiles(); renderSelectedFiles();
      }
    }
  } finally { state.ncbiController = null; endTask(); }
  if (state.files.length) await refreshInputs();
}

async function refreshInputs() {
  try {
    state.pyodide.globals.set("web_paths_json", JSON.stringify(state.files));
    const summaries = JSON.parse(await state.pyodide.runPythonAsync("pyvam_describe(web_paths_json)"));
    const hasCp = summaries.some((record) => record.is_cp);
    if (hasCp && !state.cpThemeDefaultApplied) {
      el.theme.value = "OGDRAW_CP";
      colourEditors(el.theme.value);
    }
    if (!hasCp && state.cpThemeDefaultApplied && el.theme.value === "OGDRAW_CP") {
      el.theme.value = "MITOFISH";
      colourEditors(el.theme.value);
    }
    state.cpThemeDefaultApplied = hasCp;
    updateStats(summaries);
    renderSelectedFiles();
    el.summary.textContent = `${state.files.length} GenBank file${state.files.length === 1 ? "" : "s"} ready for PyVAM rendering.`;
    markPendingRender();
  } catch (error) { el.summary.textContent = `PyVAM could not parse the selected input(s): ${error.message}`; console.error(error); }
}

async function render() {
  if (state.renderTask) { cancelRender(); return; }
  if (!state.ready || !state.files.length || state.ncbiController || state.exportTask) return;
  if (!commitFilenames()) return;
  const hexInputs = [...document.querySelectorAll(".hex-colour")];
  if (!hexInputs.every(updateHexInput)) { el.summary.textContent = "Colours must use six-digit hexadecimal form, for example #FFEC00."; return; }
  const view = mode(), count = state.files.length;
  const task = { revision: state.revision, renderer: null };
  state.renderTask = task;
  $("#render-log-panel").hidden = false;
  $("#render-log-panel").open = true;
  $("#render-log").textContent = "";
  appendRenderLog(`Requested ${view} view · ${count} genome(s) · theme ${el.theme.value} · anchor ${el.start.value || "GenBank origin"}`);
  appendRenderLog(state.renderer ? "Using the ready renderer." : "Preparing the drawing runtime…");
  beginTask("Preparing PyVAM renderer…");
  try {
    // Freeze both inputs and settings at the click; later edits belong to the next render.
    const payload = {
      files: state.files.map((path) => ({ path, content: state.pyodide.FS.readFile(path) })),
      globals: {
        web_paths_json: JSON.stringify(state.files), web_view: view, web_theme: el.theme.value,
        web_start: el.start.value, web_labels: el.labels.checked,
        web_custom_colors: JSON.stringify(state.classOverrides), web_options: JSON.stringify(webOptions()),
      },
    };
    task.renderer = getRenderer();
    await task.renderer.ready;
    if (state.renderTask !== task) return;
    setTaskProgress(`Rendering ${count} genome map${count === 1 ? "" : "s"}…`);
    status("PyVAM is rendering…");
    state.figureAvailable = false;
    const result = await workerRequest(task.renderer, "render", payload);
    if (state.renderTask !== task) return;
    for (const warning of result.warnings) appendRenderLog(`Warning: ${warning}`);
    appendRenderLog("Rendering completed. Preview and downloads are ready.");
    state.image = result.image;
    state.renderedView = view;
    state.figureAvailable = true;
    el.plot.classList.remove("empty");
    el.plot.innerHTML = `<div class="plot-stage"><img class="pyvam-figure" draggable="false" alt="PyVAM ${esc(view)} rendering" src="data:image/svg+xml;base64,${state.image}" /></div>`;
    preview.refresh();
    el.title.textContent = view === "order" ? "PyVAM gene-order comparison" : `PyVAM ${view} genome map${count === 1 ? "" : "s"}`;
    el.note.textContent = task.revision === state.revision
      ? `${count} file${count === 1 ? "" : "s"} rendered by PyVAM + Matplotlib in this browser.`
      : "Changes pending. Click Render view to apply the selected settings and inputs.";
    status(`PyVAM ${PYVAM_VERSION} renderer ready`);
  } catch (error) {
    if (state.renderTask !== task) return;
    appendRenderLog(`Rendering failed: ${error.message}`);
    stopRenderer(task.renderer);
    el.summary.textContent = el.note.textContent = `PyVAM rendering failed: ${error.message}`;
    status("PyVAM render failed"); console.error(error);
  } finally {
    if (state.renderTask === task) { state.renderTask = null; endTask(); }
  }
}

el.files.addEventListener("change", (event) => { const files = [...event.target.files]; event.target.value = ""; if (files.length) { el.selectedFiles.textContent = files.map((file) => file.webkitRelativePath || file.name).join("\n"); el.summary.textContent = `${files.length} file(s) selected; importing…`; } importFiles(files); });
el.selectedFiles.addEventListener("input", (event) => { if (event.target.matches("[data-rename-id]")) event.target.setCustomValidity(""); });
el.selectedFiles.addEventListener("change", (event) => { if (event.target.matches("[data-rename-id]")) commitFilename(event.target); });
el.selectedFiles.addEventListener("keydown", (event) => {
  const input = event.target;
  if (!input.matches("[data-rename-id]")) return;
  if (event.key === "Enter") { event.preventDefault(); if (commitFilename(input)) input.blur(); }
  if (event.key === "Escape") {
    const item = state.inputs.find((entry) => entry.id === Number(input.dataset.renameId));
    if (item?.path) input.value = item.path.split("/").pop();
    input.setCustomValidity(""); input.blur();
  }
});
let draggedInputId = null;
function clearDragTarget() { el.selectedFiles.querySelectorAll(".drop-target").forEach((node) => node.classList.remove("drop-target")); }
el.selectedFiles.addEventListener("dragstart", (event) => {
  const handle = event.target.closest("[data-drag-id]");
  if (!handle || handle.disabled || !commitFilenames()) { event.preventDefault(); return; }
  draggedInputId = Number(handle.dataset.dragId);
  event.dataTransfer.setData("text/plain", String(draggedInputId));
  event.dataTransfer.effectAllowed = "move";
});
el.selectedFiles.addEventListener("dragover", (event) => {
  const row = event.target.closest("[data-file-id]");
  if (draggedInputId === null || !row) return;
  event.preventDefault();
  event.dataTransfer.dropEffect = "move";
  clearDragTarget();
  row.classList.toggle("drop-target", true);
});
el.selectedFiles.addEventListener("drop", (event) => {
  const row = event.target.closest("[data-file-id]");
  if (draggedInputId === null || !row) return;
  event.preventDefault();
  const id = draggedInputId;
  draggedInputId = null;
  clearDragTarget();
  moveInput(id, state.inputs.findIndex((item) => item.id === Number(row.dataset.fileId)));
});
el.selectedFiles.addEventListener("dragend", () => { draggedInputId = null; clearDragTarget(); });
el.selectedFiles.addEventListener("click", async (event) => {
  const move = event.target.closest("[data-move-id]");
  if (move) {
    const id = Number(move.dataset.moveId);
    moveInput(id, state.inputs.findIndex((item) => item.id === id) + Number(move.dataset.direction));
    return;
  }
  const download = event.target.closest("[data-download-id]");
  if (download) {
    const item = state.inputs.find((entry) => entry.id === Number(download.dataset.downloadId));
    if (item?.path && item.status === "ready") downloadGenbank(item);
    return;
  }
  const retry = event.target.closest("[data-retry-id]");
  if (retry) {
    const item = state.inputs.find((entry) => entry.id === Number(retry.dataset.retryId));
    if (!item || !state.options || state.ncbiController || state.renderTask) return;
    state.ncbiController = new AbortController(); beginTask(`Retrying NCBI accession ${item.accession}…`);
    try { await retrieveAccession(item, state.ncbiController.signal); await refreshInputs(); }
    catch (error) { if (error.name !== "AbortError") { item.status = "error"; item.error = error.message; renderSelectedFiles(); } }
    finally { state.ncbiController = null; endTask(); status(`PyVAM ${PYVAM_VERSION} renderer ready`); }
    return;
  }
  const button = event.target.closest("[data-input-id]"); if (!button) return;
  state.inputs = state.inputs.filter((item) => item.id !== Number(button.dataset.inputId));
  syncFiles();
  renderSelectedFiles();
  if (state.files.length) await refreshInputs();
  else { clearFigure(); el.summary.textContent = "No genomes loaded."; el.stats.innerHTML = ""; }
});
el.addAccessions.addEventListener("click", async () => {
  const accessions = el.accessions.value.split(/[\s,;]+/).filter(Boolean);
  if (!accessions.length) { el.summary.textContent = "Enter one or more NCBI nucleotide accession IDs first."; return; }
  try { await importAccessions(accessions); el.accessions.value = ""; }
  catch (error) { if (error.name !== "AbortError") { el.summary.textContent = `Could not retrieve NCBI accession(s): ${error.message}`; console.error(error); } status(`PyVAM ${PYVAM_VERSION} renderer ready`); }
});
el.example = $("#load-example");
el.example.addEventListener("click", async () => {
  if (!state.ready || state.ncbiController || state.renderTask || state.exportTask || state.exampleTask) return;
  const task = {};
  state.exampleTask = task;
  // Keep accession IDs visible for reproducibility; importAccessions will skip IDs already loaded.
  el.accessions.value = EXAMPLE_ACCESSIONS.join("\n");
  applyExampleOptions();
  try {
    await importAccessions(EXAMPLE_ACCESSIONS);
    if (state.exampleTask === task && state.files.length) await render();
  } catch (error) {
    if (state.exampleTask !== task) return;
    if (error.name !== "AbortError") {
      el.summary.textContent = el.note.textContent = `Example download failed: ${error.message}`;
      console.error(error);
    } else { el.note.textContent = "Example loading cancelled. Click Load example to try again."; }
    status(`PyVAM ${PYVAM_VERSION} renderer ready`);
  } finally {
    if (state.exampleTask === task) { state.exampleTask = null; updateActionButtons(); }
  }
});
el.render.addEventListener("click", render);
el.cancel.addEventListener("click", () => { if (state.renderTask) { cancelRender(); return; } state.cancelRequested = true; state.ncbiController?.abort(); setTaskProgress("Cancellation requested…"); });
document.querySelectorAll('input[name="view"]').forEach((input) => input.addEventListener("change", () => { updateViewOptions(); markPendingRender(); }));
new Set([el.start, el.labels, $("#force-reoriented"), ...document.querySelectorAll(".option-group input, .option-group select")]).forEach((input) => input.addEventListener("change", () => { updateViewOptions(); markPendingRender(); }));
el.theme.addEventListener("change", () => { colourEditors(el.theme.value); markPendingRender(); });
function updateHexInput(input) {
  const value = input.value.trim();
  if (!/^#[0-9a-fA-F]{6}$/.test(value)) { input.setCustomValidity("Use a six-digit hex colour, for example #FFEC00."); return false; }
  input.setCustomValidity(""); input.value = value.toUpperCase(); input.style.backgroundColor = input.value; input.style.color = hexTextColour(input.value);
  if (input.dataset.classColour) input.closest(".colour-row").style.setProperty("--class-color", input.value);
  return true;
}
el.customColors.addEventListener("input", (event) => { if (event.target.matches("[data-class-colour]") && updateHexInput(event.target)) { state.classOverrides[event.target.dataset.classColour] = event.target.value; markPendingRender(); } });
el.customColors.addEventListener("change", (event) => { if (event.target.matches("[data-class-colour]") && updateHexInput(event.target)) { state.classOverrides[event.target.dataset.classColour] = event.target.value; markPendingRender(); } });
document.querySelectorAll(".hex-colour").forEach((input) => { updateHexInput(input); input.addEventListener("input", () => { if (updateHexInput(input)) markPendingRender(); }); });
function clearFigure() {
  draggedInputId = null;
  state.exampleTask = null;
  state.archiveTask = null;
  cancelRender();
  stopRenderer(state.renderer);
  state.exportTask = null;
  state.image = null;
  state.renderedView = null;
  state.figureAvailable = false;
  el.plot.className = "plot empty";
  el.plot.innerHTML = '<div><span class="empty-icon">◎</span><p>Your PyVAM maps will appear here.</p></div>';
  preview.refresh();
  el.title.textContent = "Waiting for GenBank files";
  el.note.textContent = "Load one or more annotated genomes to begin.";
  updateActionButtons();
}
el.reset.addEventListener("click", () => {
  if (state.cpThemeDefaultApplied && el.theme.value === "OGDRAW_CP") { el.theme.value = "MITOFISH"; colourEditors(el.theme.value); }
  state.cpThemeDefaultApplied = false;
  state.cancelRequested = true;
  state.ncbiController?.abort();
  state.files = []; state.inputs = [];
  clearFigure();
  el.files.value = ""; renderSelectedFiles(); el.accessions.value = "";
  el.summary.textContent = "No genomes loaded."; el.stats.innerHTML = "";
});
async function exportFigure(format) {
  if (!Object.hasOwn(EXPORT_FORMATS, format) || !state.image || state.exportTask) return;
  if (format === "svg") {
    const link = Object.assign(document.createElement("a"), { href: `data:image/svg+xml;base64,${state.image}`, download: `pyvam-${state.renderedView}-map.svg` });
    link.click();
    return;
  }
  if (!state.figureAvailable || state.renderTask) return;
  const task = { renderer: state.renderer, view: state.renderedView, format, dpi: Number($("#export-dpi").value) };
  state.exportTask = task;
  updateActionButtons(); status(`Exporting ${format.toUpperCase()}…`);
  try {
    const encoded = await workerRequest(task.renderer, "export", { format, dpi: task.dpi });
    if (state.exportTask !== task) return;
    const mime = EXPORT_FORMATS[format].mime;
    const link = Object.assign(document.createElement("a"), { href: `data:${mime};base64,${encoded}`, download: `pyvam-${task.view}-map.${format}` }); link.click();
    status(`PyVAM ${PYVAM_VERSION} renderer ready`);
  } catch (error) {
    if (state.exportTask !== task) return;
    el.summary.textContent = el.note.textContent = `PyVAM ${format.toUpperCase()} export failed: ${error.message}`;
    status("PyVAM export failed"); console.error(error);
  } finally { if (state.exportTask === task) { state.exportTask = null; updateActionButtons(); } }
}
el.exportFormat.addEventListener("change", updateActionButtons);
el.exportButton.addEventListener("click", () => exportFigure(el.exportFormat.value));
el.downloadGenbanks.addEventListener("click", downloadGenbanks);
$("#runtime-source").value = runtimeSource;
$("#switch-runtime-source").addEventListener("click", () => {
  const url = new URL(window.location.href);
  url.searchParams.set("runtime-source", $("#runtime-source").value);
  url.searchParams.delete("runtime-fallback");
  window.location.assign(url.href);
});
$("#reload-runtime").addEventListener("click", () => window.location.reload());
$("#clear-runtime-cache").addEventListener("click", async () => {
  const button = $("#clear-runtime-cache");
  button.disabled = true;
  try {
    const prefix = `pyvam-runtime:${new URL("./", window.location.href).href}:`;
    if (typeof caches !== "undefined") {
      const names = await caches.keys();
      await Promise.all(names.filter(name => name.startsWith(prefix)).map(name => caches.delete(name)));
    }
    window.location.reload();
  } catch (error) {
    startupLog(`Unable to clear runtime cache: ${error.message}`);
    button.disabled = false;
  }
});
updateViewOptions();
updateActionButtons();
initialise();
