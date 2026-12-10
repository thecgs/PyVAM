/* Cancellable PyVAM figure renderer. Heavy Matplotlib work stays off the UI thread. */
const PYODIDE_URL = "https://cdn.jsdelivr.net/pyodide/v0.27.5/full/";
let pyodide = null;
let initialized = false;
let activeRequestId = null;
const log = message => postMessage({ id: activeRequestId, type: "log", message: String(message) });
const respond = (id, result) => postMessage({ id, ok: true, result });
const fail = (id, error) => postMessage({ id, ok: false, error: String(error?.message || error) });
async function initialize(runtime, indexURL = PYODIDE_URL, sources) {
  if (initialized) return;
  log("Loading Python runtime…");
  importScripts(indexURL + "pyodide.js");
  pyodide = await loadPyodide({ indexURL, stdout: log, stderr: log });
  log("Loading Matplotlib and Biopython…");
  await pyodide.loadPackage(["matplotlib", "biopython"]);
  pyodide.FS.mkdirTree("/home/pyvam");
  for (const name of ["config.py", "parserGB.py", "drawMT.py"]) {
    // Use the same source snapshot as the page, including after cancellation.
    // Fetch only for older clients that do not send a snapshot yet.
    let source = sources?.[name];
    if (!sources) {
      const response = await fetch("./pyvam/" + name, { cache: "no-store" });
      if (!response.ok) throw new Error("PyVAM source unavailable: " + name);
      source = await response.text();
    }
    if (typeof source !== "string") throw new Error("Incomplete PyVAM source snapshot: " + name);
    pyodide.FS.writeFile("/home/pyvam/" + name, source);
  }
  pyodide.FS.writeFile("/home/pyvam/__init__.py", "from .parserGB import get_features\nfrom .drawMT import draw_circos_MT, draw_linear_MT, draw_linear_MT_nonproportional\n");
  await pyodide.runPythonAsync("import sys; sys.path.insert(0, '/home')");
  await pyodide.runPythonAsync(runtime);
  initialized = true;
  log("Drawing runtime ready.");
}
function ensureParent(path) {
  pyodide.FS.mkdirTree(path.slice(0, path.lastIndexOf("/")));
}
self.onmessage = async ({ data }) => {
  const { id, type, payload } = data;
  activeRequestId = id;
  try {
    if (type === "init") {
      await initialize(payload.runtime, payload.indexURL, payload.sources);
      respond(id, true);
    } else if (type === "render") {
      if (!initialized) throw new Error("Renderer not initialized");
      log(`Loading ${payload.files.length} GenBank input(s) in drawing order…`);
      for (const [index, file] of payload.files.entries()) {
        log(`Input ${index + 1}/${payload.files.length}: ${file.path.split("/").pop()}`);
        ensureParent(file.path);
        pyodide.FS.writeFile(file.path, file.content);
      }
      for (const [key, value] of Object.entries(payload.globals)) pyodide.globals.set(key, value);
      log("Drawing with PyVAM + Matplotlib…");
      const result = await pyodide.runPythonAsync("pyvam_render(web_paths_json, web_view, web_theme, web_start, web_labels, web_custom_colors, web_options)");
      const warnings = JSON.parse(await pyodide.runPythonAsync("json.dumps(_web_warnings)"));
      respond(id, { image: result, warnings });
    } else if (type === "export") {
      if (!initialized) throw new Error("Renderer not initialized");
      const result = await pyodide.runPythonAsync("pyvam_export(" + JSON.stringify(payload.format) + ", " + Number(payload.dpi ?? 300) + ")");
      respond(id, result);
    } else {
      throw new Error("Unsupported worker command: " + type);
    }
  } catch (error) { fail(id, error); }
};
