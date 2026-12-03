// Python backend fixture; synchronous work really blocks the Worker thread.
globalThis.loadPyodide = async () => {
  if (typeof window !== 'undefined' && location.search.includes('timeout-runtime')) return new Promise(() => {});
  const files = new Map(), directories = new Set(), globals = new Map();
  return {
    globals,
    FS: {
      mkdirTree(path) { directories.add(path); },
      writeFile(path, content) {
        if (!directories.has(path.slice(0, path.lastIndexOf('/')))) throw new Error('Missing parent directory');
        files.set(path, typeof content === 'string' ? new TextEncoder().encode(content) : new Uint8Array(content));
      },
      readFile(path) {
        if (!files.has(path)) throw new Error(`Missing input: ${path}`);
        return files.get(path);
      },
      rename(from, to) {
        if (!files.has(from)) throw new Error('Missing source file');
        if (files.has(to)) throw new Error('Destination file already exists');
        files.set(to, files.get(from));
        files.delete(from);
      },
    },
    async loadPackage() {
      if (typeof window !== 'undefined' && location.search.includes('fail-init')) throw new Error('Test runtime loading failure');
      if (typeof window !== 'undefined' && location.search.includes('slow-init')) {
        await new Promise(resolve => { window.finishInitialization = resolve; });
      }
    },
    async runPythonAsync(code) {
      if (code.startsWith('pyvam_archive(')) {
        const paths = JSON.parse(JSON.parse(code.slice('pyvam_archive('.length, -1)));
        const result = JSON.stringify(paths.map(path => ({ path, content: [...files.get(path)] })));
        return btoa(String.fromCharCode(...new TextEncoder().encode(result)));
      }
      if (code === 'pyvam_options()') return JSON.stringify({
        themes: ['GGGENES', 'MITOFISH', 'OGDRAW_CP', 'TAN'],
        markers: ['ND1', 'ND2', 'tRNA-Phe'], cp_markers: ['ND1', 'ND2', 'rbcL'], marker_labels: {},
        class_colours: Object.fromEntries(['GGGENES', 'MITOFISH', 'OGDRAW_CP', 'TAN'].map(theme => [theme, { 'Complex I': '#123456' }])),
      });
      if (code.startsWith('pyvam_describe(')) return JSON.stringify(JSON.parse(globals.get('web_paths_json')).map(path => ({
        name: path, length: 16000, features: 37, is_cp: false,
      })));
      if (code.startsWith('pyvam_render(')) {
        if (typeof window !== 'undefined') throw new Error('Rendering must run in a Worker');
        const options = JSON.parse(globals.get('web_options'));
        if (options.gene_label_size === 28) throw new Error('Test rendering failure');
        if (options.gene_label_size === 29) {
          // The UI must be able to stop this CPU-bound operation immediately.
          postMessage({ testBusy: true });
          const deadline = Date.now() + 30000;
          while (Date.now() < deadline) { /* deliberately busy */ }
        }
        if (options.gene_label_size === 27) await new Promise(resolve => setTimeout(resolve, 150));
        return btoa('<svg xmlns="http://www.w3.org/2000/svg"><text>Test genome</text></svg>');
      }
      if (code === 'json.dumps(_web_warnings)') return JSON.stringify(['Test rotation warning']);
      if (code.startsWith('pyvam_export(')) return btoa(code);
      return null;
    },
  };
};
