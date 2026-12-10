import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import vm from 'node:vm';
import { test } from 'node:test';

const source = await readFile(new URL('../docs/sw.js', import.meta.url), 'utf8');
const root = 'https://cdn.jsdelivr.net/pyodide/v0.27.5/full/';
function harness({ status = 200, storageFails = false } = {}) {
  const listeners = {}, entries = new Map(), calls = [];
  const cache = {
    async match(request) { return entries.get(request.url)?.clone(); },
    async put(request, response) { entries.set(request.url, response.clone()); },
  };
  vm.runInNewContext(source, {
    Request,
    self: { registration: { scope: 'https://example.test/PyVAM/' },
      addEventListener(name, callback) { listeners[name] = callback; } },
    caches: { async open() { if (storageFails) throw new Error('Storage unavailable'); return cache; } },
    async fetch(request) { calls.push(request.url); return new Response('runtime bytes', { status }); },
  });
  return { calls, entries, async request(url, options) {
    let response;
    listeners.fetch({ request: new Request(url, options), respondWith(value) { response = value; } });
    return response;
  } };
}

test('runtime files survive repeated requests without another download', async () => {
  const h = harness();
  for (const file of ['pyodide.js', 'pyodide.asm.wasm', 'python_stdlib.zip', 'matplotlib.whl']) {
    assert.equal(await (await h.request(root + file)).text(), 'runtime bytes');
    assert.equal(await (await h.request(root + file)).text(), 'runtime bytes');
  }
  assert.equal(h.calls.length, 4);
  await h.request(root.replace('cdn.', 'fastly.') + 'pyodide.js');
  assert.equal(h.calls.length, 5, 'fallback source has its own cache entry');
});

test('errors are not cached and unavailable storage does not break downloads', async () => {
  const failed = harness({ status: 503 });
  assert.equal((await failed.request(root + 'pyodide.js')).status, 503);
  await failed.request(root + 'pyodide.js');
  assert.equal(failed.calls.length, 2);
  assert.equal(failed.entries.size, 0);
  const restricted = harness({ storageFails: true });
  assert.equal((await restricted.request(root + 'pyodide.js')).status, 200);
});

test('application updates, mutable local runtimes, NCBI and other versions bypass cache', async () => {
  const h = harness();
  for (const url of [
    'https://example.test/PyVAM/app.js',
    'https://example.test/PyVAM/build-info.json',
    'https://example.test/PyVAM/pyvam/drawMT.py',
    'https://example.test/PyVAM/runtime/pyodide.js',
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',
    root.replace('0.27.5', '0.28.0') + 'pyodide.js',
  ]) assert.equal(await h.request(url), undefined);
  assert.equal(await h.request(root + 'pyodide.js', { method: 'POST' }), undefined);
  assert.equal(await h.request(root + 'pyodide.asm.wasm', { headers: { Range: 'bytes=0-20' } }), undefined);
  assert.equal(h.calls.length, 0);
});
