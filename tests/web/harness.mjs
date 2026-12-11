// Offline event harness. Production app/worker code is executed as-is; only DOM,
// network and Python are fixtures. Workers use actual terminable Node threads.
import { readFile } from 'node:fs/promises';
import vm from 'node:vm';
import { Worker } from 'node:worker_threads';
import { setTimeout as delay } from 'node:timers/promises';

const root = new URL('../../', import.meta.url);
const [html, app, workerCode, fixture, preview] = await Promise.all([
  'docs/index.html', 'docs/app.js', 'docs/render-worker.js', 'tests/web/pyodide-fixture.js', 'docs/preview.js',
].map(path => readFile(new URL(path, root), 'utf8')));

class Element {
  constructor(tag, document, attributes = {}) {
    this.tag = tag; this.document = document; this.attributes = attributes;
    this.children = []; this.listeners = {}; this._text = ''; this._value = attributes.value || '';
    this.disabled = 'disabled' in attributes; this.hidden = 'hidden' in attributes;
    this.inert = 'inert' in attributes;
    this._checked = 'checked' in attributes; this.className = attributes.class || '';
    this.dataset = Object.fromEntries(Object.entries(attributes).filter(([name]) => name.startsWith('data-'))
      .map(([name, value]) => [name.slice(5).replace(/-([a-z])/g, (_, char) => char.toUpperCase()), value]));
    this.style = { setProperty() {} };
    this.classList = {
      remove: name => { this.className = this.className.split(' ').filter(value => value !== name).join(' '); },
      toggle: (name, enabled) => { this.classList.remove(name); if (enabled) this.className += ` ${name}`; },
    };
  }
  get options() { return this.children.filter(child => child.tag === 'option'); }
  get value() { return this.tag === 'select' ? (this.options.find(option => option._value === this._value) || this.options.find(option => 'selected' in option.attributes) || this.options[0])?._value || '' : this._value; }
  set value(value) { this._value = this.attributes.type === 'color' ? String(value).toLowerCase() : String(value); }
  get checked() { return this._checked; }
  set checked(value) {
    if (value && this.attributes.type === 'radio') {
      this.document.querySelectorAll(`input[name="${this.attributes.name}"]`).forEach(node => { node._checked = false; });
    }
    this._checked = value;
  }
  get textContent() { return this._text + this.children.map(child => child.textContent).join(''); }
  set textContent(value) { this._text = String(value); this.children = []; }
  get innerHTML() { return this._html || ''; }
  set innerHTML(value) { this._html = value; this.children = []; this._text = ''; parse(value, this); }
  setCustomValidity(message) { this.validationMessage = message; }
  reportValidity() { return !this.validationMessage; }
  blur() {}
  setAttribute(name, value) { this.attributes[name] = String(value); }
  getAttribute(name) { return this.attributes[name] ?? null; }
  append(node) {
    node.parent = this; this.children.push(node);
    if (node.tag === 'script' && node.onload) queueMicrotask(this.document.scriptFailure ? node.onerror : node.onload);
  }
  addEventListener(type, listener) { (this.listeners[type] ||= []).push(listener); }
  dispatchEvent(event) {
    event.target ||= this;
    for (const listener of this.listeners[event.type] || []) {
      const result = listener(event);
      if (result?.catch) result.catch(error => this.document.errors.push(String(error)));
    }
    if (event.bubbles && this.parent) this.parent.dispatchEvent(event);
  }
  click() {
    if (this.disabled) return;
    if (this.tag === 'a') { this.document.downloads.push(this.download); this.document.downloadLinks.push({ name: this.download, href: this.href }); return; }
    if (this.attributes.type === 'radio') this.checked = true;
    if (this.attributes.type === 'checkbox') this.checked = !this.checked;
    this.dispatchEvent({ type: 'click', bubbles: true });
    if (['radio', 'checkbox'].includes(this.attributes.type)) this.dispatchEvent({ type: 'change', bubbles: true });
  }
  matches(selector) {
    const tag = selector.match(/^[a-z]+/)?.[0];
    if (tag && this.tag !== tag) return false;
    if (selector.includes(':checked') && !this.checked) return false;
    for (const [, id] of selector.matchAll(/#([\w-]+)/g)) if (this.attributes.id !== id) return false;
    for (const [, name] of selector.matchAll(/\.([\w-]+)/g)) if (!this.className.split(/\s+/).includes(name)) return false;
    for (const [, name, , value] of selector.matchAll(/\[([\w-]+)(?:=(["'])(.*?)\2)?\]/g)) {
      if (!(name in this.attributes) || (value !== undefined && this.attributes[name] !== value)) return false;
    }
    return true;
  }
  closest(selector) { return this.matches(selector) ? this : this.parent?.closest(selector); }
  querySelectorAll(selector) {
    const nodes = this.children.flatMap(node => [node, ...node.querySelectorAll('*')]);
    return nodes.filter(node => selector.split(',').some(part => {
      const parts = part.trim().split(/\s+/);
      if (!node.matches(parts.pop())) return false;
      let parent = node.parent;
      while (parts.length) {
        const ancestor = parts.pop();
        while (parent && !parent.matches(ancestor)) parent = parent.parent;
        if (!parent) return false;
        parent = parent.parent;
      }
      return true;
    }));
  }
  querySelector(selector) { return this.querySelectorAll(selector)[0] || null; }
}

function parse(markup, parent) {
  const stack = [parent];
  for (const token of markup.match(/<[^>]*>|[^<]+/g) || []) {
    if (token.startsWith('</')) { if (stack.length > 1) stack.pop(); continue; }
    if (token.startsWith('<!')) continue;
    if (!token.startsWith('<')) { stack.at(-1)._text += token; continue; }
    const [, tag, raw] = token.match(/^<([\w-]+)([\s\S]*?)\/?\s*>$/) || [];
    if (!tag) continue;
    const attributes = Object.fromEntries([...raw.matchAll(/([\w-]+)(?:="([^"]*)")?/g)].map(([, name, value]) => [name,
      (value || '').replace(/&(amp|quot|lt|gt|#039);/g, (_, entity) => ({ amp: '&', quot: '"', lt: '<', gt: '>', '#039': "'" })[entity]),
    ]));
    const node = new Element(tag, parent.document, attributes);
    stack.at(-1).append(node);
    if (!['input', 'meta', 'link', 'img', 'br', 'hr'].includes(tag) && !token.endsWith('/>')) stack.push(node);
  }
}

export async function startHarness() {
  let context;
  const stop = () => { for (const worker of context?.testWorkers || []) worker.terminate(); };
  const navigate = async url => {
    stop();
    const document = new Element('document');
    document.document = document; document.errors = []; document.downloads = []; document.downloadLinks = [];
    document.createElement = tag => new Element(tag, document);
    parse(html, document);
    document.head = document.querySelector('head');
    document.scriptFailure = url.includes('script-fail');
    const workers = [];
    const navigations = [], location = new URL(url);
    location.assign = location.replace = destination => navigations.push(destination);
    context = vm.createContext({ document, console: { ...console, error: error => document.errors.push(String(error)) }, setTimeout: (fn, ms) => setTimeout(fn, url.includes('timeout-runtime') && ms >= 45000 ? 10 : ms), clearTimeout, queueMicrotask, Uint8Array, DOMException, AbortController, Blob, URL, TextEncoder, btoa,
      location, testNavigations: navigations, testWorkers: workers, testErrors: document.errors, testDownloads: document.downloads, testDownloadLinks: document.downloadLinks,
      Event: class { constructor(type, options = {}) { this.type = type; Object.assign(this, options); } preventDefault() {} },
      fetch: async (url, options = {}) => {
        if (options.signal?.aborted) throw new DOMException('Cancelled', 'AbortError');
        return { ok: true, json: async () => ({ version: 'test', commit: 'abcdefg' }), text: async () => String(url).includes('/pyvam/') ? '# page source snapshot: ' + url : '  ORGANISM  Test species\n' };
      },
      Worker: class {
        constructor() {
          this.requests = []; workers.push(this);
          this.thread = new Worker(`
            const { parentPort, workerData } = require('node:worker_threads');
            const vm = require('node:vm');
            globalThis.self = globalThis;
            globalThis.postMessage = message => parentPort.postMessage(message);
            globalThis.importScripts = () => vm.runInThisContext(workerData.fixture);
            globalThis.fetch = async () => { throw new Error('Worker must reuse page sources, not download its own copy'); };
            vm.runInThisContext(workerData.workerCode);
            parentPort.on('message', data => self.onmessage({ data }));
          `, { eval: true, workerData: { fixture, workerCode } });
          this.thread.on('message', data => { if (data.testBusy) this.busy = true; this.onmessage?.({ data }); });
          this.thread.on('error', error => this.onerror?.({ message: error.message, preventDefault() {} }));
        }
        postMessage(message) { this.requests.push(structuredClone(message)); this.thread.postMessage(message); }
        terminate() { this.stopped = true; this.thread.terminate(); }
      },
    });
    vm.runInContext('globalThis.window = globalThis;', context);
    vm.runInContext(fixture, context);
    vm.runInContext(preview, context);
    vm.runInContext(`${app}\nwindow.appLoaded = true;`, context);
  };
  const evaluate = async expression => {
    const value = await vm.runInContext(expression, context);
    return value === undefined ? undefined : structuredClone(value);
  };
  const until = async expression => {
    const deadline = Date.now() + 5000;
    while (Date.now() < deadline) { if (await evaluate(expression)) return; await delay(10); }
    throw new Error(`Timed out: ${expression}; ${context.document.errors.join('; ')}`);
  };
  return { evaluate, until, close: stop, send: (_, { url }) => navigate(url) };
}
