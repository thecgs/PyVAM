/* Cache immutable Pyodide distributions, not user data or application code. */
const RUNTIME_VERSION = "0.27.5";
const CACHE_PREFIX = `pyvam-runtime:${self.registration.scope}:`;
const CACHE_NAME = `${CACHE_PREFIX}${RUNTIME_VERSION}:v1`;
const CDN_ROOTS = ["cdn.jsdelivr.net", "fastly.jsdelivr.net"].map(
  host => `https://${host}/pyodide/v${RUNTIME_VERSION}/full/`,
);

self.addEventListener("install", event => event.waitUntil(self.skipWaiting()));
self.addEventListener("activate", event => event.waitUntil(self.clients.claim()));

async function runtimeResponse(request) {
  let cache;
  try {
    cache = await caches.open(CACHE_NAME);
    const cached = await cache.match(request);
    if (cached) return cached;
  } catch (_) { /* Storage restrictions must not prevent normal loading. */ }
  // Classic script loads can be no-cors. Request readable CDN responses so
  // failed HTTP responses never become persistent opaque cache entries.
  let response;
  try {
    response = await fetch(new Request(request, { mode: "cors", credentials: "omit" }));
  } catch (error) {
    if (request.mode !== "no-cors") throw error;
    return fetch(request);
  }
  if (cache && response.ok && response.type !== "opaque") {
    try { await cache.put(request, response.clone()); }
    catch (_) { /* Quota exhaustion: still return the successful download. */ }
  }
  return response;
}

self.addEventListener("fetch", event => {
  const request = event.request;
  // Keep sources separate so switching CDN also bypasses a bad cached source.
  // Local runtime paths are mutable and should retain normal HTTP caching.
  if (request.method !== "GET" || !CDN_ROOTS.some(root => request.url.startsWith(root))) return;
  if (request.headers.has("range")) return;
  event.respondWith(runtimeResponse(request));
});
