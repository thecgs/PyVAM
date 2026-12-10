/* Preview transforms never change the source SVG or exports. */
function createPlotPreview(document) {
  const viewport = document.querySelector('#plot');
  const panel = document.querySelector('#preview-panel');
  const controls = Object.fromEntries(['out', 'in', 'fit', 'actual', 'fullscreen'].map(
    name => [name, document.querySelector(`#preview-${name}`)],
  ));
  const label = document.querySelector('#preview-scale');
  const message = document.querySelector('#preview-message');
  let image = null, scale = 1, fitting = false, drag = null, expanded = false;
  let previousOverflow = '';
  const ready = () => Boolean(image?.naturalWidth && image?.naturalHeight);
  const fitScale = () => ready() ? Math.min(1, viewport.clientWidth / image.naturalWidth, viewport.clientHeight / image.naturalHeight) : 1;
  const minimum = () => Math.min(0.05, fitScale());
  const fullscreen = () => document.fullscreenElement === panel || expanded;

  function updateControls() {
    for (const button of Object.values(controls)) button.disabled = !ready();
    controls.fullscreen.disabled = !ready() && !fullscreen();
    controls.out.disabled = !ready() || scale <= minimum() + 1e-6;
    controls.in.disabled = !ready() || scale >= 8;
    controls.fullscreen.textContent = fullscreen() ? 'Exit fullscreen' : 'Fullscreen';
    controls.fullscreen.setAttribute('aria-pressed', String(fullscreen()));
    controls.fit.setAttribute('aria-pressed', String(ready() && fitting));
    controls.actual.setAttribute('aria-pressed', String(ready() && !fitting && scale === 1));
    label.textContent = ready() ? `${Math.round(scale * 1000) / 10}%` : '—';
  }
  function setScale(value, anchor, fit = false) {
    if (!ready()) return;
    const width = viewport.clientWidth, height = viewport.clientHeight;
    if (!width || !height) return;
    const x = anchor?.x ?? width / 2, y = anchor?.y ?? height / 2;
    const pointX = (viewport.scrollLeft + x - Math.max(0, (width - image.naturalWidth * scale) / 2)) / scale;
    const pointY = (viewport.scrollTop + y - Math.max(0, (height - image.naturalHeight * scale) / 2)) / scale;
    scale = Math.max(minimum(), Math.min(8, value));
    fitting = fit;
    const w = image.naturalWidth * scale, h = image.naturalHeight * scale;
    image.style.width = `${w}px`; image.style.height = `${h}px`;
    const stage = viewport.querySelector('.plot-stage');
    stage.style.width = `${Math.max(width, w)}px`;
    stage.style.height = `${Math.max(height, h)}px`;
    viewport.scrollLeft = fit ? 0 : pointX * scale + Math.max(0, (width - w) / 2) - x;
    viewport.scrollTop = fit ? 0 : pointY * scale + Math.max(0, (height - h) / 2) - y;
    updateControls();
  }
  const fit = () => setScale(fitScale(), null, true);
  const zoom = factor => setScale(scale * factor);
  function stopDrag() {
    const previous = drag;
    drag = null;
    if (previous && viewport.hasPointerCapture?.(previous.id)) viewport.releasePointerCapture(previous.id);
    viewport.classList.remove('panning');
  }
  function resize() { if (fitting) fit(); else setScale(scale); }
  function leaveExpanded() {
    expanded = false;
    panel.classList.remove('expanded');
    document.body.style.overflow = previousOverflow;
    resize(); updateControls();
  }
  async function toggleFullscreen() {
    if (!ready() && !fullscreen()) return;
    message.textContent = '';
    try {
      if (expanded) leaveExpanded();
      else if (document.fullscreenElement === panel) await document.exitFullscreen();
      else if (panel.requestFullscreen && document.fullscreenEnabled) await panel.requestFullscreen();
      else {
        expanded = true;
        previousOverflow = document.body.style.overflow;
        document.body.style.overflow = 'hidden';
        panel.classList.toggle('expanded', true);
      }
      resize(); updateControls();
    } catch (_) { message.textContent = 'Fullscreen unavailable. You can still zoom and pan the preview.'; }
  }
  controls.out.addEventListener('click', () => zoom(1 / 1.25));
  controls.in.addEventListener('click', () => zoom(1.25));
  controls.fit.addEventListener('click', fit);
  controls.actual.addEventListener('click', () => setScale(1));
  controls.fullscreen.addEventListener('click', toggleFullscreen);
  document.addEventListener('fullscreenchange', () => { resize(); updateControls(); });
  document.addEventListener('keydown', event => { if (event.key === 'Escape' && expanded) leaveExpanded(); });
  viewport.addEventListener('keydown', event => {
    if (!ready() || event.ctrlKey || event.metaKey || event.altKey) return;
    if (event.key === '+' || event.key === '=') zoom(1.25);
    else if (event.key === '-') zoom(1 / 1.25);
    else if (event.key === '0') setScale(1);
    else if (event.key === 'Home') fit();
    else return;
    event.preventDefault();
  });
  viewport.addEventListener('wheel', event => {
    if (!ready() || !(event.ctrlKey || event.metaKey)) return;
    event.preventDefault();
    const rect = viewport.getBoundingClientRect();
    setScale(scale * Math.exp(-Math.max(-100, Math.min(100, event.deltaY)) * 0.01),
      { x: event.clientX - rect.left, y: event.clientY - rect.top });
  }, { passive: false });
  viewport.addEventListener('pointerdown', event => {
    if (!ready() || event.button !== 0 || !event.isPrimary) return;
    drag = { id: event.pointerId, x: event.clientX, y: event.clientY, left: viewport.scrollLeft, top: viewport.scrollTop };
    viewport.setPointerCapture(event.pointerId);
    viewport.classList.toggle('panning', true);
    viewport.focus({ preventScroll: true });
    event.preventDefault();
  });
  viewport.addEventListener('pointermove', event => {
    if (!drag || drag.id !== event.pointerId) return;
    viewport.scrollLeft = drag.left + drag.x - event.clientX;
    viewport.scrollTop = drag.top + drag.y - event.clientY;
  });
  for (const event of ['pointerup', 'pointercancel', 'lostpointercapture']) viewport.addEventListener(event, stopDrag);
  if (typeof ResizeObserver !== 'undefined') new ResizeObserver(resize).observe(viewport);
  function refresh() {
    stopDrag();
    image = viewport.querySelector('.pyvam-figure');
    scale = 1; fitting = false;
    message.textContent = '';
    viewport.scrollLeft = viewport.scrollTop = 0;
    if (image) {
      const current = image;
      current.addEventListener('load', () => { if (image === current) setScale(1); }, { once: true });
      current.addEventListener('error', () => {
        if (image !== current) return;
        image = null; updateControls();
        message.textContent = 'Unable to display this preview. Try rendering again.';
      }, { once: true });
      if (ready()) setScale(1);
    }
    viewport.classList.toggle('has-image', Boolean(image));
    updateControls();
  }
  updateControls();
  return { refresh, updateControls };
}
