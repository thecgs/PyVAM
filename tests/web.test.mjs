import assert from 'node:assert/strict';
import { test } from 'node:test';
import { startHarness } from './web/harness.mjs';

test('manual rendering, cancellation, exports and example defaults', { timeout: 30000 }, async t => {
  const origin = 'https://pyvam.test';
  const harness = await startHarness();
  t.after(() => harness.close());
  const { evaluate, until } = harness;
  const click = selector => evaluate(`document.querySelector(${JSON.stringify(selector)}).click()`);
  const change = (selector, value, event = 'change') => evaluate(`(() => {
    const node = document.querySelector(${JSON.stringify(selector)});
    node.value = ${JSON.stringify(value)};
    node.dispatchEvent(new Event(${JSON.stringify(event)}, { bubbles: true }));
  })()`);
  const idle = () => until(`document.querySelector('#render-button').textContent === 'Render view' && !document.querySelector('#render-button').disabled`);
  const exampleReady = () => until(`document.querySelectorAll('.selected-file').length === 18 && document.querySelector('#render-button').textContent === 'Render view' && !document.querySelector('#render-button').disabled`);
  const exampleDefaults = async () => assert.deepEqual(await evaluate(`[
    document.querySelector('input[name="view"]:checked').value,
    document.querySelector('#theme').value, document.querySelector('#start-feature').value,
    document.querySelector('#force-reoriented').checked, document.querySelector('#add-id').checked,
  ]`), ['order', 'GGGENES', 'ND2', true, true]);

  await harness.send('navigate', { url: origin });
  await until(`window.appLoaded && !document.querySelector('#theme').disabled`);
  await click('#load-example');
  await exampleReady();
  await exampleDefaults();
  assert.equal(await evaluate('testWorkers.length'), 1, 'the example must render automatically');
  assert.equal(await evaluate(`document.querySelector('#runtime-source').value`), 'jsdelivr');
  assert.equal(await evaluate(`testWorkers[0].requests[0].payload.indexURL`), 'https://cdn.jsdelivr.net/pyodide/v0.27.5/full/');
  assert.equal(await evaluate(`document.querySelector('#render-log-panel').hidden`), false);
  assert.match(await evaluate(`document.querySelector('#render-log').textContent`), /Input 18\/18:/);
  assert.match(await evaluate(`document.querySelector('#render-log').textContent`), /Rendering completed/);
  assert.equal(await evaluate(`document.querySelector('#download-jpg-button').disabled`), false);
  assert.equal(await evaluate(`document.querySelector('#export-dpi').value`), '300');
  assert.deepEqual(await evaluate(`Array.from(document.querySelectorAll('.primary-actions button')).slice(1, 5).map(node => node.textContent)`),
    ['Download PDF', 'Download SVG', 'Download PNG', 'Download JPG']);
  let payload = await evaluate(`testWorkers[0].requests.find(request => request.type === 'render').payload`);
  assert.equal(payload.globals.web_theme, 'GGGENES');
  assert.equal(payload.globals.web_start, 'ND2');
  assert.equal(JSON.parse(payload.globals.web_options).force_reoriented, true);
  assert.equal(JSON.parse(payload.globals.web_options).add_id, true);

  await change('#gene-label-size', '8');
  await change('#species-label-size', '12');
  await click('#show-labels');
  await change('#theme', 'TAN');
  await change('#start-feature', 'ND1');
  await change('[data-class-colour]', '#aabbcc', 'input');
  await change('#gene-label-color', '#112233', 'input');
  await click('input[name="view"][value="linear"]');
  assert.equal(await evaluate(`testWorkers[0].requests.filter(request => request.type === 'render').length`), 1, 'settings must not render');
  await click('#render-button');
  await idle();
  payload = await evaluate(`testWorkers[0].requests.filter(request => request.type === 'render').at(-1).payload`);
  assert.equal(payload.files.length, 18);
  assert.equal(payload.globals.web_view, 'linear');
  assert.equal(payload.globals.web_theme, 'TAN');
  assert.equal(payload.globals.web_start, 'ND1');
  assert.equal(payload.globals.web_labels, false);
  assert.deepEqual(JSON.parse(payload.globals.web_custom_colors), { 'Complex I': '#aabbcc' });
  assert.equal(JSON.parse(payload.globals.web_options).gene_label_size, 8);
  assert.equal(JSON.parse(payload.globals.web_options).species_label_size, 12);
  assert.match(await evaluate(`document.querySelector('#render-log').textContent`), /Warning: Test rotation warning/);

  // Exports belong to the displayed figure even if the view selection has changed.
  await click('input[name="view"][value="order"]');
  await change('#export-dpi', '600');
  await click('#download-button');
  await click('#download-png-button');
  await idle();
  await click('#download-pdf-button');
  await idle();
  await click('#download-jpg-button');
  await idle();
  assert.deepEqual(await evaluate('testDownloads'), ['pyvam-linear-map.svg', 'pyvam-linear-map.png', 'pyvam-linear-map.pdf', 'pyvam-linear-map.jpg']);
  assert.equal(await evaluate(`testWorkers[0].requests.filter(request => request.type === 'render').length`), 2);
  const links = await evaluate('testDownloadLinks');
  assert.match(links[3].href, /^data:image\/jpeg;base64,/);
  assert.equal(Buffer.from(links[1].href.split(',')[1], 'base64').toString(), 'pyvam_export("png", 600)');
  assert.equal(Buffer.from(links[3].href.split(',')[1], 'base64').toString(), 'pyvam_export("jpg", 600)');

  // Later edits cannot leak into a render in flight; the warmed Worker is reused.
  await change('#gene-label-size', '27');
  await click('#render-button');
  await change('#species-label-size', '16');
  await idle();
  payload = await evaluate(`testWorkers[0].requests.filter(request => request.type === 'render').at(-1).payload`);
  assert.equal(JSON.parse(payload.globals.web_options).species_label_size, 12);
  assert.match(await evaluate(`document.querySelector('#plot-note').textContent`), /Changes pending/);
  assert.equal(await evaluate('testWorkers.length'), 1);

  // Terminate a CPU-bound Worker, then immediately start again. Old cleanup must
  // neither replace the previous SVG nor reset the new render's button/progress.
  await change('#gene-label-size', '29');
  await click('#render-button');
  await until('testWorkers[0].busy');
  assert.equal(await evaluate(`document.querySelector('#render-button').textContent`), 'Cancel rendering');
  assert.equal(await evaluate(`document.querySelector('#render-button').disabled`), false);
  await click('#render-button');
  assert.equal(await evaluate('testWorkers[0].stopped'), true);
  assert.match(await evaluate(`document.querySelector('#render-log').textContent`), /Rendering cancelled by user/);
  assert.equal(await evaluate(`document.querySelector('#download-button').disabled`), false);
  assert.equal(await evaluate(`document.querySelector('#download-png-button').disabled`), true);
  await change('#gene-label-size', '8');
  await click('#render-button');
  await idle();
  assert.equal(await evaluate('testWorkers.length'), 2);
  assert.equal(await evaluate(`document.querySelector('#download-png-button').disabled`), false);

  await change('#gene-label-size', '28');
  await click('#render-button');
  await idle();
  assert.match(await evaluate(`document.querySelector('#plot-note').textContent`), /Test rendering failure/);
  assert.match(await evaluate(`document.querySelector('#render-log').textContent`), /Rendering failed: Test rendering failure/);
  assert.deepEqual(await evaluate('testErrors.splice(0)'), ['Error: Test rendering failure']);
  await change('#gene-label-size', '8');
  await click('#render-button');
  await idle();

  // Clearing inputs terminates in-flight work and leaves no late image behind.
  await change('#gene-label-size', '29');
  await click('#render-button');
  await until('testWorkers.at(-1).busy');
  await click('#reset-button');
  assert.equal(await evaluate('testWorkers.at(-1).stopped'), true);
  assert.equal(await evaluate(`document.querySelector('#plot img') === null`), true);
  assert.equal(await evaluate(`document.querySelector('#render-button').disabled`), true);
  assert.deepEqual(await evaluate('testErrors'), []);

  // Startup locks every control until package/options initialization finishes.
  await harness.send('navigate', { url: `${origin}/?slow-init` });
  await until('window.appLoaded && Boolean(window.finishInitialization)');
  assert.equal(await evaluate(`document.querySelector('#startup-loading').hidden`), false);
  assert.equal(await evaluate(`document.querySelector('#app-layout').inert`), true);
  assert.equal(await evaluate(`document.querySelector('#app-layout').getAttribute('aria-busy')`), 'true');
  assert.equal(await evaluate(`Array.from(document.querySelectorAll('.layout input, .layout select, .layout textarea, .layout button')).every(node => node.disabled)`), true);
  await click('#load-example');
  await click('input[name="view"][value="order"]');
  assert.equal(await evaluate(`document.querySelector('input[name="view"]:checked').value`), 'circular');
  await evaluate('finishInitialization()');
  await until(`!document.querySelector('#theme').disabled`);
  assert.equal(await evaluate(`document.querySelector('#startup-loading').hidden`), true);
  assert.equal(await evaluate(`document.querySelector('#app-layout').inert`), false);
  assert.equal(await evaluate(`document.querySelector('#app-layout').getAttribute('aria-busy')`), 'false');
  assert.equal(await evaluate(`document.querySelector('#export-dpi').disabled`), false);
  assert.equal(await evaluate(`document.querySelector('#download-jpg-button').disabled`), true);
  assert.equal(await evaluate(`document.querySelectorAll('.selected-file').length`), 0);
  assert.equal(await evaluate(`document.querySelector('#theme').value`), 'MITOFISH');

  // Normal accession loading still waits for the explicit Render view click.
  await change('#accession-input', 'TEST');
  await click('#add-accessions');
  await idle();
  assert.equal(await evaluate('testWorkers.length'), 0);
  // Cancel during Worker startup before its initialization reply.
  await evaluate(`document.querySelector('#render-button').click(); document.querySelector('#render-button').click(); document.querySelector('#render-button').click();`);
  assert.equal(await evaluate('testWorkers[0].stopped'), true);
  await idle();
  assert.equal(await evaluate('testWorkers.length'), 2);
  assert.equal(await evaluate(`document.querySelector('#download-pdf-button').disabled`), false);
  assert.deepEqual(await evaluate('testErrors'), []);

  // Renaming updates the Pyodide filename used for species labels. Reordering
  // changes both the render input order and the all-files download order.
  await click('#reset-button');
  await change('#accession-input', 'ONE TWO');
  await click('#add-accessions');
  await idle();
  assert.equal(await evaluate(`document.querySelectorAll('[data-file-id]').length`), 2);
  const firstId = await evaluate(`Number(document.querySelector('[data-file-id]').dataset.fileId)`);
  await change(`[data-rename-id="${firstId}"]`, 'Genus species');
  await evaluate(`document.querySelector('[data-rename-id="${firstId}"]').dispatchEvent(new Event('change', { bubbles: true }))`);
  assert.equal(await evaluate(`document.querySelector('[data-rename-id="${firstId}"]').value`), 'Genus species.gb');
  await click('#filename-species');
  await click('#download-genbanks');
  assert.equal(await evaluate(`testDownloads.at(-1)`), 'pyvam-genbank-files.zip');
  await click('#render-button');
  await idle();
  payload = await evaluate(`testWorkers.at(-1).requests.filter(request => request.type === 'render').at(-1).payload`);
  assert.equal(JSON.parse(payload.globals.web_options).isfilename2species, true);
  assert.match(payload.globals.web_paths_json, /Genus species\.gb/);
  assert.match(payload.globals.web_paths_json, /_TWO\.gb/);

  const rows = await evaluate(`Array.from(document.querySelectorAll('[data-file-id]')).map(row => row.dataset.fileId)`);
  await click(`[data-move-id="${rows[1]}"][data-direction="-1"]`);
  await idle();
  assert.deepEqual(await evaluate(`Array.from(document.querySelectorAll('[data-file-id]')).map(row => row.dataset.fileId)`), [rows[1], rows[0]]);
  await click('#render-button');
  await idle();
  payload = await evaluate(`testWorkers.at(-1).requests.filter(request => request.type === 'render').at(-1).payload`);
  assert.ok(payload.globals.web_paths_json.indexOf('_TWO.gb') < payload.globals.web_paths_json.indexOf('Genus species.gb'));
  assert.deepEqual(await evaluate('testErrors'), []);

  // The example can be cancelled after automatically entering CPU-bound rendering.
  await click('#reset-button');
  await change('#gene-label-size', '29');
  await click('#load-example');
  await until('testWorkers.at(-1).busy');
  await click('#render-button');
  await idle();
  assert.equal(await evaluate('testWorkers.at(-1).stopped'), true);
  assert.equal(await evaluate(`document.querySelector('#plot img') === null`), true);
  assert.equal(await evaluate(`document.querySelector('#load-example').disabled`), false);

  // A runtime error replaces the spinner with a usable retry action; form
  // controls must stay locked instead of silently enabling a broken renderer.
  await harness.send('navigate', { url: `${origin}/?fail-init&runtime-source=fastly` });
  await until(`!document.querySelector('#reload-runtime').hidden`);
  assert.equal(await evaluate(`document.querySelector('#startup-loading').hidden`), false);
  assert.equal(await evaluate(`document.querySelector('#loading-spinner').hidden`), true);
  assert.equal(await evaluate(`document.querySelector('#reload-runtime').disabled`), false);
  assert.equal(await evaluate(`Array.from(document.querySelectorAll('.layout input, .layout select, .layout textarea, .layout button')).every(node => node.disabled)`), true);
  assert.match(await evaluate(`document.querySelector('#loading-detail').textContent`), /Test runtime loading failure/);
  assert.deepEqual(await evaluate('testErrors'), ['Error: Test runtime loading failure']);
});

for (const [scenario, expected] of [
  ['script-fail', /Unable to download .*pyodide\.js/],
  ['timeout-runtime', /Initializing Python.*Timed out after 120s/],
]) {
  test(`runtime startup reports ${scenario} instead of waiting indefinitely`, async t => {
    const harness = await startHarness();
    t.after(() => harness.close());
    await harness.send('navigate', { url: `https://pyvam.test/?${scenario}&runtime-source=fastly` });
    await harness.until(`!document.querySelector('#reload-runtime').hidden`);
    assert.match(await harness.evaluate(`document.querySelector('#loading-detail').textContent`), expected);
    assert.match(await harness.evaluate(`document.querySelector('#startup-log').textContent`), /Startup failed:/);
    assert.equal(await harness.evaluate(`document.querySelector('#loading-spinner').hidden`), true);
    assert.equal(await harness.evaluate(`document.querySelector('#load-example').disabled`), true);
    assert.equal(await harness.evaluate('testWorkers.length'), 0);
  });
}

for (const scenario of ['script-fail', 'timeout-runtime', 'fail-init']) {
  test(`jsDelivr ${scenario} switches to Fastly once, keeping controls locked`, async t => {
    const harness = await startHarness();
    t.after(() => harness.close());
    await harness.send('navigate', { url: `https://pyvam.test/subdir/?${scenario}&keep=1#plot` });
    await harness.until('testNavigations.length === 1');
    const destination = new URL((await harness.evaluate('testNavigations'))[0]);
    assert.equal(destination.searchParams.get('runtime-source'), 'fastly');
    assert.equal(destination.searchParams.get('keep'), '1');
    assert.equal(destination.pathname, '/subdir/');
    assert.equal(destination.hash, '#plot');
    assert.match(await harness.evaluate(`document.querySelector('#startup-log').textContent`), /Switching to Fastly/);
    assert.equal(await harness.evaluate(`document.querySelector('#load-example').disabled`), true);
    await harness.send('navigate', { url: destination.href });
    await harness.until(`!document.querySelector('#reload-runtime').hidden`);
    assert.deepEqual(await harness.evaluate('testNavigations'), []);
    assert.match(await harness.evaluate(`document.querySelector('#startup-log').textContent`), /Automatically switched from jsDelivr/);
  });
}

test('local runtime failure never falls back to an external CDN', async t => {
  const harness = await startHarness();
  t.after(() => harness.close());
  await harness.send('navigate', { url: 'https://pyvam.test/?runtime-source=local&script-fail' });
  await harness.until(`!document.querySelector('#reload-runtime').hidden`);
  assert.deepEqual(await harness.evaluate('testNavigations'), []);
});

for (const [source, expected] of [
  ['fastly', 'https://fastly.jsdelivr.net/pyodide/v0.27.5/full/'],
  ['local', 'https://pyvam.test/subdir/runtime/'],
]) test(`${source} runtime source is shared by startup and the render worker`, async t => {
  const harness = await startHarness();
  t.after(() => harness.close());
  await harness.send('navigate', { url: `https://pyvam.test/subdir/?runtime-source=${source}` });
  await harness.until(`!document.querySelector('#theme').disabled`);
  assert.equal(await harness.evaluate(`document.querySelector('#runtime-source').value`), source);
  await harness.evaluate(`document.querySelector('#load-example').click()`);
  await harness.until(`!document.querySelector('#download-pdf-button').disabled`);
  assert.equal(await harness.evaluate(`testWorkers[0].requests[0].payload.indexURL`), expected);
});
