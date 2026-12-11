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
  assert.match(await evaluate(`testWorkers[0].requests[0].payload.sources['drawMT.py']`), /page source snapshot: .*drawMT\.py\?v=/);
  assert.equal(await evaluate(`document.querySelector('#render-log-panel').hidden`), false);
  assert.match(await evaluate(`document.querySelector('#render-log').textContent`), /Input 18\/18:/);
  assert.match(await evaluate(`document.querySelector('#render-log').textContent`), /Rendering completed/);
  assert.equal(await evaluate(`document.querySelector('#export-button').disabled`), false);
  assert.equal(await evaluate(`document.querySelector('#export-dpi').value`), '300');
  assert.equal(await evaluate(`document.querySelector('#export-format').value`), 'svg');
  assert.equal(await evaluate(`document.querySelector('#export-dpi-group').hidden`), true);
  assert.equal(await evaluate(`document.querySelector('#export-button').textContent`), 'Export SVG');
  let payload = await evaluate(`testWorkers[0].requests.find(request => request.type === 'render').payload`);
  assert.equal(payload.globals.web_theme, 'GGGENES');
  assert.equal(payload.globals.web_start, 'ND2');
  assert.equal(JSON.parse(payload.globals.web_options).force_reoriented, true);
  assert.equal(JSON.parse(payload.globals.web_options).add_id, true);

  await change('#gene-label-size', '8');
  assert.equal(await evaluate(`document.querySelector('#render-button').textContent`), 'Render view');
  await change('#species-label-size', '12');
  await click('#show-labels');
  await change('#theme', 'TAN');
  await change('#start-feature', 'ND1');
  await change('[data-class-colour]', '#aabbcc', 'input');
  await change('#gene-label-color', '#112233', 'input');
  await click('input[name="view"][value="linear"]');
  await click('#show-xaxis');
  assert.equal(await evaluate(`testWorkers[0].requests.filter(request => request.type === 'render').length`), 1, 'settings must not render');
  await click('#render-button');
  await idle();
  payload = await evaluate(`testWorkers[0].requests.filter(request => request.type === 'render').at(-1).payload`);
  assert.equal(await evaluate(`document.querySelector('#render-button').textContent`), 'Render view', 'successful render applies pending changes');
  assert.equal(payload.files.length, 18);
  assert.equal(payload.globals.web_view, 'linear');
  assert.equal(JSON.parse(payload.globals.web_options).show_xaxis, false);
  assert.equal(payload.globals.web_theme, 'TAN');
  assert.equal(payload.globals.web_start, 'ND1');
  assert.equal(payload.globals.web_labels, false);
  assert.deepEqual(JSON.parse(payload.globals.web_custom_colors), { 'Complex I': '#aabbcc' });
  assert.equal(JSON.parse(payload.globals.web_options).gene_label_size, 8);
  assert.equal(JSON.parse(payload.globals.web_options).species_label_size, 12);
  assert.match(await evaluate(`document.querySelector('#render-log').textContent`), /Warning: Test rotation warning/);

  // Exports belong to the displayed figure even if the view selection has changed.
  await click('input[name="view"][value="order"]');
  for (const format of ['svg', 'png', 'pdf', 'jpg', 'tiff', 'eps']) {
    await change('#export-format', format);
    assert.equal(await evaluate(`document.querySelector('#export-dpi-group').hidden`), !['png', 'jpg', 'tiff'].includes(format));
    await change('#export-dpi', '600');
    await click('#export-button');
    await idle();
  }
  assert.deepEqual(await evaluate('testDownloads'), ['svg', 'png', 'pdf', 'jpg', 'tiff', 'eps'].map(format => `pyvam-linear-map.${format}`));
  assert.equal(await evaluate(`testWorkers[0].requests.filter(request => request.type === 'render').length`), 2);
  const links = await evaluate('testDownloadLinks');
  assert.match(links[3].href, /^data:image\/jpeg;base64,/);
  assert.match(links[4].href, /^data:image\/tiff;base64,/);
  assert.match(links[5].href, /^data:application\/postscript;base64,/);
  for (const [index, format] of [[1, 'png'], [3, 'jpg'], [4, 'tiff']]) {
    assert.equal(Buffer.from(links[index].href.split(',')[1], 'base64').toString(), `pyvam_export("${format}", 600)`);
  }

  // Later edits cannot leak into a render in flight; the warmed Worker is reused.
  await change('#gene-label-size', '27');
  await click('#render-button');
  await change('#species-label-size', '16');
  await idle();
  payload = await evaluate(`testWorkers[0].requests.filter(request => request.type === 'render').at(-1).payload`);
  assert.equal(JSON.parse(payload.globals.web_options).species_label_size, 12);
  assert.match(await evaluate(`document.querySelector('#plot-note').textContent`), /Changes pending/);
  assert.equal(await evaluate(`document.querySelector('#render-button').textContent`), 'Render view', 'pending edits must not rename the render button');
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
  await change('#export-format', 'svg');
  assert.equal(await evaluate(`document.querySelector('#export-button').disabled`), false);
  await change('#export-format', 'png');
  assert.equal(await evaluate(`document.querySelector('#export-button').disabled`), true);
  await change('#gene-label-size', '8');
  await click('#render-button');
  await idle();
  assert.equal(await evaluate('testWorkers.length'), 2);
  assert.equal(await evaluate(`document.querySelector('#export-button').disabled`), false);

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
  assert.equal(await evaluate(`document.querySelector('#render-button').textContent`), 'Render view');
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
  assert.equal(await evaluate(`document.querySelector('#export-dpi').disabled`), true);
  assert.equal(await evaluate(`document.querySelector('#export-button').disabled`), true);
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
  assert.equal(await evaluate(`document.querySelector('#export-button').disabled`), false);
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
  await harness.until(`!document.querySelector('#export-button').disabled`);
  assert.equal(await harness.evaluate(`testWorkers[0].requests[0].payload.indexURL`), expected);
});

test('circular rotation exposes the force control and marks changes pending', async t => {
  const harness = await startHarness();
  t.after(() => harness.close());
  await harness.send('navigate', { url: 'https://pyvam.test' });
  await harness.until(`!document.querySelector('#theme').disabled`);
  await harness.evaluate(`document.querySelector('#load-example').click()`);
  await harness.until(`!document.querySelector('#export-button').disabled`);
  await harness.evaluate(`document.querySelector('input[name="view"][value="circular"]').click()`);
  assert.equal(await harness.evaluate(`document.querySelector('#force-reoriented').closest('label').hidden`), false);
  await harness.evaluate(`document.querySelector('#force-reoriented').click(); document.querySelector('#render-button').click()`);
  await harness.until(`testWorkers[0].requests.filter(r => r.type === 'render').length === 2 && document.querySelector('#render-button').textContent === 'Render view'`);
  await harness.evaluate(`document.querySelector('#force-reoriented').click()`);
  assert.match(await harness.evaluate(`document.querySelector('#plot-note').textContent`), /Changes pending/);
  await harness.evaluate(`document.querySelector('#render-button').click()`);
  await harness.until(`testWorkers[0].requests.filter(r => r.type === 'render').length === 3 && document.querySelector('#render-button').textContent === 'Render view'`);
  const globals = await harness.evaluate(`testWorkers[0].requests.filter(r => r.type === 'render').at(-1).payload.globals`);
  assert.equal(globals.web_view, 'circular');
  assert.equal(await harness.evaluate(`document.querySelector('#gene-label-position').closest('details').getAttribute('id')`), 'label-options');
  assert.equal(await harness.evaluate(`document.querySelector('#show-label-lines').closest('details').getAttribute('id')`), 'label-options');
  assert.equal(await harness.evaluate(`document.querySelector('#avoid-label-overlap').closest('details').getAttribute('id')`), 'label-options');
  assert.equal(await harness.evaluate(`document.querySelector('.map-label-controls').hidden`), false);
  assert.equal(JSON.parse(globals.web_options).gene_label_position, 'outer');
  assert.equal(JSON.parse(globals.web_options).show_label_lines, true);
  assert.equal(JSON.parse(globals.web_options).avoid_label_overlap, true);
  assert.equal(await harness.evaluate(`document.querySelector('#label-gap').closest('details').getAttribute('id')`), 'label-options');
  assert.equal(await harness.evaluate(`document.querySelector('#label-gap').placeholder`), '18');
  assert.equal(JSON.parse(globals.web_options).label_gap, null);
  await harness.evaluate(`(() => { const input = document.querySelector('#label-gap'); input.value = '24'; input.dispatchEvent(new Event('change', { bubbles: true })); })()`);
  assert.equal(globals.web_start, 'ND2');
  assert.equal(JSON.parse(globals.web_options).force_reoriented, true);
  let renders = 3;
  for (const position of ['outer', 'inner', 'strand']) {
    for (const lines of [true, false]) {
      await harness.evaluate(`(() => {
        const position = document.querySelector('#gene-label-position');
        position.value = '${position}'; position.dispatchEvent(new Event('change', { bubbles: true }));
        const lines = document.querySelector('#show-label-lines');
        if (lines.checked !== ${lines}) lines.click();
      })()`);
      assert.match(await harness.evaluate(`document.querySelector('#plot-note').textContent`), /Changes pending/);
      await harness.evaluate(`document.querySelector('#render-button').click()`);
      renders += 1;
      await harness.until(`testWorkers[0].requests.filter(r => r.type === 'render').length === ${renders} && document.querySelector('#render-button').textContent === 'Render view'`);
      const options = await harness.evaluate(`JSON.parse(testWorkers[0].requests.filter(r => r.type === 'render').at(-1).payload.globals.web_options)`);
      assert.equal(options.gene_label_position, position);
      assert.equal(options.show_label_lines, lines);
      assert.equal(options.label_gap, 24);
      assert.equal(await harness.evaluate(`document.querySelector('#label-gap').disabled`), false);
      assert.equal(await harness.evaluate(`document.querySelector('#label-gap').placeholder`), lines ? '18' : '2');
      assert.equal(options.avoid_label_overlap, true);
      assert.equal(await harness.evaluate(`document.querySelector('#avoid-label-overlap').disabled`), !lines);
    }
  }
  await harness.evaluate(`document.querySelector('#show-label-lines').click(); document.querySelector('#avoid-label-overlap').click(); document.querySelector('#render-button').click()`);
  renders += 1;
  await harness.until(`testWorkers[0].requests.filter(r => r.type === 'render').length === ${renders} && document.querySelector('#render-button').textContent === 'Render view'`);
  assert.equal(await harness.evaluate(`JSON.parse(testWorkers[0].requests.filter(r => r.type === 'render').at(-1).payload.globals.web_options).avoid_label_overlap`), false);
  await harness.evaluate(`document.querySelector('#show-labels').click()`);
  assert.equal(await harness.evaluate(`document.querySelector('#avoid-label-overlap').disabled`), true);
  await harness.evaluate(`document.querySelector('input[name="view"][value="linear"]').click(); document.querySelector('#show-labels').click()`);
  assert.equal(await harness.evaluate(`document.querySelector('#gene-label-position').value`), 'strand');
  assert.equal(await harness.evaluate(`document.querySelector('#label-gap').value`), '');
  assert.equal(await harness.evaluate(`document.querySelector('#label-gap').placeholder`), '2');
  assert.equal(await harness.evaluate(`document.querySelector('#show-label-lines').checked`), false);
  assert.equal(await harness.evaluate(`document.querySelector('#avoid-label-overlap').checked`), false);
  assert.equal(await harness.evaluate(`document.querySelector('#avoid-label-overlap').disabled`), true);
  await harness.evaluate(`document.querySelector('#show-label-lines').click(); document.querySelector('#avoid-label-overlap').click()`);
  assert.equal(await harness.evaluate(`document.querySelector('#label-gap').placeholder`), '6');
  await harness.evaluate(`(() => { const input = document.querySelector('#label-gap'); input.value = '10.5'; input.dispatchEvent(new Event('change', { bubbles: true })); })()`);
  assert.equal(await harness.evaluate(`document.querySelector('.map-label-controls').hidden`), false);
  assert.equal(await harness.evaluate(`document.querySelector('#gene-label-position option[value="outer"]').textContent`), 'All above');
  for (const position of ['outer', 'inner', 'strand']) {
    await harness.evaluate(`(() => {
      const select = document.querySelector('#gene-label-position');
      select.value = '${position}'; select.dispatchEvent(new Event('change', { bubbles: true }));
      document.querySelector('#render-button').click();
    })()`);
    renders += 1;
    await harness.until(`testWorkers[0].requests.filter(r => r.type === 'render').length === ${renders} && document.querySelector('#render-button').textContent === 'Render view'`);
    const payload = await harness.evaluate(`testWorkers[0].requests.filter(r => r.type === 'render').at(-1).payload.globals`);
    assert.equal(payload.web_view, 'linear');
    const options = JSON.parse(payload.web_options);
    assert.equal(options.gene_label_position, position);
    assert.equal(options.show_label_lines, true);
    assert.equal(options.avoid_label_overlap, true);
    assert.equal(options.label_gap, 10.5);
  }
  await harness.evaluate(`document.querySelector('input[name="view"][value="order"]').click()`);
  assert.equal(await harness.evaluate(`document.querySelector('.map-label-controls').hidden`), true);
  await harness.evaluate(`document.querySelector('input[name="view"][value="circular"]').click()`);
  assert.equal(await harness.evaluate(`document.querySelector('#gene-label-position').value`), 'outer');
  assert.equal(await harness.evaluate(`document.querySelector('#label-gap').value`), '');
  assert.equal(await harness.evaluate(`document.querySelector('#label-gap').placeholder`), '18');
  assert.equal(await harness.evaluate(`document.querySelector('#show-label-lines').checked`), true);
  assert.equal(await harness.evaluate(`document.querySelector('#avoid-label-overlap').checked`), true);
});
