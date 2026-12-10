"""Real-browser preview checks; run with Python + Playwright and Chromium/Edge.

No Python/WASM downloads: this checks the production HTML/CSS/preview controller
using a known-size SVG. Existing Node tests cover render/export integration.
"""
import os
from pathlib import Path
import re
import shutil
from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[2]
html = (ROOT / 'docs/index.html').read_text()
html = re.sub(r'<script\b[^>]*>.*?</script>', '', html, flags=re.S)
html = re.sub(r'<link\b[^>]*>', '', html)
svg = '<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="800"><rect width="1200" height="800" fill="#edf1ea"/><text x="100" y="150" font-size="48">Genome preview test</text></svg>'
with sync_playwright() as p:
    executable = os.environ.get('BROWSER_PATH') or shutil.which('chromium') or shutil.which('microsoft-edge')
    browser = p.chromium.launch(**({'executable_path': executable} if executable else {}), headless=True, args=['--no-sandbox'])
    page = browser.new_page(viewport={'width': 1440, 'height': 1000})
    errors = []
    page.on('pageerror', lambda error: errors.append(str(error)))
    page.set_content(html)
    page.add_style_tag(content=(ROOT / 'docs/styles.css').read_text())
    page.add_script_tag(content=(ROOT / 'docs/preview.js').read_text())
    page.evaluate('''() => {
      document.querySelector('#startup-loading').hidden = true;
      document.querySelector('#app-layout').inert = false;
      window.preview = createPlotPreview(document);
    }''')
    assert page.locator('#preview-in').is_disabled()
    assert page.locator('#preview-panel #export-format').input_value() == 'svg'
    assert page.locator('#export-dpi-group').is_hidden()
    assert page.locator('#download-pdf-button, #download-png-button, #download-jpg-button, #download-button').count() == 0
    for title in ['Basic options', 'Labels', 'Legend', 'Circular appearance', 'GC content ring']:
        section = page.locator('details').filter(has=page.get_by_text(title, exact=True))
        assert section.get_attribute('open') is None, title

    def load_image():
        page.evaluate('''svg => {
          const plot = document.querySelector('#plot');
          plot.classList.remove('empty');
          plot.innerHTML = '<div class="plot-stage"><img class="pyvam-figure" draggable="false" /></div>';
          plot.querySelector('img').src = 'data:image/svg+xml;base64,' + btoa(svg);
          preview.refresh();
        }''', svg)
        page.wait_for_function("!document.querySelector('#preview-in').disabled")
    def geometry():
        return page.evaluate('''() => {
          const plot = document.querySelector('#plot'), image = plot.querySelector('img');
          return {width: image.width, height: image.height, vw:plot.clientWidth, vh:plot.clientHeight,
            left:plot.scrollLeft, top:plot.scrollTop, sw:plot.scrollWidth, sh:plot.scrollHeight, stage:plot.querySelector('.plot-stage').getBoundingClientRect().toJSON(), stageStyle:plot.querySelector('.plot-stage').getAttribute('style'), imgRect:image.getBoundingClientRect().toJSON()};
        }''')
    load_image()
    if os.environ.get('PREVIEW_SCREENSHOT_DIR'):
        page.locator('#preview-panel').screenshot(path=str(Path(os.environ['PREVIEW_SCREENSHOT_DIR']) / 'pyvam-preview-desktop.png'))
    original = page.locator('#plot img').get_attribute('src')
    assert geometry()['width'] == 1200
    assert page.locator('#preview-scale').inner_text() == '100%'
    assert page.locator('#preview-actual').get_attribute('aria-pressed') == 'true'
    page.locator('#preview-fit').click()
    g = geometry()
    assert g['width'] <= g['vw'] + 1 and g['height'] <= g['vh'] + 1, g
    page.locator('#preview-actual').click()
    assert geometry()['width'] == 1200
    page.locator('#preview-in').click()
    assert geometry()['width'] == 1500
    assert geometry()['sw'] >= 1500, 'Entire enlarged image must be reachable by scrolling'
    before = geometry()
    box = page.locator('#plot').bounding_box()
    x, y = box['x'] + box['width']/2, box['y'] + box['height']/2
    page.mouse.move(x, y)
    page.mouse.down()
    page.mouse.move(x-70, y-50, steps=5)
    page.mouse.up()
    after = geometry()
    assert after['left'] > before['left'] and after['top'] > before['top'], (before, after)
    page.locator('#plot').press('0')
    assert geometry()['width'] == 1200
    page.keyboard.down('Control')
    page.mouse.wheel(0, -50)
    page.keyboard.up('Control')
    page.wait_for_function("document.querySelector('#plot img').width > 1200")
    page.locator('#preview-fit').click()
    page.set_viewport_size({'width': 390, 'height': 844})
    page.wait_for_timeout(150)
    g = geometry()
    assert g['width'] <= g['vw'] + 1 and g['height'] <= g['vh'] + 1, g
    assert page.locator('#preview-fullscreen').bounding_box()['width'] > 0
    if os.environ.get('PREVIEW_SCREENSHOT_DIR'):
        page.locator('#preview-panel').screenshot(path=str(Path(os.environ['PREVIEW_SCREENSHOT_DIR']) / 'pyvam-preview-mobile.png'))
    page.locator('#preview-fullscreen').click()
    page.wait_for_function("document.fullscreenElement === document.querySelector('#preview-panel')")
    page.locator('#preview-actual').click()
    assert geometry()['width'] == 1200
    page.locator('#preview-fullscreen').click()
    page.wait_for_function('!document.fullscreenElement')
    # Fallback on browsers without the native Fullscreen API.
    page.evaluate("Object.defineProperty(document, 'fullscreenEnabled', {value:false, configurable:true})")
    page.locator('#preview-fullscreen').click()
    assert 'expanded' in page.locator('#preview-panel').get_attribute('class')
    page.keyboard.press('Escape')
    assert 'expanded' not in page.locator('#preview-panel').get_attribute('class')
    assert page.locator('#plot img').get_attribute('src') == original
    load_image()
    assert page.locator('#preview-fit').get_attribute('aria-pressed') == 'false'
    assert geometry()['width'] == 1200
    assert page.locator('#preview-scale').inner_text() == '100%'
    page.evaluate("document.querySelector('#plot').innerHTML = ''; preview.refresh()")
    assert page.locator('#preview-in').is_disabled()
    assert page.locator('#preview-panel #export-format').input_value() == 'svg'
    assert page.locator('#export-dpi-group').is_hidden()
    assert page.locator('#download-pdf-button, #download-png-button, #download-jpg-button, #download-button').count() == 0
    for title in ['Basic options', 'Labels', 'Legend', 'Circular appearance', 'GC content ring']:
        section = page.locator('details').filter(has=page.get_by_text(title, exact=True))
        assert section.get_attribute('open') is None, title

    assert page.locator('#preview-scale').inner_text() == '—'
    assert not errors, errors
    browser.close()
print('PASS: fit, zoom, 100%, drag, keyboard, wheel, resize, fullscreen, fallback, reset and SVG integrity')
