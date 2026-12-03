"""Raster export format and resolution in the embedded browser runtime."""
import base64
from io import BytesIO
from pathlib import Path

import matplotlib.pyplot as plt
from PIL import Image
import pytest


@pytest.mark.parametrize("output_format", ["png", "jpg"])
@pytest.mark.parametrize("dpi", [None, 150, 600])
def test_web_raster_export_format_and_dpi(tmp_path, output_format, dpi):
    source = (Path(__file__).parents[1] / "docs" / "app.js").read_text()
    runtime = source.split("const runtime = String.raw`", 1)[1].split("`;", 1)[0]
    runtime = runtime.replace("/home/pyvam-output", str(tmp_path / "output"))
    namespace = {}
    exec(runtime, namespace)
    figure, axes = plt.subplots(figsize=(1, 1), facecolor="none")
    axes.plot([0, 1], [0, 1])
    namespace["_web_figure"] = figure
    try:
        export = namespace["pyvam_export"]
        encoded = export(output_format) if dpi is None else export(output_format, dpi)
        with Image.open(BytesIO(base64.b64decode(encoded))) as image:
            expected_dpi = 300 if dpi is None else dpi
            assert image.format == ("JPEG" if output_format == "jpg" else "PNG")
            assert image.info["dpi"] == pytest.approx((expected_dpi, expected_dpi), abs=0.02)
            assert image.width >= expected_dpi * 0.75
            if output_format == "jpg":
                assert image.mode == "RGB"
                assert image.getpixel((0, 0)) == (255, 255, 255)
    finally:
        plt.close(figure)
