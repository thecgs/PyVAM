"""Raster export format and resolution in the embedded browser runtime."""
import base64
from io import BytesIO
from pathlib import Path

import matplotlib.pyplot as plt
from PIL import Image
import pytest


@pytest.mark.parametrize("output_format", ["png", "jpg", "tiff"])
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
            assert image.format == {"jpg": "JPEG", "png": "PNG", "tiff": "TIFF"}[output_format]
            assert image.info["dpi"] == pytest.approx((expected_dpi, expected_dpi), abs=0.02)
            assert image.width >= expected_dpi * 0.75
            if output_format == "jpg":
                assert image.mode == "RGB"
                assert image.getpixel((0, 0)) == (255, 255, 255)
    finally:
        plt.close(figure)


@pytest.mark.parametrize("output_format, signature", [("eps", b"%!PS-Adobe"), ("pdf", b"%PDF-")])
def test_web_vector_export(tmp_path, output_format, signature):
    source = (Path(__file__).parents[1] / "docs" / "app.js").read_text()
    runtime = source.split("const runtime = String.raw`", 1)[1].split("`;", 1)[0]
    namespace = {}
    exec(runtime.replace("/home/pyvam-output", str(tmp_path / "output")), namespace)
    figure, axes = plt.subplots(figsize=(1, 1))
    axes.plot([0, 1], [0, 1])
    namespace["_web_figure"] = figure
    try:
        assert base64.b64decode(namespace["pyvam_export"](output_format)).startswith(signature)
    finally:
        plt.close(figure)


@pytest.mark.parametrize("legacy", [False, True])
@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("show_labels", [True, False])
def test_web_gene_order_label_visibility(tmp_path, strand, show_labels, legacy):
    """The real web runtime must omit gene text, not just shrink its font."""
    import json
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord

    record = SeqRecord(Seq("A" * 100), id="TEST", name="TEST")
    record.annotations.update(molecule_type="DNA", topology="circular")
    record.features = [
        SeqFeature(SimpleLocation(0, 100), type="source", qualifiers={"organism": ["Test species"]}),
        SeqFeature(SimpleLocation(10, 80, strand=strand), type="CDS", qualifiers={"gene": ["ND1"]}),
    ]
    path = tmp_path / "input.gb"
    SeqIO.write(record, path, "genbank")
    source = (Path(__file__).parents[1] / "docs" / "app.js").read_text()
    runtime = source.split("const runtime = String.raw`", 1)[1].split("`;", 1)[0]
    namespace = {}
    exec(runtime.replace("/home/pyvam-output", str(tmp_path / "output")), namespace)
    if legacy:
        draw = namespace["draw_linear_MT_nonproportional"]
        def legacy_draw(files, **kwargs):
            if "show_gene_label" in kwargs:
                raise TypeError("unexpected keyword argument 'show_gene_label'")
            return draw(files, **kwargs)
        namespace["draw_linear_MT_nonproportional"] = legacy_draw
    options = dict(isfilename2species=False, abbr=False, add_id=False, remove_ncr=False,
                   legend_position=None, legend_size=None, gene_label_size=14,
                   show_legend=True, force_reoriented=False, gene_label_color=None,
                   species_label_size=None, species_label_color=None, height=None)
    try:
        encoded = namespace["pyvam_render"](json.dumps([str(path)]), "order", "GGGENES", "",
                                             show_labels, "{}", json.dumps(options))
        axes = namespace["_web_figure"].axes[0]
        labels = [text for text in axes.texts if text.get_text() == "ND1" and text.get_visible()]
        assert len(labels) == int(show_labels)
        if show_labels:
            assert labels[0].get_fontsize() == 14
        assert len(axes.patches) == 1
        assert [text.get_text() for text in axes.get_yticklabels()] == ["Test species"]
        assert axes.get_legend() is not None
        assert b"<svg" in base64.b64decode(encoded)
    finally:
        plt.close("all")


@pytest.mark.parametrize("rows", [1, 3])
@pytest.mark.parametrize("show_xaxis", [True, False])
def test_web_linear_axis_toggle_exports_complete_figure(tmp_path, rows, show_xaxis):
    import json
    import re
    import xml.etree.ElementTree as ET
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord

    path = tmp_path / "linear.gb"
    record = SeqRecord(Seq("A" * 18000), id="TEST", name="TEST")
    record.annotations.update(molecule_type="DNA", topology="linear")
    record.features = [
        SeqFeature(SimpleLocation(0, 18000), type="source", qualifiers={"organism": ["Test species"]}),
        SeqFeature(SimpleLocation(1000, 3000, strand=1), type="CDS", qualifiers={"gene": ["ND1"]}),
        SeqFeature(SimpleLocation(15000, 17900, strand=-1), type="CDS", qualifiers={"gene": ["COX1"]}),
    ]
    SeqIO.write(record, path, "genbank")
    source = (Path(__file__).parents[1] / "docs" / "app.js").read_text()
    runtime = source.split("const runtime = String.raw`", 1)[1].split("`;", 1)[0]
    namespace = {}
    exec(runtime.replace("/home/pyvam-output", str(tmp_path / "output")), namespace)
    options = dict.fromkeys(re.findall(r'web\["([^\"]+)"\]', runtime))
    options.update(dict.fromkeys(["gene_label_color", "species_label_size", "species_label_color",
                                  "info_fontsize", "xaxisfontsize", "hspace", "subplot_height_cex"]))
    options.update(isfilename2species=False, abbr=False, add_id=False, remove_ncr=False,
                   show_legend=True, force_reoriented=False, show_info=True,
                   show_xaxis=show_xaxis, tidyname=False)
    try:
        encoded = namespace["pyvam_render"](json.dumps([str(path)] * rows), "linear", "MITOFISH",
                                             "", True, "{}", json.dumps(options))
        svg = ET.fromstring(base64.b64decode(encoded))
        assert float(svg.attrib["width"].removesuffix("pt")) < 3000
        for axis in namespace["_web_figure"].axes[:rows]:
            assert axis.get_xlim()[1] >= 18000
            assert {"ND1", "COX1"}.issubset(t.get_text() for t in axis.texts)
        png = namespace["pyvam_export"]("png", 150)
        with Image.open(BytesIO(base64.b64decode(png))) as image:
            assert 2000 < image.width < 6000
            assert image.height > 100
    finally:
        plt.close("all")
