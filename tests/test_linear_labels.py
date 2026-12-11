"""Shared label options and proportional linear layout geometry."""
import base64
import inspect
import io
import json
from pathlib import Path
import re

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord
import matplotlib.pyplot as plt
from matplotlib.text import Text
import numpy as np
import pytest

from pyvam import draw_circos_MT, draw_linear_MT


@pytest.fixture
def linear_genome(tmp_path):
    record = SeqRecord(Seq("ACGT" * 3000), id="LABELS", name="LABELS")
    record.annotations.update(molecule_type="DNA", topology="linear")
    record.features = [SeqFeature(SimpleLocation(0, 12000), type="source",
                                  qualifiers={"organism": ["Test species"]})]
    for index, start in enumerate([i * 5 for i in range(6)] + [5400 + i * 5 for i in range(16)] +
                                  [11940 + i * 5 for i in range(6)]):
        record.features.append(SeqFeature(SimpleLocation(start, start + 10, strand=1 if index % 2 else -1),
                                          type="CDS", qualifiers={"gene": [f"gene{index}"]}))
    path = tmp_path / "linear.gb"
    SeqIO.write(record, path, "genbank")
    return path


def gene_labels(ax):
    return [text for text in ax.texts if hasattr(text, "xy")]


def assert_separated(ax):
    renderer = ax.figure.canvas.get_renderer()
    boxes = [Text.get_window_extent(label, renderer) for label in gene_labels(ax)]
    assert all(not box.overlaps(other) for i, box in enumerate(boxes) for other in boxes[i + 1:])
    assert all(box.x0 >= ax.bbox.xmin - 1e-6 and box.x1 <= ax.bbox.xmax + 1e-6 for box in boxes)
    for label in gene_labels(ax):
        if label.arrow_patch is not None:
            path = label.arrow_patch.get_transform().transform_path(label.arrow_patch.get_path())
            assert not any(path.intersects_bbox(box, filled=False) for box in boxes)


@pytest.mark.parametrize("draw,position,lines,avoid", [
    (draw_circos_MT, "outer", True, True),
    (draw_linear_MT, "strand", False, False),
])
def test_label_defaults_and_no_aliases(draw, position, lines, avoid):
    signature = inspect.signature(draw)
    for name, default in dict(gene_label_position=position, show_label_lines=lines,
                              avoid_label_overlap=avoid).items():
        assert signature.parameters[name].default == default
    for invalid in ("outside", "inside", "unknown", None):
        with pytest.raises(ValueError, match="gene_label_position"):
            draw("unused.gb", gene_label_position=invalid)


@pytest.mark.parametrize("position", ["outer", "inner", "strand"])
@pytest.mark.parametrize("lines,avoid", [(False, False), (False, True), (True, False), (True, True)])
@pytest.mark.parametrize("xaxis", [False, True])
def test_linear_label_options(linear_genome, position, lines, avoid, xaxis):
    fig, _ = draw_linear_MT(linear_genome, gene_label_position=position, show_label_lines=lines,
                            avoid_label_overlap=avoid, show_xaxis=xaxis, show_legend=False,
                            show_info=False, gene_label_size=8, gene_label_color="purple")
    try:
        ax = fig.axes[0]
        labels = gene_labels(ax)
        before = [(label.get_text(), label.xy) for label in labels]
        figure_size = fig.get_size_inches().copy()
        limits = ax.get_xlim()
        fig.canvas.draw()
        assert len(labels) == 28
        assert [(label.get_text(), label.xy) for label in labels] == before
        assert fig.get_size_inches() == pytest.approx(figure_size)
        assert ax.get_xlim() == limits
        for label in labels:
            positive = int(label.get_text().removeprefix("GENE")) % 2 == 1
            above = position == "outer" or (position == "strand" and positive)
            x, y = label.get_position()
            assert (y > 0.68) if above else (y < 0.25)
            assert label.xy[1] == pytest.approx((0.68 if positive else 0.45) if above else (0.48 if positive else 0.25))
            assert (label.arrow_patch is not None) == lines
            assert label.get_fontsize() == 8 and label.get_color() == "purple"
            if not (lines and avoid):
                assert x == pytest.approx(label.xy[0])
        if lines and avoid:
            assert_separated(ax)
            for alignment in ("bottom", "top"):
                group = sorted((label for label in labels if label.get_va() == alignment), key=lambda label: label.xy[0])
                positions = [label.get_position()[0] for label in group]
                assert positions == sorted(positions)
        positions = np.array([label.get_position() for label in labels])
        fig.canvas.draw()
        assert np.array([label.get_position() for label in labels]) == pytest.approx(positions)
    finally:
        plt.close(fig)


@pytest.mark.parametrize("xaxis", [False, True])
def test_linear_multirow_exports_and_hidden_labels(linear_genome, xaxis):
    for visible in (True, False):
        fig, _ = draw_linear_MT([linear_genome] * 3, gene_label_position="strand",
                                show_label_lines=True, avoid_label_overlap=True,
                                show_gene_label=visible, show_xaxis=xaxis, show_info=False,
                                # Row spacing is caller-controlled; this test
                                # exercises export with room for vertical text.
                                subplot_height_cex=2.5, show_legend=False)
        try:
            fig.canvas.draw()
            for ax in fig.axes[:3]:
                assert len(gene_labels(ax)) == (28 if visible else 0)
                if visible:
                    assert_separated(ax)
            boxes = [Text.get_window_extent(label, fig.canvas.get_renderer())
                     for ax in fig.axes[:3] for label in gene_labels(ax)]
            assert all(not a.overlaps(b) for i, a in enumerate(boxes) for b in boxes[i + 1:])
            for fmt in ("svg", "pdf", "png"):
                output = io.BytesIO()
                fig.savefig(output, format=fmt, dpi=180, bbox_inches="tight")
                assert output.tell() > 1000
            fig.set_dpi(180)
            fig.canvas.draw()
            if visible:
                for ax in fig.axes[:3]:
                    assert_separated(ax)
        finally:
            plt.close(fig)


def test_linear_overfull_warning_preserves_text(linear_genome, caplog):
    fig, _ = draw_linear_MT(linear_genome, gene_label_size=30, show_label_lines=True,
                            avoid_label_overlap=True, show_info=False, show_legend=False)
    try:
        fig.set_size_inches(1, 2)
        fig.canvas.draw()
        fig.canvas.draw()
        assert caplog.text.count("Linear label space is insufficient") == 1
        assert len(gene_labels(fig.axes[0])) == 28
        assert all(label.get_fontsize() == 30 for label in gene_labels(fig.axes[0]))
        assert fig.get_size_inches() == pytest.approx((1, 2))
    finally:
        plt.close(fig)


@pytest.mark.parametrize("position", ["outer", "inner", "strand"])
def test_web_runtime_passes_linear_label_options(linear_genome, tmp_path, position):
    source = (Path(__file__).parents[1] / "docs/app.js").read_text()
    runtime = source.split("const runtime = String.raw`", 1)[1].split("`;", 1)[0]
    namespace = {}
    exec(runtime.replace("/home/pyvam-output", str(tmp_path / "output")), namespace)
    options = dict.fromkeys(re.findall(r'web\["([^\"]+)"\]', runtime))
    options.update(dict.fromkeys(["species_label_size", "species_label_color", "info_fontsize",
                                  "xaxisfontsize", "hspace", "subplot_height_cex"]))
    options.update(isfilename2species=False, abbr=False, add_id=False, remove_ncr=False,
                   force_reoriented=False, show_legend=False, show_info=False, show_xaxis=False,
                   gene_label_position=position, show_label_lines=True, avoid_label_overlap=True,
                   tidyname=False, gene_label_size=8, gene_label_color="purple", label_gap=11.5)
    try:
        encoded = namespace["pyvam_render"](json.dumps([str(linear_genome)]), "linear", "MITOFISH",
                                            "", True, "{}", json.dumps(options))
        assert b"<svg" in base64.b64decode(encoded)
        fig = namespace["_web_figure"]
        fig.canvas.draw()
        assert_separated(fig.axes[0])
        labels = gene_labels(fig.axes[0])
        for label in labels:
            point = label.get_transform().transform(label.get_position())
            above = label.get_va() == "bottom"
            rail = 0.68 if above else 0.25
            distance = point[1] - fig.axes[0].transData.transform((label.xy[0], rail))[1]
            assert distance == pytest.approx((1 if above else -1) * 11.5 * fig.dpi / 72)
        assert all(label.arrow_patch is not None for label in labels)
        assert {label.get_va() for label in labels} == ({"top", "bottom"} if position == "strand" else
                                                       {"bottom" if position == "outer" else "top"})
    finally:
        plt.close("all")
