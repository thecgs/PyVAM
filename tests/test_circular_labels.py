"""Geometry and export regressions for connected circular gene labels."""
import io
import math

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.transforms import Affine2D
from matplotlib.path import Path
import numpy as np
import pytest

from pyvam import draw_circos_MT
from pyvam.drawMT import _spread_circular_labels


@pytest.fixture
def dense_genome(tmp_path):
    length = 100000
    record = SeqRecord(Seq("ACGT" * (length // 4)), id="DENSE", name="DENSE")
    record.annotations.update(molecule_type="DNA", topology="circular")
    record.features = [SeqFeature(SimpleLocation(0, length), type="source",
                                  qualifiers={"organism": ["Dense test genome"]})]
    # Include a cluster across 0/360 and diagonal labels, where axis-aligned
    # collision boxes would unnecessarily overestimate text footprints.
    for index, degrees in enumerate([((358 + i * 0.4) % 360) for i in range(12)] +
                                     [45 + i * 0.35 for i in range(12)] +
                                     [180 + i * 0.4 for i in range(8)]):
        start = int(degrees / 360 * length)
        record.features.append(SeqFeature(SimpleLocation(start, start + 20, strand=1 if index % 2 else -1),
                                          type="CDS", qualifiers={"gene": [f"gene{index:02d}"]}))
    path = tmp_path / "dense.gb"
    SeqIO.write(record, path, "genbank")
    return path


def text_polygon(text, renderer):
    """Independent rotated rectangle, excluding the connector's bounding box."""
    rotation = text.get_rotation()
    text.set_rotation(0)
    box = Text.get_window_extent(text, renderer)
    text.set_rotation(rotation)
    anchor = text.get_transform().transform(text.get_position())
    corners = [(box.x0, box.y0), (box.x1, box.y0), (box.x1, box.y1), (box.x0, box.y1)]
    return Affine2D().rotate_deg_around(*anchor, rotation).transform(corners)


def overlap(first, second):
    # Separating-axis theorem for oriented rectangles.
    for polygon in (first, second):
        for edge in (polygon[1] - polygon[0], polygon[3] - polygon[0]):
            normal = np.array([-edge[1], edge[0]])
            a, b = first @ normal, second @ normal
            if a.max() <= b.min() + 1e-7 or b.max() <= a.min() + 1e-7:
                return False
    return True


def assert_separated(ax):
    renderer = ax.figure.canvas.get_renderer()
    boxes = [text_polygon(label, renderer) for label in ax.texts]
    assert not any(overlap(a, b) for i, a in enumerate(boxes) for b in boxes[i + 1:])
    for label in ax.texts:
        if label.arrow_patch is not None:
            connector = label.arrow_patch.get_transform().transform_path(label.arrow_patch.get_path())
            assert not any(connector.intersects_path(Path(np.vstack([box, box[0]])), filled=True)
                           for box in boxes)


@pytest.mark.parametrize("position", ["outer", "inner", "strand"])
@pytest.mark.parametrize("direction", [-1, 1])
def test_dense_labels_separate_without_changing_content(dense_genome, position, direction):
    fig, ax = draw_circos_MT(dense_genome, gene_label_position=position, direction=direction,
                             show_label_lines=True, avoid_label_overlap=True,
                             figsize=(7, 7), gene_label_size=8, show_GC_circos=False,
                             show_info=False, show_legend=False)
    try:
        before = [(text.get_text(), text.get_fontsize(), text.xy) for text in ax.texts]
        fig.canvas.draw()
        assert_separated(ax)
        assert [(text.get_text(), text.get_fontsize(), text.xy) for text in ax.texts] == before
        assert fig.get_size_inches() == pytest.approx((7, 7))
        assert all(text.arrow_patch is not None for text in ax.texts)
        assert all(text.get_rotation() <= 90 or text.get_rotation() >= 270 for text in ax.texts)
        # Each side retains its circular order and stays at its original radius.
        centre = ax.transData.transform((0, ax.get_rorigin()))
        groups = {True: [], False: []}
        for text in ax.texts:
            inside = position == "inner" or (position == "strand" and text.xy[1] == 19)
            point = text.get_transform().transform(text.get_position())
            original = ax.transData.transform(text.xy)
            expected_radius = np.linalg.norm(original - centre) + (-18 if inside else 18) * fig.dpi / 72
            assert np.linalg.norm(point - centre) == pytest.approx(expected_radius)
            angle = (direction * (math.atan2(*(point - centre)[::-1]) - math.pi / 2)) % (2 * math.pi)
            groups[inside].append((text.xy[0], angle))
        for group in groups.values():
            moved = [item[1] for item in sorted(group)]
            if len(moved) > 1:
                deltas = [(b - a) % (2 * math.pi) for a, b in zip(moved, moved[1:] + moved[:1])]
                assert sum(deltas) == pytest.approx(2 * math.pi)
        positions = [text.get_position() for text in ax.texts]
        fig.canvas.draw()
        assert np.asarray([text.get_position() for text in ax.texts]) == pytest.approx(np.asarray(positions))
    finally:
        plt.close(fig)


@pytest.mark.parametrize("lines,avoid", [(False, True), (True, False)])
def test_disabled_layout_preserves_offsets(dense_genome, lines, avoid):
    fig, ax = draw_circos_MT(dense_genome, show_label_lines=lines, avoid_label_overlap=avoid,
                             show_info=False, show_legend=False, show_GC_circos=False)
    try:
        before = [text.get_position() for text in ax.texts]
        fig.canvas.draw()
        assert [text.get_position() for text in ax.texts] == before
        assert all((text.arrow_patch is not None) == lines for text in ax.texts)
        boxes = [text_polygon(label, fig.canvas.get_renderer()) for label in ax.texts]
        assert any(overlap(a, b) for i, a in enumerate(boxes) for b in boxes[i + 1:])
    finally:
        plt.close(fig)


def test_circular_solver_seam_sparse_and_overfull():
    angles = [0.01, 0.02, 1.5, 3, 2 * math.pi - 0.01]
    moved, fits = _spread_circular_labels(angles, [0.03] * len(angles))
    assert fits
    assert moved[2:4] == angles[2:4]  # Sparse labels must remain in place.
    order = sorted(range(len(angles)), key=lambda i: angles[i])
    assert all((moved[b] - moved[a]) % (2 * math.pi) >= 0.06 - 1e-9
               for a, b in zip(order, order[1:] + order[:1]))
    moved, fits = _spread_circular_labels([0, 0, 0], [2] * 3)
    assert not fits
    assert len(moved) == 3
    assert sorted((moved[(i + 1) % 3] - moved[i]) % (2 * math.pi) for i in range(3)) == pytest.approx([2 * math.pi / 3] * 3)


def test_circular_solver_variable_widths():
    random = np.random.default_rng(104)
    for _ in range(100):
        angles = np.sort(random.uniform(0, 2 * math.pi, 60))
        widths = random.uniform(0.005, 0.07, 60)
        moved, fits = _spread_circular_labels(angles, widths)
        assert fits
        spacing = [(moved[(i + 1) % 60] - moved[i]) % (2 * math.pi) for i in range(60)]
        assert sum(spacing) == pytest.approx(2 * math.pi)
        assert all(spacing[i] >= widths[i] + widths[(i + 1) % 60] - 1e-9 for i in range(60))


def test_export_resize_and_supplied_axes(dense_genome):
    fig, axes = plt.subplots(1, 2, figsize=(12, 6), subplot_kw={"projection": "polar"})
    try:
        for ax in axes:
            draw_circos_MT(dense_genome, axes=ax, gene_label_position="strand",
                          show_label_lines=True, avoid_label_overlap=True,
                          show_info=False, show_legend=False, show_GC_circos=False)
        fig.subplots_adjust(left=0.08, right=0.92)
        fig.canvas.draw()
        for ax in axes:
            assert_separated(ax)
        for fmt in ("svg", "pdf", "png"):
            output = io.BytesIO()
            fig.savefig(output, format=fmt, dpi=180, bbox_inches="tight")
            assert output.tell() > 1000
        fig.set_dpi(180)
        fig.canvas.draw()
        for ax in axes:
            assert_separated(ax)
        fig.set_size_inches(10, 5)  # Only the caller may choose to resize.
        fig.canvas.draw()
        for ax in axes:
            assert_separated(ax)
    finally:
        plt.close(fig)


def test_insufficient_space_warns_and_preserves_labels(dense_genome, caplog):
    fig, ax = draw_circos_MT(dense_genome, figsize=(2, 2), gene_label_size=24,
                             show_label_lines=True, avoid_label_overlap=True,
                             gene_label_position="inner", show_info=False,
                             show_legend=False, show_GC_circos=False)
    try:
        fig.canvas.draw()
        fig.canvas.draw()
        assert len(ax.texts) == 32
        assert all(text.get_fontsize() == 24 and text.get_visible() for text in ax.texts)
        assert fig.get_size_inches() == pytest.approx((2, 2))
        assert caplog.text.count("Circular label space is insufficient") == 1
    finally:
        plt.close(fig)


@pytest.mark.parametrize("avoid", [True, False])
def test_real_web_runtime_circular_layout(dense_genome, tmp_path, avoid):
    import base64
    import json
    import re
    from pathlib import Path as FilePath

    source = (FilePath(__file__).parents[1] / "docs/app.js").read_text()
    runtime = source.split("const runtime = String.raw`", 1)[1].split("`;", 1)[0]
    namespace = {}
    exec(runtime.replace("/home/pyvam-output", str(tmp_path / "output")), namespace)
    options = dict.fromkeys(re.findall(r'web\["([^\"]+)"\]', runtime))
    options.update(dict.fromkeys(["radius", "info_fontsize", "GC_circos_height", "GC_circos_bin",
                                  "GC_circos_step", "GC_radius"]))
    options.update(isfilename2species=False, abbr=False, add_id=False, remove_ncr=False,
                   force_reoriented=False, show_legend=False, show_gc_circos=False,
                   show_info=False, gene_label_position="strand", show_label_lines=True,
                   avoid_label_overlap=avoid, direction=-1, tidyname=False, gene_label_size=8, label_gap=24)
    try:
        svg = namespace["pyvam_render"](json.dumps([str(dense_genome)]), "circular", "MITOFISH",
                                        "", True, "{}", json.dumps(options))
        assert b"<svg" in base64.b64decode(svg)
        fig = namespace["_web_figure"]
        fig.canvas.draw()
        ax = fig.axes[0]
        if avoid:
            assert_separated(ax)
        else:
            assert all(math.hypot(*label.get_position()) == pytest.approx(24) for label in ax.texts)
        assert base64.b64decode(namespace["pyvam_export"]("png", 150)).startswith(b"\x89PNG")
        assert len(ax.texts) == 32
    finally:
        plt.close("all")
