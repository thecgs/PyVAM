"""Physical connector spacing is shared by previews and exported figures."""
import inspect
import io

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord
import matplotlib.pyplot as plt
import numpy as np
import pytest

from pyvam import draw_circos_MT, draw_linear_MT


@pytest.fixture
def genome(tmp_path):
    record = SeqRecord(Seq("ACGT" * 250), id="GAP", name="GAP")
    record.annotations.update(molecule_type="DNA", topology="circular")
    record.features = [
        SeqFeature(SimpleLocation(0, 1000), type="source", qualifiers={"organism": ["Test species"]}),
        SeqFeature(SimpleLocation(100, 200, strand=1), type="CDS", qualifiers={"gene": ["ND1"]}),
        SeqFeature(SimpleLocation(600, 700, strand=-1), type="CDS", qualifiers={"gene": ["COX1"]}),
    ]
    path = tmp_path / "gap.gb"
    SeqIO.write(record, path, "genbank")
    return path


@pytest.mark.parametrize("draw", [draw_linear_MT, draw_circos_MT])
def test_gap_defaults_and_validation(draw):
    assert inspect.signature(draw).parameters["label_gap"].default is None
    for value in (-1, float("nan"), float("inf"), True, "6"):
        with pytest.raises(ValueError, match="label_gap"):
            draw("unused.gb", label_gap=value)


@pytest.mark.parametrize("draw", [draw_linear_MT, draw_circos_MT])
@pytest.mark.parametrize("position", ["outer", "inner", "strand"])
@pytest.mark.parametrize("avoid", [False, True])
@pytest.mark.parametrize("lines,gap", [(True, None), (False, None), (True, 0), (True, 12.5),
                                      (True, 24), (False, 0), (False, 12.5), (False, 24)])
def test_spacing_in_points_across_renderers(genome, draw, position, avoid, lines, gap):
    options = dict(gene_label_position=position, label_gap=gap, show_label_lines=lines,
                   avoid_label_overlap=avoid, show_info=False, show_legend=False)
    circular = draw == draw_circos_MT
    options.update(show_GC_circos=False) if circular else options.update(show_xaxis=False)
    fig, _ = draw(genome, **options)
    try:
        ax = fig.axes[0]
        size = fig.get_size_inches().copy()
        for dpi in (100, 200):
            fig.set_dpi(dpi)
            fig.canvas.draw()
            for label in [text for text in ax.texts if hasattr(text, "xy")]:
                point = label.get_transform().transform(label.get_position())
                inside = position == "inner" or (position == "strand" and label.get_text() == "COX1")
                if circular:
                    centre = ax.transData.transform((0, ax.get_rorigin()))
                    anchor = ax.transData.transform(label.xy)
                    distance = np.linalg.norm(point - centre) - np.linalg.norm(anchor - centre)
                else:
                    rail = 0.25 if inside else 0.68
                    distance = point[1] - ax.transData.transform((label.xy[0], rail))[1]
                effective_gap = gap if gap is not None else ((18 if circular else 6) if lines else 2)
                expected = effective_gap * dpi / 72 * (-1 if inside else 1)
                assert distance == pytest.approx(expected)
                assert (label.arrow_patch is not None) == lines
            assert fig.get_size_inches() == pytest.approx(size)
        for fmt in ("svg", "png"):
            output = io.BytesIO()
            fig.savefig(output, format=fmt, dpi=150, bbox_inches="tight")
            assert output.tell() > 1000
    finally:
        plt.close(fig)
