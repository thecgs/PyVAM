#!/usr/bin/env python
# coding: utf-8

import math, re
import logging
import matplotlib.pyplot as plt
from matplotlib import collections
from matplotlib.patches import Patch, FancyArrow
from matplotlib.lines import Line2D
from matplotlib.colors import to_rgba
from matplotlib.artist import Artist
from numbers import Real
from matplotlib.text import Text
from matplotlib.path import Path
from .parserGB import collapse_drawing_parts, feature_key, get_features
from .config import (MTColors_legends, FullName2AbbrName, CommonNamesDict_cp,
                     CPColorGroups, cp_gene_group)
from Bio.Seq import UndefinedSequenceError


# Functional groups used only to compact legends from user-provided colour
# mappings. A group is collapsed only when every present member shares a colour.
_CUSTOM_COLOUR_LEGEND_GROUPS = (
    ("Complex I (NADH dehydrogenase)", ("ND1", "ND2", "ND3", "ND4L", "ND4", "ND5", "ND6")),
    ("Complex IV (Cytochrome c oxidase)", ("COX1", "COX2", "COX3")),
    ("ATP synthase", ("ATPase6", "ATPase8")),
    ("transfer RNA", ("tRNA-His", "tRNA-Pro", "tRNA-Thr", "tRNA-Trp", "tRNA-Met", "tRNA-Asp", "tRNA-Ala", "tRNA-Gln", "tRNA-Ile", "tRNA-Arg", "tRNA-Tyr", "tRNA-Phe", "tRNA-Lys", "tRNA-Gly", "tRNA-Asn", "tRNA-Leu", "tRNA-Glu", "tRNA-Val", "tRNA-Cys", "tRNA-Ser")),
    ("ribosomal RNA", ("12S rRNA", "16S rRNA")),
)


def custom_colour_legend(colors):
    """Return compact legend handles for a custom PyVAM colour mapping.

    Individual feature colours are unchanged. Groups are compared using their
    resolved drawing colours (including the ``Other genes`` fallback), so a
    partially specified mapping can still collapse a genuinely same-colour
    class. Differently coloured members remain individual entries.
    """
    handles, consumed = [], set()
    groups = _CUSTOM_COLOUR_LEGEND_GROUPS
    if any(name in colors for name in CommonNamesDict_cp.values()):
        groups = tuple((label, tuple(name for name in colors if name != "source"
                                     and cp_gene_group(name) == label))
                       for label, color, pattern in CPColorGroups)
    for label, members in groups:
        if not members:
            continue
        expected = list(members)
        # Do not invent a biological class from a mapping that only provides a
        # generic fallback; at least one member must be named explicitly.
        if not any(name in colors for name in expected):
            continue
        values = {colors.get(name, colors.get("Other genes", "gray")) for name in expected}
        if len(values) == 1:
            handles.append(Patch(facecolor=values.pop(), edgecolor='black', label=label))
            consumed.update(expected)
    for name, color in colors.items():
        if name != "source" and name not in consumed:
            handles.append(Patch(facecolor=color, edgecolor='black', label=name))
    return handles

def _mitochondrial_group(feature, theme):
    if theme == "IGV":
        return feature.name if feature.name in FullName2AbbrName else "Other genes"
    if feature.name == "D-loop":
        return "D-loop (Non-coding region)"
    if feature.name == "Cytb":
        return "Cytochrome b"
    for label, members in _CUSTOM_COLOUR_LEGEND_GROUPS:
        if feature.name in members:
            if theme == "MITOZ":
                if feature.type == "CDS":
                    return "Protein codon genes"
                if feature.type == "tRNA":
                    return "transfer RNA genes"
                if feature.type == "rRNA":
                    return "ribosomal RNA genes"
            return label
    return "Other genes"


def unique_legend(handles):
    result, seen = [], set()
    for handle in handles:
        key = (handle.get_label(), tuple(handle.get_facecolor()))
        if key not in seen:
            seen.add(key)
            result.append(handle)
    return result


def feature_colour_legend(colors, genomes):
    """Use only categories represented by rendered annotations, before labels shorten."""
    handles = []
    custom = custom_colour_legend(colors) if isinstance(colors, dict) else None
    cp_custom = isinstance(colors, dict) and any(name in colors for name in CommonNamesDict_cp.values())
    for features in genomes:
        theme = features[0].color_theme or "MITOFISH"
        for feature in features[1:]:
            if feature.type in ("source", "Gap") or feature.location.strand not in (1, -1):
                continue
            if custom is not None:
                label = None
                for handle in custom:
                    candidate = handle.get_label()
                    same_group = (cp_gene_group(feature.name, feature.type) == candidate if cp_custom else
                                  any(candidate == group and feature.name in members
                                      for group, members in _CUSTOM_COLOUR_LEGEND_GROUPS))
                    if candidate == feature.name or same_group or (
                        candidate.casefold() == "other genes" and feature.name not in colors
                    ):
                        label = candidate
                        break
                if label is None:
                    continue
            elif theme == "OGDRAW_CP":
                label = cp_gene_group(feature.name, feature.type)
            else:
                label = _mitochondrial_group(feature, theme)
            handles.append(Patch(facecolor=feature.color, edgecolor="black", label=label))
    handles = unique_legend(handles)
    order = []
    if custom is not None:
        order.extend(h.get_label() for h in custom)
    else:
        for features in genomes:
            theme = features[0].color_theme or "MITOFISH"
            order.extend(h.get_label() for h in MTColors_legends.get(theme, MTColors_legends["MITOFISH"]))
    rank = {}
    for label in order:
        rank.setdefault(label, len(rank))
    return sorted(handles, key=lambda handle: rank.get(handle.get_label(), len(rank)))


def linear_tick_step(genome_length):
    """Choose readable 1/2/5-based spacing for roughly ten genome intervals."""
    target = max(1, genome_length / 10)
    scale = 10 ** math.floor(math.log10(target))
    return next(int(multiplier * scale) for multiplier in (1, 2, 5, 10)
                if multiplier * scale >= target)


def legend_columns(handles, axes, fontsize, max_rows=4):
    """Balance rows and columns within the axes' physical width."""
    if not handles:
        return 1
    labels = [h.get_label() for h in handles]
    width_inches = axes.figure.get_figwidth() * axes.get_position().width
    # Font-based width estimate includes each entry's swatch and padding.
    entry_width = (max(len(label) for label in labels) * 0.52 + 4) * fontsize / 72
    capacity = max(1, int(width_inches / max(entry_width, 0.1)))
    desired = math.ceil(len(handles) / max_rows)
    return max(1, min(len(handles), desired, capacity))


def rotation_text(theta, direction=-1):
    """Return an upright radial label rotation for a polar direction."""
    d =  (theta * 180 / math.pi)
    if direction == -1:
        if d <180:
            return 90 - d
        return 270 - d
    if d <180:
        return d - 90
    else:
        return d - 270


def _label_position(value):
    """Validate the same three positions for circular and linear maps."""
    if not isinstance(value, str) or value not in {"outer", "inner", "strand"}:
        raise ValueError("gene_label_position must be 'outer', 'inner', or 'strand'")
    return value


def _validate_label_gap(value):
    if isinstance(value, bool) or not isinstance(value, Real) or not math.isfinite(value) or value < 0:
        raise ValueError("label_gap must be a finite non-negative number in points")
    return float(value)


def _monotone_fit(values):
    """Least-squares nondecreasing positions, pooling colliding neighbours."""
    blocks = []
    for i, value in enumerate(values):
        blocks.append([value, 1, i, i + 1])
        while len(blocks) > 1 and blocks[-2][0] > blocks[-1][0]:
            right, left = blocks.pop(), blocks.pop()
            weight = left[1] + right[1]
            blocks.append([(left[0] * left[1] + right[0] * right[1]) / weight,
                           weight, left[2], right[3]])
    fitted = [0.0] * len(values)
    for mean, _, start, end in blocks:
        fitted[start:end] = [mean] * (end - start)
    return fitted


def _spread_linear_labels(positions, half_widths, left, right):
    """Separate a row of labels within its axes, retaining genomic order."""
    if not positions:
        return [], True
    total = 2 * sum(half_widths)
    fits = total <= right - left
    factor = min(1.0, max(0, right - left) / total) if total else 1.0
    widths = [width * factor for width in half_widths]
    order = sorted(range(len(positions)), key=lambda i: (positions[i], i))
    offsets = [0.0]
    for before, after in zip(order, order[1:]):
        offsets.append(offsets[-1] + widths[before] + widths[after])
    fitted = _monotone_fit([positions[index] - offset for index, offset in zip(order, offsets)])
    low = left + widths[order[0]]
    high = max(low, right - widths[order[-1]] - offsets[-1])
    result = [0.0] * len(positions)
    for index, offset, value in zip(order, offsets, fitted):
        result[index] = min(max(value, low), high) + offset
    return result, fits


def _spread_circular_labels(angles, half_widths):
    """Spread crowded angular clusters, retaining cyclic order and their centres.

    Label footprints are angular intervals. Subtracting the required gaps turns
    the minimum-separation problem into isotonic regression (pool adjacent
    violators). Only colliding clusters move. A bounded range closes the seam,
    so labels either side of 0 degrees are handled just like any other pair.
    Returns angles in input order and whether the requested spacing fits.
    """
    count = len(angles)
    if count < 2:
        return list(angles), True
    circle = 2 * math.pi
    order = sorted(range(count), key=lambda i: (angles[i] % circle, i))
    total = 2 * sum(half_widths)
    fits = total <= circle
    # An overfull circle has no overlap-free solution. Retain every label and
    # share the available circumference without changing text or figure size.
    factor = min(1.0, circle / total) if total else 1.0
    widths = [value * factor for value in half_widths]
    gaps = [((angles[order[(i + 1) % count]] - angles[order[i]]) % circle
             - widths[order[i]] - widths[order[(i + 1) % count]])
            for i in range(count)]
    seam = (max(range(count), key=lambda i: gaps[i]) + 1) % count
    order = order[seam:] + order[:seam]
    original, offsets = [], [0.0]
    for i, index in enumerate(order):
        angle = angles[index] % circle
        if i:
            while angle < original[-1] - 1e-12:
                angle += circle
            offsets.append(offsets[-1] + widths[order[i - 1]] + widths[index])
        original.append(angle)
    fitted = _monotone_fit([angle - offset for angle, offset in zip(original, offsets)])
    slack = max(0.0, circle - 2 * sum(widths))
    if fitted[-1] - fitted[0] > slack:
        # Project onto a movable interval of length slack. This enforces the
        # last-to-first spacing without pinning any label to an arbitrary seam.
        low, high = fitted[0] - slack, fitted[-1]
        for _ in range(60):
            start = (low + high) / 2
            shift = sum(min(max(value, start), start + slack) - value for value in fitted)
            if shift > 0:
                high = start
            else:
                low = start
        start = (low + high) / 2
        fitted = [min(max(value, start), start + slack) for value in fitted]
    result = [0.0] * count
    for i, index in enumerate(order):
        result[index] = (fitted[i] + offsets[i]) % circle
    return result, fits


class _CircularLabelConnector:
    """A connector routed through the annulus between gene and label rings."""

    def __init__(self, vertices):
        self.path = Path(vertices)

    def __call__(self, posA, posB, **kwargs):
        # The layout supplies display coordinates and a gap at the text edge.
        # Annotation's axis-aligned text clipping would cut radial labels badly.
        return self.path


class _CircularLabelLayout(Artist):
    """Lay out radial labels just before text is drawn, using the final renderer.

    This follows OGDRAW's clustered angular spreading approach, measuring font
    extents instead of using fixed angular spacing. Inner and outer labels are
    independent; GC, the genome break and other plot elements are not obstacles.
    Running before text on each draw also handles supplied axes, resizing and
    vector/raster export without accumulating displacement from earlier draws.
    """

    def __init__(self, labels, direction, label_gap):
        super().__init__()
        self.labels = labels
        self.direction = direction
        self.label_gap = label_gap
        self._warned = False
        self.set_zorder(2.9)  # After tracks, before annotations (zorder 3).
        self.set_in_layout(False)

    def draw(self, renderer):
        if not self.get_visible():
            return
        ax = self.axes
        centre = ax.transData.transform((0, ax.get_rorigin()))
        pixels_per_point = renderer.points_to_pixels(1)
        padding = renderer.points_to_pixels(0.75)
        groups = {False: [], True: []}
        for label, inside in self.labels:
            if not label.get_visible() or not label.get_text():
                continue
            theta, edge = label.xy
            anchor = ax.transData.transform((theta, edge))
            label_radius = math.hypot(anchor[0] - centre[0], anchor[1] - centre[1])
            label_radius += (-1 if inside else 1) * self.label_gap * pixels_per_point
            # Text.get_window_extent deliberately excludes Annotation's arrow.
            # Measure unrotated, then use the rectangle's angular footprint;
            # axis-aligned bounds of rotated text would over-spread diagonals.
            rotation = label.get_rotation()
            label.set_rotation(0)
            label.update_positions(renderer)
            bounds = Text.get_window_extent(label, renderer)
            label.set_rotation(rotation)
            near = label_radius - (bounds.width if inside else 0) - padding
            half = math.atan2(bounds.height / 2 + padding, near) if near > 0 else math.pi
            groups[inside].append((label, theta, anchor, label_radius, half))
        fits = True
        for inside, items in groups.items():
            if not items:
                continue
            angles, group_fits = _spread_circular_labels(
                [item[1] for item in items], [item[4] for item in items])
            fits = fits and group_fits
            # Keep connector fans outside every text footprint. Straight
            # chords can cut across neighbouring labels in a dense inner fan.
            toward_gene = 1 if inside else -1
            text_boundary = (max if inside else min)(item[3] for item in items)
            text_boundary += toward_gene * renderer.points_to_pixels(3)
            gene_boundary = (min if inside else max)(
                math.hypot(item[2][0] - centre[0], item[2][1] - centre[1]) for item in items)
            for (label, original_theta, anchor, label_radius, _), theta in zip(items, angles):
                screen_angle = math.pi / 2 + self.direction * theta
                x = centre[0] + label_radius * math.cos(screen_angle)
                y = centre[1] + label_radius * math.sin(screen_angle)
                label.set_position(((x - anchor[0]) / pixels_per_point,
                                    (y - anchor[1]) / pixels_per_point))
                rightward = math.cos(screen_angle) >= 0
                label.set_horizontalalignment("left" if rightward != inside else "right")
                label.set_rotation(rotation_text(theta, self.direction))
                def point(angle, radius):
                    screen = math.pi / 2 + self.direction * angle
                    return (centre[0] + radius * math.cos(screen),
                            centre[1] + radius * math.sin(screen))
                delta = (original_theta - theta + math.pi) % (2 * math.pi) - math.pi
                vertices = [point(theta, label_radius + toward_gene * renderer.points_to_pixels(2))]
                # Interpolate radius and angle together, preserving the order
                # of the fan. Radial stubs accommodate the two strand tracks.
                steps = max(2, math.ceil(abs(delta) / math.radians(2)))
                for step in range(steps + 1):
                    fraction = step / steps
                    vertices.append(point(theta + delta * fraction,
                                          text_boundary + (gene_boundary - text_boundary) * fraction))
                vertices.append(tuple(anchor))
                label.arrow_patch.set_connectionstyle(_CircularLabelConnector(vertices))
        if not fits and not self._warned:
            logging.getLogger(__name__).warning(
                "Circular label space is insufficient; some labels may still overlap. "
                "All labels, font sizes and figure dimensions have been preserved.")
            self._warned = True
        self.stale = False


class _LinearLabelLayout(Artist):
    """Place labels beside a linear row, optionally spreading connected text.

    Positions are recomputed from fixed gene anchors for every renderer. Font,
    figure dimensions and sequence coordinates are never changed by the layout.
    """

    def __init__(self, labels, show_lines, avoid_overlap, label_gap):
        super().__init__()
        self.labels = labels
        self.show_lines = show_lines
        self.label_gap = label_gap
        self.avoid_overlap = avoid_overlap and show_lines
        self._warned = False
        self.set_zorder(2.9)
        self.set_in_layout(False)

    def draw(self, renderer):
        if not self.get_visible():
            return
        ax = self.axes
        padding = renderer.points_to_pixels(0.75)
        distance = renderer.points_to_pixels(self.label_gap)
        fits = True
        for above in (True, False):
            items = [(label, rail) for label, side, rail in self.labels
                     if side == above and label.get_visible() and label.get_text()]
            anchors, widths = [], []
            for label, rail in items:
                anchor = ax.transData.transform(label.xy)
                label.update_positions(renderer)
                bounds = Text.get_window_extent(label, renderer)
                anchors.append(anchor[0])
                widths.append(bounds.width / 2 + padding)
            if self.avoid_overlap:
                positions, group_fits = _spread_linear_labels(anchors, widths, ax.bbox.xmin, ax.bbox.xmax)
                fits = fits and group_fits
            else:
                positions = anchors
            for (label, rail), x in zip(items, positions):
                y = ax.transData.transform((label.xy[0], rail))[1]
                y += distance if above else -distance
                label.set_position(tuple(ax.transData.inverted().transform((x, y))))
        if not fits and not self._warned:
            logging.getLogger(__name__).warning(
                "Linear label space is insufficient; some labels may still overlap. "
                "All labels, font sizes and figure dimensions have been preserved.")
            self._warned = True
        self.stale = False

def get_GC(seq):
    try:
        return round((seq.count("G") + seq.count("C")) / (seq.count("A") + seq.count("T") + seq.count("G") + seq.count("C"))*100, 2)
    except ZeroDivisionError:
        return 0 

def _circos_gap_position(features):
    """Return the original linear ends in the rotated coordinate system."""
    if features[0].topology != "linear":
        return None
    length = len(features[0].location)
    return next((int(f.location.end) - 1 for f in features[1:] if f.type == "Gap"), length)


def _circos_segments(start, end, scale_factor, gap_position):
    """Map sequence intervals to arcs without crossing the 18-degree break."""
    bounds = [start, end]
    if gap_position is not None and start < gap_position < end:
        bounds.insert(1, gap_position)
    for left, right in zip(bounds, bounds[1:]):
        offset = 0.1 * math.pi if gap_position is not None and left >= gap_position else 0
        width = (right - left) * scale_factor
        theta = ((left + right) / 2 + 1) * scale_factor + offset
        yield left, right, theta, width


def get_GC_bar_param(features, bin=50, step=50, scale_factor=None):
    if isinstance(bin, bool) or not isinstance(bin, int) or bin <= 0:
        raise ValueError("GC bin must be a positive integer.")
    if isinstance(step, bool) or not isinstance(step, int) or step <= 0:
        raise ValueError("GC step must be a positive integer.")
    x, y, w = [], [], []
    sequence = features[0].mtgenome
    if scale_factor is None:
        angle = 1.9 * math.pi if features[0].topology == "linear" else 2 * math.pi
        scale_factor = angle / (len(sequence) + 1)
    gap_position = _circos_gap_position(features)
    for start in range(0, len(sequence), step):
        end = min(start + bin, len(sequence))
        for left, right, theta, width in _circos_segments(start, end, scale_factor, gap_position):
            x.append(theta)
            w.append(width)
            y.append(get_GC(sequence[left:right]) / 100)
    return x, y, w


def stat_features(features):
    counts = {"tRNA": 0, "rRNA": 0, "CDS": 0}
    seen = set()
    for feature in features:
        if feature.type not in counts:
            continue
        key = feature_key(feature)
        if key not in seen:
            counts[feature.type] += 1
            seen.add(key)
    return counts["tRNA"], counts["rRNA"], counts["CDS"]

def draw_circos_MT(file,
                   output=None,
                   abbr=False,
                   isfilename2species=False,
                   colors=None,
                   radius=25,
                   show_gene_label = True,
                   gene_label_size=7,
                   show_info=True,
                   info_fontsize=15,
                   show_legend=True,
                   legend_size=6,
                   legend_postion=None,
                   show_GC_circos=True,
                   GC_circos_height = 0.3,
                   GC_circos_color = 'grey',
                   GC_circos_bin = 50,
                   GC_circos_step = 50,
                   GC_radius=15,
                   start=None,
                   axes=None,
                   direction=-1,
                   figsize=(10,10),
                   tidyname=False,
                   add_id = False,
                   dpi = 300,
                   remove_NCR = False,
                   default_topology="circular",
                   force_reoriented=False,
                   gene_label_position="outer",
                   show_label_lines=True,
                   avoid_label_overlap=True,
                   label_gap=None,
                  ):
    """
    Descripton:
        Draw a mitochondrial circos.
        
    Parameters：
        file: {str} a genbankfile or NCBI accession ID.
        output: {str} a path of figure save.
        abbr: {bool} whether to abbreviate species names.
        isfilename2species: {bool} whether filename convert to species.
        colors: {str, dict} themes such as, Chen, Tan, ogdraw, mitofish,
                            mitofish1, mitoz,  gggenes, chloroplot, grey, igv.
        radius: {int} radius of the circle.
        show_gene_label: {bool} show gene label.
        gene_label_size: {int} gene label fontsize.
        gene_label_position: {"outer", "inner", "strand"} label placement; default "outer".
                             "strand" puts positive-strand labels outside and negative inside.
        label_gap: {float, None} radial label spacing in points; None selects 18 with connectors, 2 without.
        show_label_lines: {bool} draw connectors; otherwise labels sit next to gene edges. Default True.
        avoid_label_overlap: {bool} spread connected labels along the circle, preserving
                             their order, text, font size and figure size. Default True.
        show_info: {bool} show species name, GC context, genome length, and gene count information.
        info_fontsize: {int} information fontsize.
        show_legend: {bool} show fig legend.
        legend_size: {int} legend size.
        legend_postion: {tuple} such as (x, y), x=0-1, y=0-1.
        show_GC_circos: {bool} show GC circos.
        GC_circos_height {0-1} height of GC_circos.
        GC_circos_color {color} color of GC_circos.
        GC_circos_step {int} step of GC_circos (bp).
        GC_circos_bin {int} bin of GC_circos (bp).
        GC_radius {int} radius of the GC circle.
        start: {None, str} initial feature, such as, ND1, ND2, ND3, ND4, ND4L, ND5, ND6,
                     COX1, COX2, COX3, ATPase6, ATPase8, Cytb, tRNA-His, tRNA-Pro,
                     tRNA-Thr, tRNA-Trp, tRNA-Met, tRNA-Asp, tRNA-Ala, tRNA-Gln,
                     tRNA-Ile, tRNA-Arg, tRNA-Tyr, tRNA-Phe, tRNA-Lys, tRNA-Gly,
                     tRNA-Asn, tRNA-Leu, tRNA-Glu, tRNA-Val, tRNA-Cys, tRNA-Ser,
                     12S rRNA, 16S rRNA, D-loop. default=None.
        axes: {matplotlib.projections.polar.PolarAxes}
        figsize: {tuple} fig of size.
        direction: {1, -1} clockwise: -1, anticlockwise: 1
        tidyname: {bool} tidy gene name.
        add_id: {bool} Species add to accession id from NCBI.
        dpi: {int} dpi value. the resolution in dots per inch.
        remove_NCR {bool}: Do not display D-loop; this may be useful for comparing a mix of genbank with and without NCR annotation.
        force_reoriented: {bool} allow rotation of linear genomes at start; preserve their break.
        default_topology: {str} topology to use when the input record does not declare one.
    """
    gene_label_position = _label_position(gene_label_position)
    label_gap = _validate_label_gap((18 if show_label_lines else 2) if label_gap is None else label_gap)
    if isinstance(GC_circos_bin, bool) or not isinstance(GC_circos_bin, int) or GC_circos_bin <= 0:
        raise ValueError("GC bin must be a positive integer.")
    if isinstance(GC_circos_step, bool) or not isinstance(GC_circos_step, int) or GC_circos_step <= 0:
        raise ValueError("GC step must be a positive integer.")

    add_other_genes = False
    if axes==None:
        fig, ax = plt.subplots(1,1, subplot_kw={'projection':'polar'}, figsize=figsize)
    else:
        ax = axes
        fig = ax.figure
    
    ax.set_theta_zero_location('N')
    #ax.set_theta_offset(offset)
    ax.set_theta_direction(direction)
    ax.grid(False)
    ax.set_frame_on(False)
    ax.set_yticklabels([])
    ax.set_xticklabels([])
    
    features = get_features(file, abbr=abbr, isfilename2species=isfilename2species,
                            colors=colors, start=start, force_reoriented=force_reoriented,
                            default_topology=default_topology)
    if remove_NCR:
        features = [feature for feature in features if feature.name != "D-loop"]
    add_other_genes = is_othergenes(features)
    gene_legend = feature_colour_legend(colors, [features])
    try:
        #str(features[0].mtgenome)  # UndefinedSequenceError
        GC = get_GC(features[0].mtgenome)
        genome_length = len(features[0].mtgenome)
        tRNA_count, rRNA_count, PCG_count = stat_features(features)
        if add_id:
            info = features[0].accession +"; " + features[0].name+f"\n{genome_length} bp\nGC: {GC}%\n{PCG_count} PCGs; {rRNA_count} rRNAs; {tRNA_count} tRNAs"
        else:
            info = features[0].name+f"\n{genome_length} bp\nGC: {GC}%\n{PCG_count} PCGs; {rRNA_count} rRNAs; {tRNA_count} tRNAs"
    except (UndefinedSequenceError, AttributeError, TypeError):
        #show_info = False
        show_GC_circos = False
        logger = logging.getLogger(__name__) 
        logger.setLevel(logging.DEBUG)
        logger.warning("%s Sequence content is undefined.", features[0].file)
        tRNA_count, rRNA_count, PCG_count = stat_features(features)
        if add_id:
            info = features[0].accession +"; " + features[0].name+f"\n{PCG_count} PCGs; {rRNA_count} rRNAs; {tRNA_count} tRNAs"
        else:
            info = features[0].name+f"\n{PCG_count} PCGs; {rRNA_count} rRNAs; {tRNA_count} tRNAs"
        
    if show_info:            
        #GC = get_GC(features[0].mtgenome)
        #genome_length = len(features[0].mtgenome)
        ax.text(0.5, 0.5, s=info,
                fontsize=info_fontsize, style='italic', va='center', ha='center')
                
    if tidyname:
        for i, f in enumerate(features):
            features[i].name = FullName2AbbrName.get(f.name, f.name)
    
    
    gap_position = _circos_gap_position(features)
    length = int(features[0].location.end)
    angle = 1.9 * math.pi if gap_position is not None else 2 * math.pi
    scale_factor = angle / (length + 1)
    ax.set_thetamin(0)
    ax.set_thetamax(342 if gap_position == length else 360)

    circular_labels = []
    for feature in features[1:]:
        # Gap is an empty arc, never a gene bar or a feature label.
        if feature.type == "Gap" or feature.location.strand not in (1, -1):
            continue
        for _, _, theta, width in _circos_segments(
                int(feature.location.start), int(feature.location.end), scale_factor, gap_position):
            positive = feature.location.strand == 1
            bottom = radius - 5 if positive else radius - 6
            ax.bar(theta, 1, width=width, bottom=bottom, color=feature.color,
                   label=feature.name, linewidth=0.5, edgecolor='black')
            if show_gene_label:
                inside = gene_label_position == "inner" or (gene_label_position == "strand" and not positive)
                edge = bottom if inside else bottom + 1
                # Offset in typographic points, so no-line labels stay next to
                # their own gene even when radius, figure size or DPI changes.
                screen_angle = math.pi / 2 + direction * theta
                side = -1 if inside else 1
                distance = label_gap
                offset = (side * distance * math.cos(screen_angle),
                          side * distance * math.sin(screen_angle))
                rightward = math.cos(screen_angle) >= 0
                align = "left" if rightward != inside else "right"
                label = ax.annotate(feature.name, xy=(theta, edge), xytext=offset,
                            textcoords="offset points",
                            arrowprops=dict(arrowstyle="-", connectionstyle="arc3") if show_label_lines else None,
                            horizontalalignment=align, verticalalignment='center',
                            fontsize=gene_label_size, rotation=rotation_text(theta, direction),
                            rotation_mode="anchor")
                circular_labels.append((label, inside))

    # Draw the backbone once, leaving the same break as the genes and GC ring.
    arcs = [(0, 2 * math.pi)]
    if gap_position is not None:
        gap_start = (gap_position + 1) * scale_factor
        arcs = [(0, gap_start), (gap_start + 0.1 * math.pi, 2 * math.pi)]
    for left, right in arcs:
        if right - left <= 1e-12:
            continue
        points = [left + (right - left) * i / 360 for i in range(361)]
        ax.plot(points, [radius - 5] * len(points), c='black')

    legend_elements = gene_legend
    has_cp = features[0].organelle == "chloroplast"
    ncol = (legend_columns(legend_elements, ax, legend_size, max_rows=6) if has_cp else
            (4 if isinstance(colors, dict) or isinstance(colors, str) and colors.upper() == "IGV" else 1))
    legend_location = "upper center" if has_cp else "center"
    if legend_postion is None:
        legend_postion = (0.5, -0.18) if has_cp else (1, -0.1)

    if show_legend:
        ax.legend(handles=legend_elements,
                  loc=legend_location,
                  bbox_to_anchor=legend_postion, 
                  ncol=ncol,
                  #frameon=False,
                  #shadow=False, 
                  prop={'size': legend_size},
                  title='')
    
    if show_GC_circos:
        #('label_position', 'show_label_lines')
        x,y,w = get_GC_bar_param(features, step=GC_circos_step, bin=GC_circos_bin, scale_factor=scale_factor)
        ax.bar(x, [i*10 *GC_circos_height for i in y], width=w, bottom=GC_radius, color=GC_circos_color, linewidth=0, edgecolor='black')

    if avoid_label_overlap and show_label_lines and circular_labels:
        ax.add_artist(_CircularLabelLayout(circular_labels, direction, label_gap))

    if output!=None:
        fig.savefig(output, bbox_inches='tight', dpi=dpi)
    
    if axes==None:
        return fig, ax
    return ax
 
def _get_mt_rect_ax(ax, features, show_info=True, info_fontsize=10, show_gene_label=True, gene_label_size=5, add_id=False, force_reoriented=False, species_label_size=10, species_label_color='black', gene_label_color='black', gene_label_position="outer", show_label_lines=False, avoid_label_overlap=False, label_gap=None):
    height = 0.2     # gene width
    linewidth = 0.03 # genome width
    _staus_brake_tmp = False
    _staus_brake = False
    box_width = 200
    position = _label_position(gene_label_position)
    label_gap = _validate_label_gap((6 if show_label_lines else 2) if label_gap is None else label_gap)
    labels = []
    
    for index, feature in enumerate(features):
        start = int(feature.location.start)
        end = int(feature.location.end)
        if _staus_brake_tmp:
            start += box_width
            end += box_width
            
        if feature.type == 'source':
            rect = plt.Rectangle(xy=(0, 0.45), width=end, height=linewidth,  color=feature.color)
            species = feature.name
            genome_length = int(feature.location.end)
            
        elif feature.location.strand == 1:
            rect = plt.Rectangle(xy=(start, 0.45+linewidth), 
                                 width=end-start, 
                                 height=height, 
                                 facecolor=feature.color,
                                 edgecolor='black')
            
        elif feature.location.strand == -1:
            rect = plt.Rectangle(xy=(start, 0.25), 
                                 width=end-start,
                                 height=height, 
                                 facecolor=feature.color,
                                 edgecolor='black')
        else:
            _staus_brake = True
            _staus_brake_tmp = True
            x = end
            line = collections.LineCollection([[(x+(box_width/6), 0.25), (x+(box_width/2), 0.65)],
                                               [(x+(box_width/2), 0.25), (x+(box_width*5/6), 0.65)]],
                                              color=["black", "black"])
            ax.add_collection(line)
            if features[-1].name != "Gap":
                rect1 = plt.Rectangle(xy=(genome_length, 0.45), width=box_width, height=linewidth, color='black')
                rect2 = plt.Rectangle(xy=(x+7, 0.42), width=box_width-16, height=linewidth+0.05, edgecolor=None, facecolor='white', linewidth=0)
                ax.add_patch(rect1)
                ax.add_patch(rect2)
            # A gap is represented by the break marks above, not a gene
            # rectangle.  Continuing also prevents re-adding the previous
            # feature's rectangle via ``ax.add_patch(rect)`` below.
            continue
            
        ax.add_patch(rect)
        if show_gene_label and feature.type != "source":
            above = position == "outer" or (position == "strand" and feature.location.strand == 1)
            x = (start + end) / 2
            edge = rect.get_y() + rect.get_height() if above else rect.get_y()
            # A shared rail keeps all text above or below the entire gene row,
            # including genes on the opposite strand, and clear of connectors.
            rail = 0.45 + linewidth + height if above else 0.25
            label = ax.annotate(
                feature.name, xy=(x, edge), xytext=(x, rail + (0.05 if above else -0.05)),
                textcoords="data", rotation=90, fontsize=gene_label_size, color=gene_label_color,
                ha="center", va="bottom" if above else "top", annotation_clip=False,
                arrowprops=dict(arrowstyle="-", color=gene_label_color,
                                relpos=(0.5, 0) if above else (0.5, 1)) if show_label_lines else None)
            labels.append((label, above, rail))

    if labels:
        ax.add_artist(_LinearLabelLayout(labels, show_label_lines, avoid_label_overlap, label_gap))
        
    ax.get_xaxis().set_visible(False)
    ax.get_yaxis().set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    
    if add_id:
        ax.text(-100, 0.5, s=species+" "+features[0].accession, ha='right', style='italic', fontsize=species_label_size, color=species_label_color)
    else:
        ax.text(-100, 0.5, s=species, ha='right', style='italic', fontsize=species_label_size, color=species_label_color)
        
    if show_info:
        if _staus_brake_tmp:
            ax.text(genome_length + genome_length * 0.01 + box_width, 0.55, s="+", ha='center', weight='bold', fontsize=info_fontsize)
            ax.text(genome_length + genome_length * 0.01 + box_width, 0.25, s="-", ha='center', weight='bold', fontsize=info_fontsize)
            ax.text(genome_length + genome_length * 0.02 + box_width, 0.47, s=str(genome_length)+'bp', ha='left', fontsize=info_fontsize)
        else:
            ax.text(genome_length + genome_length * 0.01, 0.55, s="+", ha='center', weight='bold', fontsize=info_fontsize)
            ax.text(genome_length + genome_length * 0.01, 0.25, s="-", ha='center', weight='bold', fontsize=info_fontsize)
            ax.text(genome_length + genome_length * 0.02, 0.47, s=str(genome_length)+'bp', ha='left', fontsize=info_fontsize)
    return _staus_brake

def is_othergenes(features):
    res = False
    for feature in features[1:]:
        if feature.name not in ['ND1', 'ND2', 'ND3', 'ND4L', 'ND4', 'ND5', 'ND6',
     'COX1', 'COX2', 'COX3', 'ATPase6', 'ATPase8', 'Cytb', 'tRNA-His',
     'tRNA-Pro', 'tRNA-Thr', 'tRNA-Trp', 'tRNA-Met', 'tRNA-Asp',
     'tRNA-Ala', 'tRNA-Gln', 'tRNA-Ile', 'tRNA-Arg', 'tRNA-Tyr', 
     'tRNA-Phe', 'tRNA-Lys', 'tRNA-Gly', 'tRNA-Asn', 'tRNA-Leu',
     'tRNA-Glu', 'tRNA-Val', 'tRNA-Cys', 'tRNA-Ser', '12S rRNA',
     '16S rRNA', 'D-loop', 'Gap']:
            #print(feature.name)
            res = True
    return res

def draw_linear_MT(files,
                   output=None,
                   abbr=False,
                   isfilename2species=False,
                   colors=None,
                   show_gene_label = True,
                   gene_label_size=5,
                   gene_label_color='black',
                   species_label_size=10,
                   species_label_color='black',
                   show_info=True,
                   info_fontsize=10,
                   show_legend=True,
                   legend_size=10,
                   legend_postion=None,
                   start=None,
                   show_xaxis=True,
                   xaxisfontsize=10, 
                   hspace=0.5,
                   subplot_height_cex=1.5,
                   tidyname=False,
                   add_id = False,
                   dpi = 300,
                   force_reoriented=False,
                   remove_NCR = False,
                   default_topology="circular",
                   gene_label_position="strand",
                   show_label_lines=False,
                   avoid_label_overlap=False,
                   label_gap=None,
                  ):
    
    """
    Descripton:
        The order of mitochondrial genes, arranged in proportion to their size.
    
    Parameters：
        files: {str, list, tuple} one or more genbankfile or NCBI accession ID.
        output: {str} a path of fig save.
        abbr: {bool} whether to abbreviate species names.
        isfilename2species: {bool} whether filename convert to species.
        colors: {str, dict} themes such as, Chen, Tan, ogdraw, mitofish,
                            mitofish1, mitoz,  gggenes, chloroplot, grey, igv.

        show_gene_label: {bool} show gene label.
        gene_label_size: {int} gene label size.
        gene_label_color: {str} gene label color.
        gene_label_position: {"outer", "inner", "strand"} all labels above, all below,
                             or positive above / negative below. Default "strand".
        label_gap: {float, None} vertical label spacing in points; None selects 6 with connectors, 2 without.
        show_label_lines: {bool} connect labels to their genes; default False.
        avoid_label_overlap: {bool} spread connected labels horizontally, retaining order,
                             text, font size and figure size; default False.
        species_label_size: {int} species name size.
        species_label_color: {str} species name color.
        show_info: {bool} show genome length, and strand.
        info_fontsize: {int} information fontsize.
        show_legend: {bool} show fig legend.
        legend_size: {int} legend size.
        legend_postion: {tuple} such as (x, y), x=0-1, y=0-1.
        start: {None, str} initial feature, such as, ND1, ND2, ND3, ND4, ND4L, ND5, ND6,
                     COX1, COX2, COX3, ATPase6, ATPase8, Cytb, tRNA-His, tRNA-Pro,
                     tRNA-Thr, tRNA-Trp, tRNA-Met, tRNA-Asp, tRNA-Ala, tRNA-Gln,
                     tRNA-Ile, tRNA-Arg, tRNA-Tyr, tRNA-Phe, tRNA-Lys, tRNA-Gly,
                     tRNA-Asn, tRNA-Leu, tRNA-Glu, tRNA-Val, tRNA-Cys, tRNA-Ser,
                     12S rRNA, 16S rRNA, D-loop. default=None.
        show_xaxis: {bool} show x-axis.
        xaxisfontsize: {int} x-axis trick label fontsize.
        hspace: {0-1} spacing between subplots.
        subplot_height_cex: {float} a factors that control subplot scaling.
        tidyname: {bool} tidy gene name.
        add_id: {bool} Species add to accession id from NCBI.
        dpi: {int} dpi value. the resolution in dots per inch.
        force_reoriented: {bool} rotate linear genomes when start is set; default=False.
        remove_NCR {bool}: Do not display D-loop; this may be useful for comparing a mix of genbank with and without NCR annotation.
        default_topology: {str} topology to use when the input record does not declare one.
    """    
    
    gene_label_position = _label_position(gene_label_position)
    label_gap = _validate_label_gap((6 if show_label_lines else 2) if label_gap is None else label_gap)
    add_other_genes = False
    
    if not (isinstance(files, list)) and (not isinstance(files, tuple)):
        files = [files]
    if not files:
        raise ValueError("at least one input file is required")
    
    genome_max_length = 0
    genomes = []
    gene_legend = []
    for file in files:
        features = get_features(file, abbr=abbr, isfilename2species=isfilename2species,
                                colors=colors, start=start,
                                force_reoriented=force_reoriented,
                                default_topology=default_topology)
        if remove_NCR:
            features = [feature for feature in features if feature.name != "D-loop"]
        
        add_other_genes = add_other_genes or is_othergenes(features)
        gene_legend.extend(feature_colour_legend(colors, [features]))
        if tidyname:
            for i, f in enumerate(features):
                features[i].name = FullName2AbbrName.get(f.name, f.name)
        genomes.append(features)
        if genome_max_length < len(features[0].location):
            genome_max_length = len(features[0].location)
            
    if show_xaxis:
        fig, ax= plt.subplots(len(genomes)+1, 1, figsize=(20, len(genomes)*subplot_height_cex), sharex=True, sharey=True)
    else:
        fig, ax= plt.subplots(len(genomes), 1, figsize=(20, len(genomes)*subplot_height_cex), sharex=True, sharey=True)
        
    plt.subplots_adjust(hspace=hspace)

    _staus_brake = False
    if show_xaxis == False and len(genomes) == 1:
        for i, features in enumerate(genomes):
            _staus_brake = _get_mt_rect_ax(ax=ax, features=features, show_info=show_info,
                           info_fontsize=info_fontsize, show_gene_label=show_gene_label, 
                           gene_label_size=gene_label_size, gene_label_color=gene_label_color, add_id=add_id,force_reoriented=force_reoriented, species_label_size=species_label_size, species_label_color=species_label_color,
                           gene_label_position=gene_label_position, show_label_lines=show_label_lines,
                           avoid_label_overlap=avoid_label_overlap, label_gap=label_gap) or _staus_brake
    else:
        for i, features in enumerate(genomes):
            _staus_brake = _get_mt_rect_ax(ax=ax[i], features=features, show_info=show_info,
                            info_fontsize=info_fontsize, show_gene_label=show_gene_label,
                            gene_label_size=gene_label_size, gene_label_color=gene_label_color, add_id=add_id,force_reoriented=force_reoriented, species_label_size=species_label_size, species_label_color=species_label_color,
                            gene_label_position=gene_label_position, show_label_lines=show_label_lines,
                            avoid_label_overlap=avoid_label_overlap, label_gap=label_gap) or _staus_brake
        
    # Patch artists update dataLim but do not automatically expand view limits.
    # Compute the same coordinate range even when the tick row is hidden.
    has_cp = any(features[0].organelle == "chloroplast" for features in genomes)
    if has_cp:
        step = linear_tick_step(genome_max_length)
        upper = math.ceil(genome_max_length / step) * step
        ticks = list(range(0, upper + step, step))
    else:
        ticks = list(range(0, genome_max_length + 2000, 1000))
    if show_xaxis:
        ax[-1].get_yaxis().set_visible(False)
        ax[-1].spines['left'].set_visible(False)
        ax[-1].spines['right'].set_visible(False)
        ax[-1].spines['bottom'].set_visible(False)
        ax[-1].set_xticks(ticks, labels=ticks, **{"fontsize": xaxisfontsize})
        ax[-1].tick_params(top=True, labeltop=True, bottom=False, labelbottom=False, direction='in', pad=-20)

    genome_axes = fig.axes[:len(genomes)]
    # Include the extra space used by linear-genome break marks as well as genes.
    right = max(1, ticks[-1], *(axis.dataLim.xmax for axis in genome_axes))
    genome_axes[0].set_xlim(0, right)
    
    legend_elements = unique_legend(gene_legend)

    if show_legend:
        if _staus_brake:
            legend_elements = [Line2D([0], [0], color='black',marker='>', markersize=legend_size, 
                                      linestyle='-', linewidth=0, markerfacecolor='white', 
                                      markeredgecolor='white', label="// Break"
                                     )
                              ] + legend_elements
            
        has_cp = any(features[0].organelle == "chloroplast" for features in genomes)
        legend_location = "upper center" if has_cp else "upper right"
        if legend_postion is None:
            legend_postion = (0.5, -0.18) if has_cp else (1, 0.5)
        legend_ax = ax if not show_xaxis and len(genomes) == 1 else ax[-1]
        legend_ax.legend(handles=legend_elements,
                      loc=legend_location,
                      bbox_to_anchor=legend_postion, 
                      ncol=legend_columns(legend_elements, legend_ax, legend_size) if has_cp else 12,
                      #frameon=False,
                      #shadow=False,
                      prop={'size': legend_size},
                      title='')
    
    if output!=None:
        fig.savefig(output, bbox_inches='tight', dpi=dpi)    
    return fig, ax
    
def get_box_param(genename):
    head_length=0.0025
    if genename in ["F","V","L","I","Q","M","W","A","N","C","Y","S","D","K","G","R","H","S","L","E","T","P"]:
        tail_length = 0.005
        text_offset = tail_length/2.5
        
    elif genename in ["ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6"]:
        tail_length = 0.008
        if genename=="ND4L":
            text_offset = tail_length/8
        else:
            text_offset = tail_length/6
        
    elif genename in ["12S", "16S"]:
        tail_length = 0.005
        text_offset = tail_length/6
    elif genename in ['COX1','COX2','COX3']:
        tail_length = 0.008
        text_offset = tail_length/8
    elif genename in ["ATP6", "ATP8"]:
        tail_length = 0.008
        text_offset = tail_length/6
    elif genename == "NCR":
        tail_length = 0.007
        text_offset = tail_length/6
    elif genename == "Cytb":
        tail_length = 0.008
        text_offset = tail_length/5
    elif genename == 'Gap':
        tail_length = 0.005
        text_offset = tail_length/6
    else:
        tail_length = 0.015
        text_offset = tail_length/4
    box_width = head_length + tail_length
    return head_length, tail_length, box_width, text_offset
    
    
def remove_join(features):
    return collapse_drawing_parts(features)
    

def draw_linear_MT_nonproportional(files,
                                   output=None,
                                   abbr=False,
                                   isfilename2species=False,
                                   colors=None,
                                   gene_label_size=9, 
                                   gene_label_color="black",
                                   show_legend=True,
                                   legend_size=8,
                                   legend_postion=None,
                                   start=None,
                                   height=0.6,
                                   species_label_size=10,
                                   species_label_color="black",
                                   axes=None,
                                   add_id = False,
                                   dpi = 300,
                                   force_reoriented=False,
                                   remove_NCR = False,
                                   default_topology="circular",
                                   show_gene_label=True,
                                  ):
    """
    Descripton:
        The order of mitochondrial genes is not depicted in proportion to their gene size.
    
    Parameters：
        files: {str, list, tuple} one or more genbankfile or NCBI accession ID.
        output: {str} a path of fig save.
        abbr: {bool} whether to abbreviate species names.
        isfilename2species: {bool} whether filename convert to species.
        colors: {str, dict} themes such as, Chen, Tan, ogdraw, mitofish,
                            mitofish1, mitoz,  gggenes, chloroplot, grey, igv.
        show_gene_label: {bool} whether to draw gene labels.
        gene_label_size: {int} gene label size.
        gene_label_color: {str} gene label color.
        species_label_size: {int} species name size.
        species_label_color: {str} species name color.
        show_legend: {bool} show fig legend.
        legend_size: {int} legend size.
        legend_postion: {tuple} such as (x, y), x=0-1, y=0-1.
        start: {None, str} initial feature, such as, ND1, ND2, ND3, ND4, ND4L, ND5, ND6,
                     COX1, COX2, COX3, ATPase6, ATPase8, Cytb, tRNA-His, tRNA-Pro,
                     tRNA-Thr, tRNA-Trp, tRNA-Met, tRNA-Asp, tRNA-Ala, tRNA-Gln,
                     tRNA-Ile, tRNA-Arg, tRNA-Tyr, tRNA-Phe, tRNA-Lys, tRNA-Gly,
                     tRNA-Asn, tRNA-Leu, tRNA-Glu, tRNA-Val, tRNA-Cys, tRNA-Ser,
                     12S rRNA, 16S rRNA, D-loop. default=None.
        height: {0-1} box height.
        axes: {matplotlib.projections.polar.PolarAxes}
        add_id: {bool} Species add to accession id from NCBI.
        dpi: {int} dpi value. the resolution in dots per inch.
        force_reoriented: {bool} force-reoriendted linear mtgenome.
        remove_NCR {bool}: Do not display D-loop; this may be useful for comparing a mix of genbank with and without NCR annotation.
        default_topology: {str} topology to use when the input record does not declare one.
    """
    add_other_genes = False
    if not (isinstance(files, list)) and (not isinstance(files, tuple)):
        files = [files]
    if not files:
        raise ValueError("at least one input file is required")
    
    genomes = []
    for file in reversed(files):
        features = get_features(file, abbr=abbr, isfilename2species=isfilename2species,
                                colors=colors, start=start,
                                force_reoriented=force_reoriented,
                                default_topology=default_topology)
        if remove_NCR:
            features = [feature for feature in features if feature.name != "D-loop"]
        features = remove_join(features)
        genomes.append(features)
        add_other_genes = add_other_genes or is_othergenes(features)
    
    gene_legend = feature_colour_legend(colors, genomes)

    if axes == None:
        fig, ax= plt.subplots(1, 1, figsize=(20, len(genomes)/2))
    else:
        ax = axes
        fig = ax.figure
    ax.set_ylim(0,len(genomes))
    
    x_bounds = []
    ys = []
    ss = []
    _staus_brake = False
    for y, features in enumerate(genomes):
        for i, f in enumerate(features):
            features[i].name = FullName2AbbrName.get(f.name, f.name)
            
        if len(features) > 1 and features[1].location.strand == -1:
            x = get_box_param(features[1].name)[2]+0
        else:
            x=0
            
        ys.append(y+0.5)
        if add_id:
            ss.append(features[0].name+ " " + features[0].accession)
        else:
            ss.append(features[0].name)
            
        for i, feature in enumerate(features[1:]):
            head_length, tail_length, box_width, text_offset= get_box_param(feature.name)
            arrow = None
            
            if feature.location.strand == 1:
                arrow = FancyArrow(x, y+0.5, tail_length, 0, width=height, fc=feature.color, ec='black', head_width=height, head_length=head_length)
                if show_gene_label:
                    ax.text(x+text_offset, y+0.5, feature.name, size=gene_label_size, color=gene_label_color, ha="left", va="center",clip_on=False, clip_path=None)
                
                if i+1 < len(features[1:]):
                    if features[1:][i+1].location.strand == -1:
                        x += get_box_param(features[1:][i+1].name)[2] + get_box_param(features[1:][i].name)[2]
                    else:
                        x += get_box_param(features[1:][i].name)[2]
            elif feature.location.strand == -1:
                arrow = FancyArrow(x, y+0.5, -tail_length, 0, width=height, fc=feature.color, ec='black', head_width=height, head_length=head_length)
                if show_gene_label:
                    ax.text(x-text_offset, y+0.5, feature.name, size=gene_label_size, color=gene_label_color, ha="right", va="center", clip_on=False, clip_path=None)
                if i+1 < len(features[1:]):
                    if features[1:][i+1].location.strand == -1:
                        x +=  get_box_param(features[1:][i+1].name)[2]
            else:
                _staus_brake = True
                line = collections.LineCollection([[(x+box_width/6, y+0.2), (x+box_width/2, y+0.8)],
                                                   [(x+box_width/2, y+0.2), (x+box_width*5/6, y+0.8)]],
                                                  color=["black", "black"])
                ax.add_collection(line)
                x_bounds.extend(float(point[0]) for segment in line.get_segments()
                                for point in segment)
                
                if i+1 < len(features[1:]):
                    if features[1:][i+1].location.strand == -1:
                        x += get_box_param(features[1:][i+1].name)[2] + get_box_param(features[1:][i].name)[2]
                    else:
                        x += get_box_param(features[1:][i+1].name)[2]
            
            if arrow is not None:
                ax.add_patch(arrow)
                arrow_x = arrow.get_xy()[:, 0]
                x_bounds.extend((float(arrow_x.min()), float(arrow_x.max())))

    # Include arrow heads and break markers, including the final feature.
    # The placement cursor alone does not cover their full visible width.
    
    xmin, xmax = min(x_bounds, default=0), max(x_bounds, default=1)
    padding = (xmax - xmin or 1) * 0.01
    ax.set_xlim(xmin - padding, xmax + padding)
    
    ax.get_xaxis().set_visible(False)
    #ax.get_yaxis().set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    ax.yaxis.set_ticks_position('none')
    ax.set_yticks(ys)
    ax.set_yticklabels(ss, fontdict={'fontsize':species_label_size, 'fontstyle':'italic', 'color':species_label_color})
    
    if show_legend:
        if _staus_brake:
            legend_elements = [Line2D([0], [0], color='black',marker='>', markersize=legend_size, 
                                      linestyle='-', linewidth=0, markerfacecolor='white', 
                                      markeredgecolor='white', label="// Break"
                                     ),            
                               Line2D([0], [0], color='black',marker='>', markersize=legend_size, 
                                      linestyle='-', linewidth=0, markerfacecolor='white', 
                                      markeredgecolor='black', label="Forward"
                                     ),
                               Line2D([0], [0], color='black',marker='<', markersize=legend_size, 
                                      linestyle='-', linewidth=0, markerfacecolor='white', 
                                      markeredgecolor='black', label="Reverse"
                                     )
                              ]
        else:
            legend_elements = [Line2D([0], [0], color='black',marker='>', markersize=legend_size, 
                                      linestyle='-', linewidth=0, markerfacecolor='white', 
                                      markeredgecolor='black', label="Forward"
                                     ),
                               Line2D([0], [0], color='black',marker='<', markersize=legend_size, 
                                      linestyle='-', linewidth=0, markerfacecolor='white', 
                                      markeredgecolor='black', label="Reverse"
                                     )
                              ]
        
        strands = {f.location.strand for genome in genomes for f in genome[1:] if f.type != "Gap"}
        legend_elements = [h for h in legend_elements if
                           (h.get_label() != "Forward" or 1 in strands) and
                           (h.get_label() != "Reverse" or -1 in strands)]
        legend_elements.extend(gene_legend)
        has_cp = any(features[0].organelle == "chloroplast" for features in genomes)
        legend_location = "upper center" if has_cp else "upper right"
        if legend_postion is None:
            legend_postion = (0.5, -0.12) if has_cp else (1, 0)
        ax.legend(handles=legend_elements,
                  loc=legend_location,
                  bbox_to_anchor=legend_postion, 
                  ncol=legend_columns(legend_elements, ax, legend_size) if has_cp else 12,
                  #frameon=False,
                  #shadow=False,
                  prop={'size': legend_size},
                  title='')
                  
    if output!=None:
        fig.savefig(output, bbox_inches='tight', dpi=dpi)
    if axes != None:
        return ax
    else:
        return fig, ax

def add_tag(axs=None, 
            by_row=True, 
            fontsize=20, 
            fontstyle='bold',
            fontpostiton=(-0.15, 1.1), 
            labels = ["A", "B", "C", "D", "E", "F",
                      "G", "H", "I", "J", "K", "L",
                      "M", "N", "O", "P", "Q", "R",
                      "S", "T", "U", "V", "W", "X",
                      "Y", "Z"]):
    """
    Descripton:
        Add tags to multiple axes.
        
    Parameters：
       axs: {array} a include axes array.
       by_row: {bool}
       fontsize {float}
       fontstyle: {str} font style. such as plain, bold, italic, bold.italic
       fontpostiton: {tuple} font postition.
       labels: a set labels, such as, ["A", "B", "C", ...], ["I", "II", "III", ...].
    
    """
    fontstyles = {"plain": ("normal", "normal"),
     "bold": ("bold", "normal"),
     "italic": ("normal", "italic"),
     "bold.italic": ("bold", "italic")
    }
    
    if axs is None:
        raise ValueError("axs must be a Matplotlib Axes object or an axes array.")

    # Matplotlib returns a scalar Axes for a 1-panel figure, and an ndarray
    # for multi-panel figures. Normalize both forms to a flat list.
    if hasattr(axs, "text") and not hasattr(axs, "shape"):
        axs_new = [axs]
    elif hasattr(axs, "shape"):
        axs_new = []
        if len(axs.shape) == 0:
            axs_new = [axs.item()]
        elif len(axs.shape) == 1:
            axs_new = list(axs)
        else:
            if by_row:
                for x in range(0, axs.shape[0]):
                    for y in range(0, axs.shape[1]):
                        axs_new.append(axs[(x, y)])
            else:
                for x in range(0, axs.shape[1]):
                    for y in range(0, axs.shape[0]):
                        axs_new.append(axs[(y, x)])
    elif isinstance(axs, (list, tuple)):
        axs_new = list(axs)
    else:
        raise TypeError("axs must be a Matplotlib Axes object or an axes array.")

    if len(labels) < len(axs_new):
        raise ValueError(f"labels must contain at least {len(axs_new)} entries (got {len(labels)}).")
    if not axs_new:
        raise ValueError("axs must contain at least one Matplotlib Axes object.")
    for n, ax in enumerate(axs_new):
        
        
        ax.text(*fontpostiton, labels[n], transform=ax.transAxes, fontsize=fontsize, 
                fontweight=fontstyles.get(fontstyle, ("bold", "normal"))[0],
                fontstyle=fontstyles.get(fontstyle, ("bold", "normal"))[1],
                verticalalignment='top')
    return ax
