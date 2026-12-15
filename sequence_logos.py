#!/usr/bin/env python3
"""Reproduce the six-site figure or plot one aligned nucleotide FASTA."""

import argparse
import csv
from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.transforms import Affine2D
import collections, math

mpl.rcParams.update(
    {"pdf.fonttype": 42, "svg.fonttype": "none", "font.family": "DejaVu Sans"}
)
colors = dict(A="#149455", C="#2364BD", G="#E59200", T="#D53F45")
paths = {b: TextPath((0, 0), b, prop=FontProperties(weight="bold")) for b in colors}
rows = "carnivoran1 carnivoran8 carnivoran4 carnivoran6 carnivoran3_dog carnivoran3_non-dog carnivoran5 EMAV-1 FBAV-1 carnivoran2 chiropteran1".split()
cols = [
    "NS1 donor",
    "NS1–NS2 acceptor",
    "NS2–3 donor",
    "NS3 acceptor",
    "VP1 donor",
    "VP1 acceptor",
]
files = [
    "NS1_donor_splice_site.fasta",
    "NS1_NS2_acceptor_splice_site.fasta",
    "NS2_NS3_donor_site.fasta",
    "NS3_acceptor_site.fasta",
    "VP1_donor_site.fasta",
    "VP1_acceptor_site.fasta",
]
widths = [11, 18, 12, 13, 16, 13]


def read_fasta(file):
    """Return records in input order and check alignment width."""
    records = []
    for block in file.read_text(encoding="utf-8-sig").strip().split(">"):
        if not block.strip():
            continue
        header, *lines = block.splitlines()
        seq = "".join("".join(lines).split()).upper()
        if not header.strip() or not seq or set(seq) - set("ACGTNRYSWKMBDHVX?.-"):
            raise ValueError(f"Invalid DNA FASTA record in {file}: {header}")
        records.append((header, seq))
    if len({len(s) for _, s in records}) != 1:
        raise ValueError(f"Empty or unaligned FASTA: {file}")
    return records


def stack(column):
    """Return (letter, height in bits) pairs from bottom to top."""
    valid = [b for b in column if b in colors]
    if not valid:
        return []
    p = {b: v / len(valid) for b, v in collections.Counter(valid).items()}
    bits = 2 + sum(v * math.log2(v) for v in p.values())
    return [(b, v * bits) for b, v in sorted(p.items(), key=lambda z: z[1])]


def group_data(data, out):
    with (data / "groups.csv").open(encoding="utf-8-sig", newline="") as f:
        assignments = list(csv.DictReader(f))
    lookup = {r["fasta_id"]: r for r in assignments}
    if len(lookup) != len(assignments):
        raise ValueError("Duplicate IDs in groups.csv")
    dirs = []
    for name, length in zip(files, widths, strict=True):
        folder = out / Path(name).stem
        dest = folder / "FASTA"
        dest.mkdir(parents=True, exist_ok=True)
        dirs.append(folder)
        grouped = {key: [] for key in rows}
        seen = set()
        for header, seq in read_fasta(data / name):
            key = header.split()[0].split(".")[0]
            if key in seen or key not in lookup or len(seq) != length:
                raise ValueError(f"Check sequence ID and width: {name}, {key}")
            seen.add(key)
            r = lookup[key]
            if not r["exclusion"]:
                grouped[r["subset"]].append(f">{header}\n{seq}\n")
        if (
            seen != set(lookup)
            or not all(grouped.values())
            or sum(map(len, grouped.values())) != 123
        ):
            raise ValueError(f"Unexpected group membership in {name}")
        for key, records in grouped.items():
            (dest / (key + ".fasta")).write_text("".join(records), encoding="utf-8")
    return dirs


def single(file, title, out):
    seq = [s for _, s in read_fasta(file)]
    length = len(seq[0])
    fig, ax = plt.subplots(figsize=(max(6, length * 0.43), 2.9))
    ax.set(
        xlim=(0.5, length + 0.5),
        ylim=(0, 2.025),
        xticks=range(1, length + 1),
        yticks=[0, 1, 2],
        xlabel="Alignment position",
        ylabel="bits",
    )
    ax.set_title(title, loc="left", fontweight="bold")
    ax.set_title(f"n = {len(seq)}", loc="right")
    ax.spines[["top", "right"]].set_visible(False)
    for i, col in enumerate(zip(*seq), 1):
        letters = stack(col)
        if not letters:
            ax.text(i, 0.08, "–", ha="center")
        bottom = 0
        for b, h in letters:
            path = paths[b]
            bb = path.get_extents()
            tr = (
                Affine2D()
                .translate(-bb.x0, -bb.y0)
                .scale(0.92 / bb.width, h / bb.height)
                .translate(i - 0.46, bottom)
            )
            ax.add_patch(
                PathPatch(path, transform=tr + ax.transData, fc=colors[b], lw=0)
            )
            bottom += h
    fig.tight_layout()
    for ext in ["png", "svg", "pdf"]:
        fig.savefig(out / (file.stem + "." + ext), dpi=600)
    plt.close(fig)


def composite(dirs, out):

    ink = "#182F46"
    gray = "#455C70"
    fig = plt.figure(figsize=(20, 11.46))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 2000), ylim=(94, 1240))
    ax.axis("off")

    def label(x, y, s, size=12, color=ink, bold=False, align="left", **kwargs):
        ax.text(
            x,
            y,
            s,
            ha=align,
            va="center",
            color=color,
            fontsize=size,
            weight="bold" if bold else "normal",
            **kwargs,
        )

    def line(x, y, x2, y2, c="#C7D3DD", lw=0.7):
        ax.plot([x, x2], [y, y2], color=c, lw=lw, zorder=1)

    label(29, 1194, "Amdoparvovirus splice sites", 23, bold=True)
    label(
        1970,
        1192,
        "123 isolates   /   11 subsets   /   6 sites",
        14,
        gray,
        align="right",
    )
    line(28, 1156, 1972, 1156, ink, 1.3)
    label(30, 1124, "Subset", 13, bold=True)
    label(251, 1124, "n", 13, bold=True, align="right")
    u = 18.6
    x = 298
    count = 0
    for j, (d, L, title) in enumerate(zip(dirs, widths, cols, strict=True)):
        w = L * u
        label(x + w / 2, 1124, title, 13, bold=True, align="center")
        for k in range(L):
            for y in (1088, 176):
                label(x + (k + 0.5) * u, y, str(k + 1), 8.6, gray, align="center")
        if j:
            line(x - 12, 1069, x - 12, 200)
        total = 0
        for i, r in enumerate(rows):
            y = 1006 - i * 81
            seq = [
                "".join(t.splitlines()[1:]).upper()
                for t in (d / "FASTA" / (r + ".fasta")).read_text().split(">")[1:]
            ]
            assert all(len(s) == L for s in seq)
            total += len(seq)
            count += 1
            if j == 0:
                if i % 2:
                    ax.add_patch(
                        Rectangle(
                            (22, y - 12), 1954, 81, fc="#F4F7FA", ec="none", zorder=-2
                        )
                    )
                label(30, y + 27, r.replace("_", " · "), 11.2, bold=True)
                label(251, y + 27, str(len(seq)), 11.3, gray, align="right")
                for tick in (0, 1, 2):
                    label(284, y + tick * 27, str(tick), 8.5, gray, align="right")
                line(290, y, 290, y + 54)
                for tick in (0, 1, 2):
                    line(286, y + tick * 27, 290, y + tick * 27, gray)
            line(x, y, x + w, y, "#93A8B9")
            line(x, y + 27, x + w, y + 27, "#DDE5EB", 0.45)
            for k, col in enumerate(zip(*seq)):
                letters = stack(col)
                xx = x + k * u
                if not letters:
                    label(xx + u / 2, y + 5, "–", 10, gray, align="center")
                    continue
                bottom = y
                for b, height in letters:
                    path = paths[b]
                    bb = path.get_extents()
                    h = 27 * height
                    tr = (
                        Affine2D()
                        .translate(-bb.x0, -bb.y0)
                        .scale(0.92 * u / bb.width, h / bb.height)
                        .translate(xx + 0.04 * u, bottom)
                    )
                    ax.add_patch(
                        PathPatch(
                            path,
                            transform=tr + ax.transData,
                            fc=colors[b],
                            lw=0,
                            zorder=2,
                        )
                    )
                    bottom += h
        assert total == 123
        start = [6, 6, 7, 6, 11, 6][j]
        ax.add_patch(
            Rectangle(
                (x + (start - 1) * u, 186),
                2 * u,
                886,
                fill=False,
                edgecolor="black",
                lw=1.48,
                linestyle=(0, (4, 2.7)),
                zorder=5,
            )
        )
        if j in (0, 3):
            ydog = 1006 - rows.index("carnivoran3_dog") * 81
            ax.add_patch(
                Rectangle(
                    (x - 5, ydog - 9),
                    w + 10,
                    72,
                    fill=False,
                    edgecolor="black",
                    lw=2.65,
                    zorder=6,
                )
            )
        x += w + 24
    assert count == 66
    label(266, 1088, "bits", 9, gray, align="center")
    line(28, 156, 1972, 156)
    label(
        1000,
        125,
        "Positions are alignment columns. Gaps and ambiguous bases are excluded. A dash marks an all-gap column.",
        10.6,
        gray,
        align="center",
    )
    for ext, dpi in [("png", 300), ("pdf", 300), ("svg", 300), ("preview.png", 63)]:
        fig.savefig(out / ("Splice_site_logos_framed." + ext), dpi=dpi)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data",
        type=Path,
        default=Path(__file__).resolve().parent / "data",
        help="Study FASTAs and groups.csv",
    )
    parser.add_argument(
        "--fasta",
        type=Path,
        help="Plot a single short DNA alignment instead of the study figure",
    )
    parser.add_argument("--title", help="Title for single-alignment mode")
    parser.add_argument(
        "--individual", action="store_true", help="Also render 66 individual logos"
    )
    parser.add_argument("-o", "--outdir", type=Path, default=Path("results"))
    args = parser.parse_args()
    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)
    if args.fasta:
        single(args.fasta, args.title or args.fasta.stem, out)
    else:
        dirs = group_data(args.data, out)
        composite(dirs, out)
        if args.individual:
            for d, title in zip(dirs, cols):
                for key in rows:
                    single(
                        d / "FASTA" / (key + ".fasta"),
                        title + " | " + key.replace("_", " "),
                        d,
                    )
    print("Saved outputs in", out.resolve())


if __name__ == "__main__":
    main()
