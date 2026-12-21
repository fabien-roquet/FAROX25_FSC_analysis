"""Compose analysis panels into manuscript-ready figure files."""

from __future__ import annotations

import shutil
from collections.abc import Sequence
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.pyplot as plt


def compose_panels(
    sources: Sequence[Path],
    destination: Path,
    *,
    labels: Sequence[str] | None = None,
    gap: float = 0.012,
    dpi: int = 300,
) -> Path:
    """Copy one panel or arrange several panels horizontally at equal height."""
    missing = [path for path in sources if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            "Cannot compose manuscript figure; missing panel(s): "
            + ", ".join(str(path) for path in missing)
        )

    destination.parent.mkdir(parents=True, exist_ok=True)
    if len(sources) == 1:
        shutil.copyfile(sources[0], destination)
        print(f"Saved manuscript figure: {destination}")
        return destination

    images = [mpimg.imread(path) for path in sources]
    aspect_ratios = [image.shape[1] / image.shape[0] for image in images]
    height_in = max(image.shape[0] for image in images) / dpi
    width_in = height_in * sum(aspect_ratios)
    figure, axes = plt.subplots(
        1,
        len(images),
        figsize=(width_in, height_in),
        gridspec_kw={"width_ratios": aspect_ratios, "wspace": gap},
    )
    if labels is None:
        labels = tuple(chr(ord("a") + index) for index in range(len(images)))

    for axis, image, label in zip(axes, images, labels, strict=True):
        axis.imshow(image)
        axis.set_axis_off()
        axis.text(
            0.018,
            0.982,
            f"({label})",
            transform=axis.transAxes,
            ha="left",
            va="top",
            fontsize=14,
            fontweight="bold",
            bbox={"boxstyle": "square,pad=0.18", "facecolor": "white", "edgecolor": "0.2"},
        )

    figure.subplots_adjust(left=0, right=1, bottom=0, top=1)
    figure.savefig(destination, dpi=dpi, bbox_inches="tight", pad_inches=0.02)
    plt.close(figure)
    print(f"Saved manuscript figure: {destination}")
    return destination
