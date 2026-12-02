"""Generate an MP4 showing the coupled problem's w field across alpha."""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation


ROOT = Path(__file__).resolve().parent
DEFAULT_FREEFEM = Path(
    r"C:\Program Files (x86)\FreeFem++\FreeFem++.exe"
)


def find_executable(explicit: str | None, name: str, fallback: Path | None) -> str:
    if explicit:
        candidate = Path(explicit).expanduser()
        if candidate.is_file():
            return str(candidate.resolve())
        found = shutil.which(explicit)
        if found:
            return found
        raise FileNotFoundError(f"{name} executable not found: {explicit}")

    found = shutil.which(name)
    if found:
        return found
    if fallback and fallback.is_file():
        return str(fallback)
    raise FileNotFoundError(
        f"{name} was not found on PATH. Pass its path with --{name}."
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Solve probleme_coup.edp and render its w-field continuation as MP4."
    )
    parser.add_argument("--output", type=Path, default=ROOT / "film_w_probleme_couple.mp4")
    parser.add_argument("--freefem", help="FreeFem++ executable path")
    parser.add_argument("--ffmpeg", help="FFmpeg executable path")
    args = parser.parse_args()

    edp_path = ROOT / "probleme_coup.edp"
    mesh_path = ROOT / "w_movie_mesh.csv"
    frames_path = ROOT / "w_movie_frames.csv"
    output_path = args.output.expanduser().resolve()

    try:
        freefem = find_executable(args.freefem, "FreeFem++", DEFAULT_FREEFEM)
        ffmpeg = find_executable(args.ffmpeg, "ffmpeg", None)
    except FileNotFoundError as error:
        parser.error(str(error))

    print("Running the coupled FreeFEM++ model...")
    result = subprocess.run(
        [freefem, "-nw", edp_path.name],
        cwd=ROOT,
        text=True,
        encoding="utf-8",
        errors="replace",
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    partial = result.returncode != 0
    if partial and not frames_path.is_file():
        sys.stderr.write(result.stdout)
        print(f"FreeFem++ exited with status {result.returncode}.", file=sys.stderr)
        return result.returncode

    matplotlib.rcParams["animation.ffmpeg_path"] = ffmpeg
    with mesh_path.open(newline="", encoding="utf-8") as mesh_file:
        triangles = np.loadtxt(mesh_file, delimiter=",", dtype=int)
    with frames_path.open(newline="", encoding="utf-8") as frames_file:
        rows = list(csv.DictReader(frames_file))

    if not rows:
        raise RuntimeError("The coupled model produced no w-field frames.")

    frame_ids = np.array([int(row["frame"]) for row in rows])
    alphas = np.array([float(row["alpha"]) for row in rows])
    points = np.column_stack(
        (
            np.array([float(row["x"]) for row in rows]),
            np.array([float(row["y"]) for row in rows]),
        )
    )
    values = np.array([float(row["w"]) for row in rows])
    frame_ids_unique = np.unique(frame_ids)
    point_count = np.count_nonzero(frame_ids == frame_ids_unique[0])

    if len(frame_ids) != len(frame_ids_unique) * point_count:
        raise RuntimeError("The generated frame data has an inconsistent number of vertices.")

    points = points[:point_count]
    values = values.reshape(len(frame_ids_unique), point_count)
    frame_alphas = alphas[::point_count]
    if partial:
        print(
            f"Warning: FreeFem++ stopped with status {result.returncode}; "
            f"rendering {len(frame_alphas)} saved frames through "
            f"alpha={frame_alphas[-1]:.3f}."
        )
    triangulation = mtri.Triangulation(points[:, 0], points[:, 1], triangles)
    minimum = float(np.min(values[0]))
    maximum = float(np.max(values[0]))

    figure, axis = plt.subplots(figsize=(8, 6), constrained_layout=True)
    subtitle = "Champ w — échelle recalée à chaque image"
    if partial:
        subtitle += " — calcul incomplet"
    figure.suptitle(subtitle)
    axis.set_aspect("equal")
    axis.set_xlabel("x")
    axis.set_ylabel("y")
    axis.set_title(f"Champ w — alpha = {frame_alphas[0]:.3f}")
    field = axis.tripcolor(
        triangulation,
        values[0],
        shading="gouraud",
        cmap="viridis",
        vmin=minimum,
        vmax=maximum,
    )
    figure.colorbar(field, ax=axis, label="w")

    frames_per_sample = 3

    def update(index: int):
        index //= frames_per_sample
        frame_values = values[index]
        field.set_array(frame_values)
        field.set_clim(float(np.min(frame_values)), float(np.max(frame_values)))
        axis.set_title(f"Champ w — alpha = {frame_alphas[index]:.3f}")
        return (field,)

    animation = FuncAnimation(
        figure,
        update,
        frames=len(frame_alphas) * frames_per_sample,
        interval=200,
        blit=False,
    )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    writer = FFMpegWriter(
        fps=5,
        codec="mpeg4",
        extra_args=["-pix_fmt", "yuv420p"],
        metadata={"title": "Champ w - probleme couple"},
    )
    animation.save(output_path, writer=writer, dpi=120)
    plt.close(figure)
    mesh_path.unlink()
    frames_path.unlink()
    print(f"Saved {len(frame_alphas)} frames to {output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
