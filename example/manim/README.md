# Animations of meshes

Twelve short videos about meshes and what meshio++ does to them, and the small library that draws them with [ManimCommunity](https://www.manim.community/). The bridge itself, `meshioplusplus.to_manim`, and the reasons behind it are on the [manim page](../../doc/manim.md).

```bash
sudo apt-get install ffmpeg libcairo2-dev libpango1.0-dev pkg-config fonts-dejavu-core
pip install "meshioplusplus[manim]"

python render_all.py 01              # one episode, 480p: out/480p15/
python render_all.py --quality h     # all of them, 1080p at 30 frames per second
python render_all.py --last-frame 04 # a picture per shot, to look at first
manim render -ql -s episodes/04_curved_cells.py Curved   # one shot by hand
python -m pytest tests               # storyboards, animations and reference frames
```

| Path | What it is |
| --- | --- |
| `storyboards/` | One Markdown file per episode: a row per shot with its length, caption and code line. The scenes read it, so this is where a text or a length is changed, and a translation is another folder of these files (`MESHIO_SCENES_STORYBOARDS=<folder>`). |
| `episodes/` | One file per episode, one `Scene` per shot, named as in the storyboard. |
| `meshio_scenes/` | The scene class, the animations, the labels and the meshes the episodes share. |
| `render_all.py` | Renders the shots, joins them with FFmpeg and writes the captions as WebVTT. |
| `bench_frames.py` | The table of times per frame on the manim page. |
| `tests/` | Unit tests, and a small reference picture per shot; record them again with `MESHIO_SCENES_RECORD=1`. |

Rules for a scene:

- A number on screen is computed by the scene from the mesh, never typed: a caption holds `{names}` that `self.caption(...)` fills.
- One idea per episode, 5 to 30 seconds per shot; the last card shows the lines of Python to try.
- Every mesh is a primitive, a file of `example/data/` or a fixture of the repository; random numbers have a seed, so a second rendering gives the same video.
- The videos are not committed. A release has them as `meshioplusplus-videos-<version>.zip`. Their licence is in [VIDEO-LICENSE.md](VIDEO-LICENSE.md).
