#!/usr/bin/env python3
"""Render the episodes: every shot, joined into one file, with captions beside it.

    python render_all.py                      # all episodes, 480p at 15 frames/s
    python render_all.py --quality h 01 07    # two of them, 1080p at 30 frames/s
    python render_all.py --last-frame 04      # one picture per shot, to look at
    python render_all.py --last-frame --posters ../../doc/public/manim/episodes.png

Writes ``out/<quality>/<episode>.mp4`` and ``.vtt``. Needs ``manim`` and ``ffmpeg``.
"""

import argparse
import concurrent.futures
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from meshio_scenes import storyboard  # noqa: E402

FOLDER = {"l": "480p15", "m": "720p30", "h": "1080p30"}


def episodes(wanted=()):
    """The episodes' names, all of them or those whose number is asked for."""
    names = sorted(path.stem for path in (HERE / "episodes").glob("[0-9]*.py"))
    if not wanted:
        return names
    chosen = [name for name in names if name[:2] in wanted or name in wanted]
    if len(chosen) != len(wanted):
        raise SystemExit(f"no such episode among {', '.join(names)}")
    return chosen


def run_manim(episode, shots, quality, media, cues, *extra):
    command = [sys.executable, "-W", "ignore", "-m", "manim", "render"]
    # 15 frames per second are enough for a draft, and 30 for anything else.
    rate = FOLDER[quality].split("p")[1]
    command += [
        f"-q{quality}",
        "--frame_rate",
        rate,
        "--media_dir",
        str(media),
        "--progress_bar",
        "none",
    ]
    command += ["-v", "WARNING", "--disable_caching", *extra]
    command += [str(HERE / "episodes" / f"{episode}.py"), *shots]
    env = dict(os.environ, MESHIO_SCENES_CUES=str(cues))
    done = subprocess.run(command, env=env, capture_output=True, text=True)
    if done.returncode:
        sys.stderr.write(done.stdout + done.stderr)
        raise SystemExit(f"{episode}: manim failed")


def stamp(seconds):
    whole, thousandths = divmod(round(seconds * 1000), 1000)
    return f"{whole // 3600:02}:{whole // 60 % 60:02}:{whole % 60:02}.{thousandths:03}"


def web_vtt(cues):
    """The captions of the shots, one after the other, as a WebVTT text."""
    out, at = ["WEBVTT", ""], 0.0
    for cue in cues:
        end = at + cue["seconds"]
        if cue["caption"]:
            out += [f"{stamp(at)} --> {stamp(end)}", cue["caption"], ""]
        at = end
    return "\n".join(out)


def render(episode, quality, out):
    """One episode; returns its length in seconds."""
    shots = list(storyboard.load(episode).shots)
    with tempfile.TemporaryDirectory() as folder:
        work = pathlib.Path(folder)
        run_manim(episode, shots, quality, work, work)
        videos = work / "videos" / episode / FOLDER[quality]
        listing = work / "shots.txt"
        listing.write_text("".join(f"file '{videos / s}.mp4'\n" for s in shots))
        joined = out / f"{episode}.mp4"
        command = ["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "0"]
        command += ["-i", str(listing), "-c", "copy", "-movflags", "+faststart"]
        subprocess.run([*command, str(joined)], check=True)
        cues = [json.loads((work / f"{shot}.json").read_text()) for shot in shots]
    (out / f"{episode}.vtt").write_text(web_vtt(cues), encoding="utf-8")
    return sum(cue["seconds"] for cue in cues)


def last_frames(episode, quality, out):
    """The last frame of every shot, as ``<episode>/<shot>.png``."""
    shots = list(storyboard.load(episode).shots)
    target = out / episode
    target.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as folder:
        work = pathlib.Path(folder)
        run_manim(episode, shots, quality, work, work, "-s")
        for shot in shots:
            (picture,) = (work / "images" / episode).glob(f"{shot}_ManimCE*.png")
            shutil.copy(picture, target / f"{shot}.png")
    return len(shots)


def posters(names, out, target):
    """One picture of all episodes: the last frame of each one's poster shot."""
    from PIL import Image

    width, height, columns = 427, 240, 3
    rows = -(-len(names) // columns)
    sheet = Image.new("RGB", (width * columns, height * rows), "white")
    for k, name in enumerate(names):
        shot = storyboard.load(name).poster
        with Image.open(out / name / f"{shot}.png") as picture:
            small = picture.convert("RGB").resize((width, height), Image.LANCZOS)
        sheet.paste(small, (k % columns * width, k // columns * height))
    target.parent.mkdir(parents=True, exist_ok=True)
    sheet.quantize(256).save(target, optimize=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("episode", nargs="*", help="numbers or names (default: all)")
    parser.add_argument("--quality", choices=sorted(FOLDER), default="l")
    parser.add_argument("--out", type=pathlib.Path, default=HERE / "out")
    parser.add_argument("--jobs", type=int, default=os.cpu_count())
    parser.add_argument("--last-frame", action="store_true", help="pictures only")
    parser.add_argument("--posters", type=pathlib.Path, help="with --last-frame")
    args = parser.parse_args()
    if args.posters and not args.last_frame:
        parser.error("--posters needs --last-frame")
    out = args.out / FOLDER[args.quality]
    out.mkdir(parents=True, exist_ok=True)
    work = last_frames if args.last_frame else render
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        jobs = {
            pool.submit(work, name, args.quality, out): name
            for name in episodes(args.episode)
        }
        for job in concurrent.futures.as_completed(jobs):
            unit = "pictures" if args.last_frame else "s"
            print(f"{jobs[job]}: {job.result():.0f} {unit}", flush=True)
    if args.posters:
        posters(episodes(args.episode), out, args.posters)


if __name__ == "__main__":
    main()
