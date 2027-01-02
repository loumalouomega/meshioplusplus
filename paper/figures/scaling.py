"""Speed-up of meshio++'s operations with the number of threads."""

from style import WIDTH, palette, plt, rows, save

LABELS = {
    "extract_surface": "surface of a volume",
    "normals": "point normals",
    "smooth": "smoothing",
    "decimate": "decimation",
    "distance": "signed distance",
}
COLOURS = dict(
    zip(
        LABELS,
        (palette.CORE, palette.PYTHON, palette.FORMATS, palette.CABI, palette.DATA),
    )
)

table = rows("scaling")
threads = sorted({int(r["threads"]) for r in table})
figure, axis = plt.subplots(figsize=(0.62 * WIDTH, 2.6))
axis.plot(threads, threads, color=palette.MUTED, lw=1, ls=":")
ends = []
for name, label in LABELS.items():
    times = {int(r["threads"]): float(r["median_s"]) for r in table if r["row"] == name}
    gains = [times[1] / times[t] for t in threads]
    axis.plot(threads, gains, color=COLOURS[name], lw=2, marker="o", ms=5, mec="white")
    ends.append([gains[-1], label])
ends.append([threads[-1], "ideal"])
ends.sort()
gap = 0.075 * max(e[0] for e in ends)
places = [ends[0][0]]
for value, _ in ends[1:]:
    places.append(max(value, places[-1] + gap))
for place, (value, label) in zip(places, ends):
    axis.annotate(
        label,
        (threads[-1], value),
        (threads[-1] * 1.05, place),
        va="center",
        color=palette.INK_2,
        arrowprops=(
            {"arrowstyle": "-", "color": palette.HAIRLINE, "lw": 0.8}
            if place - value > 0.5 * gap
            else None
        ),
    )
axis.set_xticks(threads)
axis.set_ylim(0, None)
axis.set_xlabel("threads")
axis.set_ylabel("speed-up")
axis.grid(True, axis="y")
figure.tight_layout()
figure.subplots_adjust(right=0.68)
save(figure, "scaling")
