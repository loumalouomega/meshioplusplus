"""Time to read and to write each format: one row per format, one mark per library."""

from style import LIBRARIES, WIDTH, palette, plt, rows, save

LABELS = {
    "vtu": "VTU",
    "vtk": "VTK legacy",
    "gmsh": "Gmsh",
    "abaqus": "Abaqus",
    "nastran": "Nastran",
    "stl": "STL",
    "ply": "PLY",
    "obj": "OBJ",
}

table = rows("io")
names = list(dict.fromkeys(r["row"] for r in table))
figure, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.9), sharey=True, sharex=True)
for axis, what in zip(axes, ("read", "write")):
    for y, name in enumerate(names):
        some = [r for r in table if r["row"] == name and r["what"] == what]
        some = [r for r in some if r["library"] in LIBRARIES]
        times = [1e3 * float(r["median_s"]) for r in some]
        axis.plot([min(times), max(times)], [y, y], color=palette.HAIRLINE, lw=2)
        for row, time in zip(some, times):
            colour, marker = LIBRARIES[row["library"]]
            low, high = (1e3 * float(row[q]) for q in ("q1_s", "q3_s"))
            axis.plot([low, high], [y, y], color=colour, lw=1)
            axis.plot(time, y, marker, color=colour, ms=5.5, mec="white", mew=0.8)
    axis.set_title("Reading" if what == "read" else "Writing")
    axis.set_xscale("log")
    axis.set_xlabel("milliseconds, logarithmic")
    axis.grid(True)
    axis.tick_params(axis="y", length=0)
axes[0].set_yticks(range(len(names)), [LABELS[n] for n in names])
axes[0].invert_yaxis()
handles = [
    plt.Line2D([], [], color=c, marker=m, ls="", ms=5.5, mec="white", label=name)
    for name, (c, m) in LIBRARIES.items()
]
figure.legend(handles=handles, ncols=4, loc="upper center", handletextpad=0.1)
figure.tight_layout(rect=(0, 0, 1, 0.93))
save(figure, "io_times")
