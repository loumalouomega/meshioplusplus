#!/usr/bin/env python3
"""Write the pictures of Meshy, the mascot, from the drawing the desktop GUI
animates: ``meshy.svg`` and a sheet with every mood for the documentation."""

from pathlib import Path

from meshioplusplus_gui.meshy import MOODS, draw

HERE = Path(__file__).resolve().parent
WIDTH, HEIGHT = 104, 100


def main() -> None:
    (HERE / "meshy.svg").write_text(draw() + "\n", encoding="utf-8")
    cells = []
    for i, mood in enumerate(MOODS):
        x = 8 + i * (WIDTH + 8)
        picture = draw(mood).replace(
            "<svg ", f'<svg x="{x}" y="6" width="{WIDTH}" height="{HEIGHT}" ', 1
        )
        label = (
            f'<text x="{x + WIDTH / 2}" y="122" text-anchor="middle" fill="#dfe6f2" '
            f'font-family="sans-serif" font-size="12">{mood}</text>'
        )
        cells.append(picture + label)
    wide = 8 + len(MOODS) * (WIDTH + 8)
    sheet = (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {wide} 132">'
        f'<rect width="{wide}" height="132" rx="10" fill="#1f2430"/>'
        f"{''.join(cells)}</svg>\n"
    )
    out = HERE.parent / "public" / "images" / "meshy-moods.svg"
    out.write_text(sheet, encoding="utf-8")


if __name__ == "__main__":
    main()
