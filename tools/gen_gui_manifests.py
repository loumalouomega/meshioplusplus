#!/usr/bin/env python3
"""Write winget and Homebrew Cask manifests for the released desktop GUI
(roadmap 20.46.2). The files are release assets to submit to
microsoft/winget-pkgs and a Homebrew tap; nothing is published from here."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

IDENTIFIER = "loumalouomega.meshioplusplus-gui"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def winget(version: str, url: str, checksum: str) -> str:
    return f"""PackageIdentifier: {IDENTIFIER}
PackageVersion: {version}
PackageLocale: en-US
Publisher: loumalouomega
PackageName: meshio++
License: MIT
ShortDescription: Scientific mesh viewer and editor
Installers:
  - Architecture: x64
    InstallerType: portable
    InstallerUrl: {url}
    InstallerSha256: {checksum.upper()}
    Commands:
      - meshioplusplus-gui
ManifestType: singleton
ManifestVersion: 1.6.0
"""


def cask(version: str, url: str, checksum: str) -> str:
    return f"""cask "meshioplusplus-gui" do
  version "{version}"
  sha256 "{checksum}"

  url "{url}"
  name "meshio++"
  desc "Scientific mesh viewer and editor"
  homepage "https://github.com/loumalouomega/meshioplusplus"

  depends_on arch: :arm64

  app "meshioplusplus-gui.app"
end
"""


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", required=True)
    parser.add_argument("--repository", default="loumalouomega/meshioplusplus")
    parser.add_argument("--assets", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    base = f"https://github.com/{args.repository}/releases/download/v{args.version}"
    written = []
    for suffix, name, make in (
        ("windows-x86_64.exe", f"{IDENTIFIER}.yaml", winget),
        ("macos-arm64.dmg", "meshioplusplus-gui.rb", cask),
    ):
        asset = args.assets / f"meshioplusplus-gui-{args.version}-{suffix}"
        if not asset.is_file():
            print(f"skipping {name}: {asset.name} is absent")
            continue
        text = make(args.version, f"{base}/{asset.name}", sha256(asset))
        (args.out / name).write_text(text, encoding="utf-8")
        written.append(name)
    print("wrote " + (", ".join(written) or "nothing"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
