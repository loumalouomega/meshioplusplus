<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 20. Native GUI and desktop engineering review {#desktop-review}

Take a revised CAD part through boundary checks, refinement and verification of the governing load case. Build on the [native application](../gui.md) and its logged session commands, reusing the core operations below rather than reimplementing geometry or interpolation kernels in Python. Use recorded frames for regression tests so the review workflow can run without an installed solver.

### 20.46 Native desktop installers, code signing, and update channels **M** {#gui-native-installers-and-signing}

`.github/workflows/cli.yml` packages the desktop GUI as a standalone Linux `.AppImage`, macOS `.dmg` (wrapping `meshio++-gui.app`), and Windows standalone `.exe`. Without code signing, macOS Gatekeeper and Windows SmartScreen warn users on first launch, and users have no package-manager install or in-place update path.

- **State today.** `cli.yml` signs and notarizes when the signing secrets exist, embeds `.zsync` update data in the AppImage and runs `tools/gen_gui_manifests.py` for winget and Homebrew cask manifests. The signing steps have never run with real certificates.
- **Key files.** `.github/workflows/cli.yml`, `packages/python/meshioplusplus-gui/pyproject.toml`, `doc/gui.md`.
- **Steps.**
  - **20.46.1 Code signing and notarization.** Provide `MACOS_CERT_P12`, `MACOS_CERT_PASSWORD`, `MACOS_SIGN_IDENTITY`, `APPLE_ID`, `APPLE_TEAM_ID`, `APPLE_APP_PASSWORD`, `WINDOWS_CERT_PFX` and `WINDOWS_CERT_PASSWORD`, then verify the signed artifacts.
  - **20.46.2 Package-manager publishing.** Submit the generated manifests to winget and a Homebrew tap.
- **Done when.** Signed macOS `.dmg` passes `spctl --assess --type open --context context:primary-signature`, signed Windows `.exe` passes `signtool verify /pa`, and `brew install --cask` and `winget install` resolve the tagged release.

---

[← Back to Roadmap overview](../roadmap.md)
