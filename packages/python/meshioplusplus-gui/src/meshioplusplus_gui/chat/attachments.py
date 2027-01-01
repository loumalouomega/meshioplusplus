"""Images and PDFs a question can carry, checked before they are sent."""

from __future__ import annotations

import base64
from pathlib import Path

__all__ = ["IMAGES", "MAX_IMAGES", "MAX_PDFS", "attach", "check_count", "sniff"]

IMAGES = {
    ".png": "image/png",
    ".jpg": "image/jpeg",
    ".jpeg": "image/jpeg",
    ".webp": "image/webp",
    ".gif": "image/gif",
}
PDF = "application/pdf"
MAX_IMAGES, MAX_PDFS = 4, 3
MAX_PDF_BYTES = 5 * 1024 * 1024
#: Larger images are scaled down by the panel first.
MAX_IMAGE_BYTES = 3 * 512 * 1024
MAX_IMAGE_SIDE = 1568
#: Refused unread: no picture meant for a chat is this large.
MAX_FILE_BYTES = 64 * 1024 * 1024


def sniff(data: bytes) -> str:
    """The type of ``data`` by its content, or ``""`` if not supported."""
    if data.startswith(b"\x89PNG\r\n\x1a\n"):
        return "image/png"
    if data.startswith(b"\xff\xd8\xff"):
        return "image/jpeg"
    if data[:6] in (b"GIF87a", b"GIF89a"):
        return "image/gif"
    if data[:4] == b"RIFF" and data[8:12] == b"WEBP":
        return "image/webp"
    if b"%PDF-" in data[:1024]:
        return PDF
    return ""


def attach(name: str, data: bytes) -> dict:
    """The attachment for a file's bytes; :class:`ValueError` says why not."""
    mime = sniff(data)
    if not mime:
        raise ValueError(f"{name} is not a PNG, JPEG, WebP, GIF or PDF")
    if mime == PDF and len(data) > MAX_PDF_BYTES:
        raise ValueError(f"{name} is larger than 5 MB")
    return {
        "name": Path(name).name,
        "mime": mime,
        "data": base64.b64encode(data).decode("ascii"),
    }


def check_count(attachments) -> None:
    pdfs = sum(a["mime"] == PDF for a in attachments)
    if pdfs > MAX_PDFS:
        raise ValueError(f"at most {MAX_PDFS} PDFs per message")
    if len(attachments) - pdfs > MAX_IMAGES:
        raise ValueError(f"at most {MAX_IMAGES} images per message")
