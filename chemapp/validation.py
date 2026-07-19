"""Small validation helpers shared by UI and tests."""

from __future__ import annotations

import html
from typing import Any


def clamp_int(value: int, *, minimum: int, maximum: int) -> int:
    """Clamp an integer to a safe inclusive range."""

    return max(minimum, min(int(value), maximum))


def safe_text(value: Any) -> str:
    """HTML-escape user-controlled text before embedding in custom markup."""

    return html.escape("" if value is None else str(value), quote=True)

