#!/usr/bin/env python3
"""Entrypoint forwarding to paper/make_paper_figures.py (single source of truth)."""
from __future__ import annotations

import sys
from pathlib import Path

PAPER_DIR = Path(__file__).resolve().parent / "paper"
sys.path.insert(0, str(PAPER_DIR))
import make_paper_figures  # noqa: E402

if __name__ == "__main__":
    make_paper_figures.main()
