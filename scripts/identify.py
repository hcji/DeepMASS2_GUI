#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Thin wrapper: python scripts/identify.py ..."""
from deepmass.cli import main

if __name__ == "__main__":
    raise SystemExit(main(["identify", *__import__("sys").argv[1:]]))
