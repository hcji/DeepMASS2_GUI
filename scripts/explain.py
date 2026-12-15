#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Thin wrapper: python scripts/explain.py ..."""
from deepmass.cli import main

if __name__ == "__main__":
    raise SystemExit(main(["explain", *__import__("sys").argv[1:]]))
