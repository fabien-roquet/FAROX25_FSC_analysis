"""Explicit opt-in for heavy processing from the original daily model archive."""

from __future__ import annotations

import argparse
import os
import runpy

from farox25_analysis.enatl_sections import preflight, process_cache


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "target", choices=("budget", "exact-sections", "all"), default="all", nargs="?"
    )
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--preflight", action="store_true")
    args = parser.parse_args()
    if args.preflight:
        import json

        print(json.dumps(preflight(), indent=2, default=str))
        return
    os.environ["FAROX_ENATL_ALLOW_COMPUTE"] = "1"
    os.environ["FAROX_ENATL_FORCE_RECOMPUTE"] = str(int(args.force))
    if args.target in ("budget", "all"):
        runpy.run_module("farox25_analysis.enatl_budget_processing", run_name="__main__")
    if args.target in ("exact-sections", "all"):
        process_cache(force=args.force)


if __name__ == "__main__":
    main()
