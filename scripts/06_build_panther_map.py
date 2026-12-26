#!/usr/bin/env python3
"""Build a tiered NCBI + PANTHER feature mapping table (build-time CLI wrapper).

Delegates directly to `phylodeconv.panther_fetch.build_panther_map` so the
packaged `phylodeconv fetch-panther-map` CLI command and this script share one
implementation.

Usage:
    python scripts/06_build_panther_map.py <panther_dir> <out_tsv.gz>
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from phylodeconv.panther_fetch import (  # noqa: E402
    DEFAULT_PANTHER_RELEASE,
    build_panther_map,
    default_ncbi_table_path,
)


def build_map(
    panther_dir: Path,
    out_path: Path,
    ncbi_table: Optional[Path] = None,
    release: str = DEFAULT_PANTHER_RELEASE,
    download_date: Optional[str] = None,
    include_ensembl_col: bool = False,
):
    return build_panther_map(
        panther_dir=panther_dir,
        out_path=out_path,
        ncbi_table=ncbi_table,
        release=release,
        download_date=download_date,
        include_ensembl_col=include_ensembl_col,
    )


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Build tiered NCBI + PANTHER feature mapping table.")
    parser.add_argument("panther_dir", help="Directory containing downloaded PANTHER sequence_classifications & ortholog files.")
    parser.add_argument("out_tsv", help="Output path for panther_feature_map.tsv.gz (or .tsv).")
    parser.add_argument("--ncbi-table", default=str(default_ncbi_table_path()), help="Path to vertebrate_orthologs_ncbi.tsv.gz.")
    parser.add_argument("--release", default=DEFAULT_PANTHER_RELEASE, help="PANTHER release version string (default: 20.0).")
    parser.add_argument("--download-date", default=None, help="Override UTC download date string in metadata.")
    parser.add_argument("--include-ensembl-col", action="store_true", help="Include optional native_ensembl_ids column.")
    args = parser.parse_args(argv)
    build_map(
        panther_dir=Path(args.panther_dir),
        out_path=Path(args.out_tsv),
        ncbi_table=Path(args.ncbi_table),
        release=args.release,
        download_date=args.download_date,
        include_ensembl_col=args.include_ensembl_col,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
