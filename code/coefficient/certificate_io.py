"""Paths for coefficient-space certificates; override for fresh verification."""
import os
from pathlib import Path


def data_path(name):
    override = os.environ.get('TRIANGULAR_CERTIFICATE_DIR')
    directory = Path(override) if override else Path(__file__).resolve().parents[2] / 'data' / 'coefficient'
    directory.mkdir(parents=True, exist_ok=True)
    return directory / name
