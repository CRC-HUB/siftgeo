"""Find the shared CRC study and sample catalogs for this SiftGeo checkout."""

import os
from pathlib import Path


CATALOG_FILENAMES = ('Geo_studies_metadata.csv', 'geo_sample_metadata.csv')
REPOSITORY_ROOT = Path(__file__).resolve().parents[2]


def find_crc_platform():
    configured = os.environ.get('CRC_PLATFORM_ROOT')
    if configured:
        root = Path(configured).expanduser().resolve()
        missing = [name for name in CATALOG_FILENAMES if not (root / name).is_file()]
        if missing:
            raise FileNotFoundError(f'CRC_PLATFORM_ROOT is missing {", ".join(missing)} in {root}.')
        return root

    parent = REPOSITORY_ROOT.parent
    candidates = (parent / 'Colorectal_project' / 'CRC_platform', parent / 'CRC_platform', *REPOSITORY_ROOT.parents)
    for root in candidates:
        if all((root / name).is_file() for name in CATALOG_FILENAMES):
            return root
    raise FileNotFoundError('Set CRC_PLATFORM_ROOT to the CRC_platform folder in your Colorectal_project checkout.')


ROOT = find_crc_platform()
