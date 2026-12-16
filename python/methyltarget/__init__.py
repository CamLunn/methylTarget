"""Build on-target CpG count matrices (HDF5) from Bismark/DRAGEN cytosine reports."""

__version__ = "0.1.0.9000"

# File format versions; change these only when a layout changes.
H5_SCHEMA_VERSION = "2.0"
INTERMEDIATE_VERSION = 1
QC_VERSION = 1

MISSING_INT = -1
