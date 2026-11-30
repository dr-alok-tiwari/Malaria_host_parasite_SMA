"""Locate the repository's data files wherever the archive was unpacked.

Every script imports this instead of hard-coding a path, so the code runs from
a fresh download without editing. Set MALARIA_SMA_ROOT to override the root.

    from paths import data, FIGDIR
    counts = pd.read_csv(data("host_DE_full.csv"))
"""
import os

ROOT = os.environ.get(
    "MALARIA_SMA_ROOT",
    os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")),
)

DERIVED = os.path.join(ROOT, "derived_data")
METADATA = os.path.join(ROOT, "metadata")
RAW = os.path.join(ROOT, "data", "raw")
FIGDIR = os.path.join(ROOT, "figures")
SEARCH = (DERIVED, METADATA, RAW, os.path.join(ROOT, "supplementary"))

# Files renamed when the repository was assembled, and the raw downloads that
# step 01 fetches rather than redistributing.
ALIAS = {
    "host_differential_expression.csv": "host_DE_full.csv",
    "parasite_differential_expression.csv": "parasite_DE_full.csv",
    "parasite_21_genes_stage_adjusted.csv": "parasite_adjustment_table.csv",
    "binmeta.csv": "Pf_pseudotime_bin_metadata.csv",
    "pf_meta_primary.csv": "parasite_sample_metadata_primary55.csv",
    "pf_counts_primary.csv": "pf_counts_filtered_primary55.csv.gz",
}


def data(name):
    """Absolute path to a data file, searched across the repository folders."""
    name = ALIAS.get(os.path.basename(name), os.path.basename(name))
    for d in SEARCH:
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(
        f"{name} not found under {ROOT}.\n"
        "Raw GEO downloads are not redistributed: run scripts/R/01_acquire_data.R "
        "(or scripts/run_all.R 01) to populate data/raw/ first."
    )


os.makedirs(FIGDIR, exist_ok=True)
