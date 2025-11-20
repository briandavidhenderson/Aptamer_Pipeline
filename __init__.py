"""
Aptamer Pipeline - DNA Sequence Analysis and Structure Prediction

A comprehensive pipeline for analyzing and predicting secondary structures
of DNA aptamer libraries from next-generation sequencing (NGS) data.

Modules:
    - core: Primer extraction, abundance counting, and clustering
    - structure: Structure prediction and analysis
    - utils: Shared utility functions

Examples:
    Using as a library::

        from aptamer_pipeline.core import find_aptamers, count_aptamers
        from aptamer_pipeline.structure import fold_full_dataset

    Using command-line interface::

        python -m aptamer_pipeline.core.find_aptamers \\
            --input raw_reads.fastq \\
            --out amplicons.fasta \\
            --fwd-primer ATCG --rev-primer CGTA

See README.md for detailed documentation and examples.

Version: 1.0.0
Author: Aptamer Lab
"""

__version__ = "1.0.0"
__author__ = "Aptamer Lab"
__license__ = "MIT"

# Core modules - make available at package level
try:
    from . import core
    from . import structure
    from . import utils
except ImportError:
    pass
