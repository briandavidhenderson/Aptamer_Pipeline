"""
Core aptamer analysis module.

Contains the three essential steps of aptamer library processing:
- find_aptamers: Primer-based sequence extraction
- count_aptamers: Abundance counting and ranking
- cluster_aptamers: Edit distance-based clustering
"""

from . import find_aptamers
from . import count_aptamers
from . import cluster_aptamers

__all__ = [
    'find_aptamers',
    'count_aptamers',
    'cluster_aptamers',
]
