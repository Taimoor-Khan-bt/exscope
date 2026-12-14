"""ExScope: A comprehensive genomic visualization tool."""

from .core.annotations import AnnotationProcessor, AnnotationFormat
from .core.coverage import CoverageCalculator, SequencingType
from .core.bam_processor import BamProcessor
from .core.exon_coverage import Exon, GeneCoverage, load_gene_coverage
from .core.cnv import CNVReferenceBuilder, CNVProcessor, CNVSegmenter
from .visualizers.genomics_track import GenomeVisualizer, TrackConfig, GenomicRegion

__version__ = "1.4.0"

__all__ = [
    'AnnotationProcessor',
    'AnnotationFormat',
    'CoverageCalculator',
    'SequencingType',
    'BamProcessor',
    'GenomeVisualizer',
    'TrackConfig',
    'GenomicRegion',
    'Exon',
    'GeneCoverage',
    'load_gene_coverage',
    'CNVReferenceBuilder',
    'CNVProcessor',
    'CNVSegmenter',
]