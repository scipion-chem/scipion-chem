# **************************************************************************
# * Known-variant resource viewer. GNU GPL version 3 or later.
# **************************************************************************
import gzip
import os
import re
import subprocess

from pyworkflow.protocol.params import EnumParam, LabelParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer, TextView
from pwem.viewers import EmPlotter, TableView
from pwchem import Plugin
from pwchem.constants import RNASEQ_DIC
from pwchem.protocols import ProtDownloadVCF, ProtImportVCF
from pwchem.utils.utilsRNA import GATKPreparationMixin
from .viewer_genomes import namingStyle
from .viewer_variants import plotCounts, showSearchableTable


# Report written by Download VCF next to a repaired VCF.
EXCLUDED_REPORT_SUFFIX = '.excluded.tsv'

class DownloadVCFViewer(ProtocolViewer):
    """Known-variant resources: what the VCF contains and whether it can be used
    downstream (GATK BQSR known sites, Mutect2 germline resource, reference
    naming), plus the distribution of records by sequence."""

    _label = 'Known variants results'
    _targets = [ProtDownloadVCF, ProtImportVCF]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        vcfs = getattr(self.protocol, 'outputVCFs', None)
        if vcfs is None:
            return
        form.addSection(label='Known variants')
        labels = ['{} - {} ({})'.format(obj.getScientificName() or '?', obj.getAssembly() or '?',
                                         os.path.basename(obj.getFileName())) for obj in self._vcfs()]
        form.addParam('selection', EnumParam, default=0, choices=labels or ['-'],
                      display=EnumParam.DISPLAY_COMBO, label='VCF:', condition=str(len(labels) > 1),
                      help='VCF of the output set ({} VCFs) used by the views below.'.format(len(labels)))
        form.addParam('summary', LabelParam, label='Show VCF summary and downstream suitability')
        form.addParam('distribution', LabelParam, label='Show records by sequence')
        if any(os.path.isfile(obj.getFileName() + EXCLUDED_REPORT_SUFFIX) for obj in self._vcfs()):
            form.addParam('exclusions', LabelParam, label='Open excluded records report')

    def _getVisualizeDict(self):
        return {'summary': self._summary, 'distribution': self._distribution, 'exclusions': self._exclusions}

    # -------------------------------------------------------
    # Helpers
    # -------------------------------------------------------

    def _vcfs(self):
        # Scipion sets reuse one object while iterating: clone each item.
        return [obj.clone() for obj in self.protocol.outputVCFs]

    def _selected(self):
        vcfs = self._vcfs()
        index = self.selection.get() if hasattr(self, 'selection') else 0
        if not 0 <= index < len(vcfs):
            raise RuntimeError('Select an existing VCF.')
        return vcfs[index]

    _toolsDir = None

    @classmethod
    def _runTool(cls, tool, arguments):
        """Run an RNA-seq environment binary directly (activating conda costs seconds)."""
        if DownloadVCFViewer._toolsDir is None:
            DownloadVCFViewer._toolsDir = Plugin.getEnvPath(RNASEQ_DIC, 'bin')
        binary = os.path.join(DownloadVCFViewer._toolsDir, tool)
        if not os.access(binary, os.X_OK):
            raise RuntimeError('{} not found in the RNA-seq environment.'.format(tool))
        result = subprocess.run([binary] + list(arguments), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                text=True, timeout=120)
        if result.returncode != 0:
            raise RuntimeError(result.stderr.strip() or '{} exited with code {}'.format(tool, result.returncode))
        return result.stdout

    @classmethod
    def _recordsBySequence(cls, path):
        """Records per sequence from the index (no full scan of the VCF).

        Returns None when the index has no count metadata.
        """
        try:
            output = cls._runTool('bcftools', ['index', '--stats', path])
        except RuntimeError as error:
            if 'count metadata' in str(error):
                return None
            raise
        rows = [line.split('\t') for line in output.splitlines()]
        return [(row[0], int(row[2])) for row in rows if len(row) >= 3 and row[2].isdigit()]

    @classmethod
    def _indexedSequences(cls, path):
        """Sequence names listed in the index (available even without counts)."""
        return [line for line in cls._runTool('tabix', ['-l', path]).splitlines() if line]

    @staticmethod
    def _readHeaderLine(header, line):
        """Update the header summary with one meta-information line."""
        if line.startswith('##contig=<'):
            name = re.search(r'ID=([^,>]+)', line)
            length = re.search(r'length=(\d+)', line)
            if name:
                header['contigs'][name.group(1)] = int(length.group(1)) if length else None
        elif line.startswith('##INFO=<'):
            name = re.search(r'ID=([^,>]+)', line)
            if name:
                header['info'].add(name.group(1))
        elif line.startswith('##reference='):
            header['reference'] = line.split('=', 1)[1].strip()
        elif line.startswith('##fileformat='):
            header['version'] = line.split('=', 1)[1].strip()
        elif line.startswith('#CHROM'):
            header['samples'] = line.rstrip('\r\n').split('\t')[9:]

    @classmethod
    def _readHeader(cls, path):
        with open(path, 'rb') as handle:
            compressed = handle.read(2) == b'\x1f\x8b'
        header = {'contigs': {}, 'info': set(), 'reference': None, 'samples': [], 'version': None}
        with (gzip.open(path, 'rt') if compressed else open(path)) as handle:
            for line in handle:
                if not line.startswith('#'):
                    break
                cls._readHeaderLine(header, line)
        return header

    @staticmethod
    def _referenceCheck(obj, names):
        """Compare VCF sequence names with the associated reference FASTA index."""
        fasta = obj.getReferenceFasta()
        if not fasta or not GATKPreparationMixin.isCurrentIndex(fasta + '.fai', fasta):
            return ('not checked: no indexed reference associated. Compare the naming style with your genome '
                    '(Reference genomes viewer).')
        reference = GATKPreparationMixin.readFastaIndex(fasta + '.fai')
        shared = set(names) & set(reference)
        if not shared:
            return 'INCOMPATIBLE: no sequence name in common with {}'.format(os.path.basename(fasta))
        return '{} of {} VCF sequences found in {}'.format(len(shared), len(set(names)), os.path.basename(fasta))

    # -------------------------------------------------------
    # Views
    # -------------------------------------------------------

    def _readSequences(self, path):
        """Return (records per sequence or None/[], sequence names) from the index."""
        try:
            records = self._recordsBySequence(path)
            names = [name for name, _ in records] if records else self._indexedSequences(path)
        except (OSError, RuntimeError, subprocess.SubprocessError):
            return [], []
        return records, names

    @staticmethod
    def _recordRows(records, names):
        if records:
            counted = '{:,}'.format(sum(count for _, count in records))
            sequences = '{:,}'.format(len(records))
        elif records is None:
            counted = 'not counted: the source index has no record counts'
            sequences = '{:,} (listed in the index)'.format(len(names)) if names else 'unavailable'
        else:
            counted, sequences = 'unavailable (needs an index)', 'unavailable'
        return [('Records', counted), ('Sequences with records', sequences)]

    @staticmethod
    def _excludedRows(path):
        excluded = path + EXCLUDED_REPORT_SUFFIX
        if not os.path.isfile(excluded):
            return []
        with open(excluded) as handle:
            count = max(0, sum(1 for line in handle if line.strip()) - 1)
        return [('Excluded malformed records', '{:,}'.format(count))]

    def _summaryRows(self, obj, path, header, records, names):
        index = obj.getIndexFile()
        source = ' / '.join(str(value) for value in (obj.getSource(), obj.getDatabase(), obj.getRelease()) if value)
        naming = '{} (e.g. {})'.format(namingStyle(names), ', '.join(names[:3])) if names else 'unknown'
        contigs = ('{:,}'.format(len(header['contigs'])) if header['contigs'] else
                   'none: GATK cannot check contig lengths against the reference')
        germline = ('usable (INFO/AF present)' if 'AF' in header['info'] else
                    'not usable: no INFO/AF population allele frequency')
        compatibility = self._referenceCheck(obj, names) if names else 'not checked'
        rows = [('Species / assembly', '{} / {}'.format(obj.getScientificName() or 'unknown',
                                                       obj.getAssembly() or 'unknown')),
                ('Source / database / release', source or 'unknown'),
                ('Resource type', obj.getResourceType() or 'unspecified'),
                ('Header reference', header['reference'] or 'not declared'),
                ('File', '{} ({:.2f} GB)'.format(path, os.path.getsize(path) / 1e9)),
                ('Index', os.path.basename(index) if index else 'none')]
        rows.extend(self._recordRows(records, names))
        rows.extend([('Sequence naming', naming),
                     ('Contig declarations', contigs),
                     ('Samples (genotype columns)', len(header['samples']) or '0 (sites-only)'),
                     ('GATK BQSR known sites', 'usable (indexed)' if index else 'needs an index'),
                     ('Mutect2 germline resource', germline),
                     ('Reference compatibility', compatibility)])
        return rows + self._excludedRows(path)

    def _summary(self, paramName=None):
        try:
            obj = self._selected()
            path = obj.getFileName()
            header = self._readHeader(path)
            records, names = self._readSequences(path)
        except (OSError, RuntimeError, ValueError) as error:
            return [self.errorMessage(str(error), 'VCF summary')]
        names = names or list(header['contigs'])
        rows = self._summaryRows(obj, path, header, records, names)
        TableView(headerList=['Property', 'Value'], dataList=rows, title='VCF summary',
                  height=len(rows), width=1100)
        return []

    def _distribution(self, paramName=None):
        try:
            obj = self._selected()
            records = self._recordsBySequence(obj.getFileName())
            if records is None:
                # Without counts, at least show which sequences (and naming style) the VCF covers.
                names = self._indexedSequences(obj.getFileName())
                showSearchableTable(self.getTkRoot(), 'Sequences in the VCF index ({}); record counts not '
                                    'available in the source index'.format(len(names)),
                                    ['Sequence'], [(name,) for name in names])
                return []
            if not records:
                raise RuntimeError('The index does not provide sequence statistics.')
        except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
            return [self.errorMessage(str(error), 'Records by sequence')]
        shown = sorted(records, key=lambda item: -item[1])[:40]
        shown = [item for item in records if item in shown]
        plot = EmPlotter(windowTitle='Records by sequence', figsize=(9, 8))
        plotCounts(plot.createSubPlot('Records', 'Records', ''), shown,
                   'VCF records by sequence ({} sequences{})'.format(
                       len(records), '; 40 largest shown' if len(records) > 40 else ''), 'Records')
        return [plot]

    def _exclusions(self, paramName=None):
        try:
            path = self._selected().getFileName() + EXCLUDED_REPORT_SUFFIX
            if not os.path.isfile(path):
                raise RuntimeError('No exclusion report is available for this VCF.')
            return [TextView(path)]
        except RuntimeError as error:
            return [self.errorMessage(str(error), 'Exclusions')]
