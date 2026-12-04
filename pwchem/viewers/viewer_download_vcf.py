# **************************************************************************
# * Known-variant resource viewer. GNU GPL version 3 or later.
# **************************************************************************
import gzip
import os
import shlex
import subprocess

from pyworkflow.protocol.params import IntParam, LabelParam, StringParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer, TextView
from pwem.viewers import EmPlotter, TableView
from pwchem import Plugin
from pwchem.constants import RNASEQ_DIC
from pwchem.protocols import ProtDownloadVCF, ProtImportVCF


class DownloadVCFViewer(ProtocolViewer):
    _label = 'Known variants results'
    _targets = [ProtDownloadVCF, ProtImportVCF]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        if not hasattr(self.protocol, 'outputVCFs'):
            return
        form.addSection(label='Known variants')
        form.addParam('selection', IntParam, default=1, label='VCF number (1-based):')
        form.addParam('table', LabelParam, label='Show VCF files')
        form.addParam('compatibility', LabelParam, label='Show reference compatibility')
        form.addParam('distribution', LabelParam, label='Show indexed records by sequence')
        form.addParam('header', LabelParam, label='Inspect VCF header')
        form.addParam('region', StringParam, default='', label='Region:',
                      help='Indexed region such as 1:1000-2000.')
        form.addParam('inspect', LabelParam, label='Inspect indexed region')
        form.addParam('exclusions', LabelParam, label='Open exclusion report, if available')

    def _getVisualizeDict(self):
        return {key: getattr(self, '_' + key) for key in
                ('table', 'compatibility', 'distribution', 'header', 'inspect', 'exclusions')}

    def _selected(self):
        obj = self.protocol.outputVCFs.getVCFById(self.selection.get())
        if obj is None:
            raise RuntimeError('Select an existing VCF number.')
        return obj

    def _table(self, paramName=None):
        rows = []
        for i, obj in enumerate(self.protocol.outputVCFs, 1):
            path, index = obj.getFileName(), obj.getIndexFile()
            rows.append((i, obj.getScientificName(), obj.getAssembly(), obj.getSource(), obj.getDatabase(),
                         obj.getRelease(), obj.getResourceType() or 'Unspecified',
                         os.path.getsize(path) if path and os.path.isfile(path) else 'Unavailable',
                         os.path.splitext(index)[1] if index else 'Unavailable', 'Not checked'))
        TableView(headerList=['#', 'Species', 'Assembly', 'Source', 'Database', 'Release', 'Resource type', 'Bytes', 'Index', 'Compatibility'],
                  dataList=rows, title='Downloaded VCF files', height=max(3, len(rows)), width=1100)
        return []

    def _compatibility(self, paramName=None):
        TableView(headerList=['Check', 'Status'], dataList=[
            ('Reference sequence identity', 'NOT CHECKED'), ('Contig names and lengths', 'NOT CHECKED'),
            ('REF alleles against FASTA', 'NOT CHECKED'), ('GATK index compatibility', 'NOT CHECKED')],
            title='Reference compatibility', height=5, width=650)
        return []

    @staticmethod
    def _bcftools(arguments):
        command = Plugin.getEnvActivationCommand(RNASEQ_DIC) + ' && exec bcftools ' + ' '.join(map(shlex.quote, arguments))
        return subprocess.check_output(command, shell=True, executable='/bin/bash', env=Plugin.getEnviron(),
                                       stderr=subprocess.PIPE, text=True, timeout=120)

    def _distribution(self, paramName=None):
        try:
            obj = self._selected()
            rows = [line.split('\t') for line in self._bcftools(['index', '--stats', obj.getFileName()]).splitlines()]
            rows = [(row[0], int(row[2])) for row in rows if len(row) >= 3 and row[2].isdigit()]
            if not rows:
                raise RuntimeError('The index does not provide sequence statistics.')
            plot = EmPlotter(windowTitle='Variant records by sequence')
            ax = plot.createSubPlot('VCF records (not alternate alleles)', 'Records', 'Sequence')
            ax.barh([row[0] for row in rows], [row[1] for row in rows])
            ax.invert_yaxis()
            return [plot]
        except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
            return [self.errorMessage(str(error), 'Variant distribution')]

    def _header(self, paramName=None):
        try:
            path = self._selected().getFileName()
            with (gzip.open(path, 'rt') if path.endswith('.gz') else open(path)) as handle:
                lines = []
                for line in handle:
                    if not line.startswith('#'):
                        break
                    lines.append(line.rstrip())
            TableView(headerList=['VCF header'], dataList=[(line,) for line in lines],
                      title='VCF header', height=min(20, max(3, len(lines))), width=1100)
            return []
        except (OSError, RuntimeError, UnicodeError) as error:
            return [self.errorMessage(str(error), 'VCF header')]

    def _inspect(self, paramName=None):
        try:
            region = (self.region.get() or '').strip()
            if not region:
                raise RuntimeError('Enter an indexed region.')
            arguments = ['view', '-H', '-r', region, self._selected().getFileName()]
            command = Plugin.getEnvActivationCommand(RNASEQ_DIC) + ' && bcftools ' + ' '.join(map(shlex.quote, arguments)) + ' | head -n 1000'
            output = subprocess.check_output(command, shell=True, executable='/bin/bash',
                                             env=Plugin.getEnviron(), stderr=subprocess.PIPE,
                                             text=True, timeout=120)
            rows = [(line,) for line in output.splitlines()]
            TableView(headerList=['VCF record'], dataList=rows, title='VCF region (first 1000 records) ' + region,
                      height=min(20, max(3, len(rows))), width=1100)
            return []
        except (OSError, RuntimeError, subprocess.SubprocessError) as error:
            return [self.errorMessage(str(error), 'VCF inspection')]

    def _exclusions(self, paramName=None):
        try:
            path = self._selected().getFileName() + '.excluded.tsv'
            if not os.path.isfile(path):
                raise RuntimeError('No exclusion report is available.')
            return [TextView(path)]
        except RuntimeError as error:
            return [self.errorMessage(str(error), 'Exclusions')]
