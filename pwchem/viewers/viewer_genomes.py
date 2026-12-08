# **************************************************************************
# *
# * Authors:    Laura Pérez Liens (laura.perez@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 3 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

"""Viewer of reference genomes (FASTA + GTF) produced by the Download genomes
and Import genomes protocols."""

import hashlib
import json
import os
import re
import shlex
import subprocess
import threading
import tkinter as tk
from collections import Counter
from tkinter import ttk

from pyworkflow.protocol.params import EnumParam, LabelParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer
from pwem.viewers import EmPlotter, TableView

from pwchem import Plugin
from pwchem.constants import RNASEQ_DIC
from pwchem.protocols import ProtDownloadGenomes, ProtImportGenomes
from pwchem.utils.utilsRNA import GATKPreparationMixin
from .viewer_variants import plotCounts, showSearchableTable

GENE_BIOTYPE = re.compile(rb'(?:gene_biotype|gene_type)\s+"([^"]+)"')


def namingStyle(names):
    """Sequence naming convention; resources (VCF, VEP cache) must use the same one."""
    names = list(names)
    if not names:
        return 'unknown'
    styles = Counter()
    for name in names:
        if re.match(r'^(NC|NT|NW)_\d+', name):
            styles['RefSeq accessions (NC_...)'] += 1
        elif re.match(r'^(CM|CP|[A-Z]{4})\d+', name):
            styles['GenBank/INSDC accessions'] += 1
        elif name.lower().startswith('chr'):
            styles['UCSC (chr1, chrX, ...)'] += 1
        elif re.match(r'^(\d+|X|Y|MT)$', name):
            styles['Ensembl (1, X, MT, ...)'] += 1
        else:
            styles['other'] += 1
    return styles.most_common(1)[0][0]


def summarizeGtf(path, fastaContigs):
    """Stream a GTF counting feature types, gene biotypes and annotated sequences."""
    features, biotypes, genesPerContig, contigs = Counter(), Counter(), Counter(), set()
    with open(path, 'rb') as handle:
        for line in handle:
            if line.startswith(b'#') or not line.strip():
                continue
            fields = line.split(b'\t', 8)
            if len(fields) < 9:
                continue
            contig = fields[0].decode('utf-8', 'replace')
            feature = fields[2].decode('utf-8', 'replace')
            contigs.add(contig)
            features[feature] += 1
            if feature == 'gene':
                genesPerContig[contig] += 1
                match = GENE_BIOTYPE.search(fields[8])
                biotypes[match.group(1).decode('utf-8', 'replace') if match else 'not annotated'] += 1
    return {'features': dict(features), 'biotypes': dict(biotypes), 'genesPerContig': dict(genesPerContig),
            'gtfOnly': sorted(contigs - set(fastaContigs)),
            'unannotated': sorted(set(fastaContigs) - contigs)}


PARTIAL_SUFFIX = '.part'

class GenomesViewer(ProtocolViewer):
    """Reference genome quality control: metadata and provenance, sequence names
    and lengths (naming convention must match VCF and VEP resources) and the
    content of the GTF annotation (feature types and gene biotypes)."""

    _label = 'Reference genomes viewer'
    _targets = [ProtDownloadGenomes, ProtImportGenomes]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='Reference genomes')
        genomes = getattr(self.protocol, 'referenceGenomes', None)
        if genomes is None:
            return
        labels = ['{} - {} ({})'.format(genome.getScientificName() or '?', genome.getAssembly() or '?',
                                         genome.getSource() or '?') for genome in self._genomes()]
        form.addParam('genomeIndex', EnumParam, default=0, choices=labels or ['-'],
                      display=EnumParam.DISPLAY_COMBO, label='Genome:',
                      condition=str(len(labels) > 1),
                      help='Genome of the output set ({} genomes) used by the views below.'.format(len(labels)))
        form.addParam('overview', LabelParam, label='Show genome metadata')
        form.addParam('sequences', LabelParam, label='Show sequence names and lengths',
                      help='The first time, a temporary FASTA index may be built if the protocol '
                           'did not create one (a few seconds to a minute for large genomes).')
        form.addParam('annotation', LabelParam, label='Show annotation content (GTF)',
                      help='Large annotations (several GB) take one or two minutes the first time; '
                           'the result is cached in the protocol tmp directory.')

    def _getVisualizeDict(self):
        return {'overview': self._overview, 'sequences': self._sequences, 'annotation': self._annotation}

    # -------------------------------------------------------
    # Helpers
    # -------------------------------------------------------

    def _genomes(self):
        # Scipion sets reuse one object while iterating: clone each item,
        # otherwise every entry would be the last genome of the set.
        return [genome.clone() for genome in self.protocol.referenceGenomes]

    def _genome(self):
        genomes = self._genomes()
        index = self.genomeIndex.get() if hasattr(self, 'genomeIndex') else 0
        if not 0 <= index < len(genomes):
            raise RuntimeError('Genome index must be between 0 and {}.'.format(len(genomes) - 1))
        return genomes[index]

    def _path(self, path):
        if not path:
            return None
        return path if os.path.isabs(path) else self.getProject().getPath(path)

    def _cachePath(self, source, suffix):
        stat = os.stat(source)
        key = hashlib.sha1('{}|{}|{}'.format(os.path.realpath(source), stat.st_size,
                                             stat.st_mtime_ns).encode()).hexdigest()[:16]
        directory = self.protocol._getTmpPath('viewer')
        os.makedirs(directory, exist_ok=True)
        return os.path.join(directory, '{}_{}'.format(key, suffix))

    def _contigs(self, fasta):
        """Sequence lengths from the FASTA index; build a temporary one if needed."""
        index = fasta + '.fai'
        if not GATKPreparationMixin.isCurrentIndex(index, fasta):
            index = self._cachePath(fasta, 'genome.fai')
            if not os.path.isfile(index):
                command = '{} && samtools faidx {} --fai-idx {}'.format(
                    Plugin.getEnvActivationCommand(RNASEQ_DIC), shlex.quote(fasta), shlex.quote(index + PARTIAL_SUFFIX))
                subprocess.check_call(command, shell=True, executable='/bin/bash', env=Plugin.getEnviron(),
                                      stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
                os.replace(index + PARTIAL_SUFFIX, index)
        return GATKPreparationMixin.readFastaIndex(index)

    def _runInBackground(self, title, work, done):
        """Run slow file scans without freezing the Scipion window."""
        result = {}
        window = tk.Toplevel(self.getTkRoot())
        window.title(title)
        ttk.Label(window, text='{}...'.format(title), padding=15).pack(fill='x')
        progress = ttk.Progressbar(window, mode='indeterminate', length=360)
        progress.pack(padx=15, pady=(0, 15))
        progress.start()

        def target():
            try:
                result['value'] = work()
            except Exception as error:  # reported in the GUI thread
                result['error'] = error

        thread = threading.Thread(target=target, daemon=True)
        thread.start()

        def poll():
            if thread.is_alive():
                window.after(300, poll)
                return
            window.destroy()
            if 'error' in result:
                self.errorMessage(str(result['error']), title).show()
            else:
                done(result['value'])

        window.after(300, poll)
        return []

    # -------------------------------------------------------
    # Views
    # -------------------------------------------------------

    def _overview(self, paramName=None):
        try:
            genome = self._genome()
        except RuntimeError as error:
            return [self.errorMessage(str(error), 'Genome metadata')]
        fasta, gtf = self._path(genome.getFastaFile()), self._path(genome.getGtfFile())
        length = genome.getGenomeLength()
        rows = [('Species', genome.getScientificName()), ('Taxonomy ID', genome.getTaxonomyId()),
                ('Assembly', genome.getAssembly()), ('Source', genome.getSource()),
                ('Release / accession', genome.getRelease()),
                ('Assembly accession', genome.getAssemblyAccession()),
                ('Annotation release', genome.getAnnotationRelease()),
                ('Ensembl species / collection', ' / '.join(value for value in (
                    genome.getEnsemblSpecies(), genome.getCollection()) if value)),
                ('Sequences', genome.getSequenceCount()),
                ('Genome length', '{:,} bp ({:.2f} Gb)'.format(length, length / 1e9) if length else None),
                ('FASTA', fasta), ('FASTA index (.fai)', 'available' if fasta and
                                   GATKPreparationMixin.isCurrentIndex(fasta + '.fai', fasta) else 'not created'),
                ('GTF annotation', gtf or 'not provided'), ('Annotation status', genome.getAnnotationStatus()),
                ('Validation', genome.getValidationStatus()), ('FASTA checksum', genome.getFastaChecksum()),
                ('GTF checksum', genome.getGtfChecksum()), ('FASTA URL', genome.getFastaUrl()),
                ('GTF URL', genome.getGtfUrl()), ('Download date', genome.getDownloadDate())]
        rows = [(label, value) for label, value in rows if value not in (None, '')]
        TableView(headerList=['Property', 'Value'], dataList=rows, title='Genome metadata',
                  height=len(rows), width=1000)
        return []

    def _sequences(self, paramName=None):
        try:
            genome = self._genome()
            fasta = self._path(genome.getFastaFile())
            GATKPreparationMixin.checkNonempty(fasta, 'Reference FASTA')
        except (RuntimeError, OSError) as error:
            return [self.errorMessage(str(error), 'Sequences')]

        def show(contigs):
            ordered = sorted(contigs.items(), key=lambda item: -item[1])
            total = sum(contigs.values())
            style = namingStyle(contigs)
            plot = EmPlotter(windowTitle='Sequence lengths', figsize=(10, 7))
            shown = ordered[:50]
            ax = plot.createSubPlot('{} sequences, {:.2f} Gb; naming: {}{}'.format(
                len(contigs), total / 1e9, style, ' (largest 50 shown)' if len(ordered) > 50 else ''),
                'Length (Mb)', '')
            ax.barh([name for name, _ in shown][::-1], [length / 1e6 for _, length in shown][::-1],
                    color='#5b8db8')
            ax.tick_params(axis='y', labelsize=7)
            plot.show()
            rows = [(name, '{:,}'.format(length), '{:.3f}'.format(100 * length / total))
                    for name, length in ordered]
            showSearchableTable(self.getTkRoot(), 'Sequences ({}); VCF and VEP resources must use the '
                                'same names'.format(style), ['Sequence', 'Length (bp)', '% of genome'], rows)

        return self._runInBackground('Reading sequence lengths', lambda: self._contigs(fasta), show)

    def _annotation(self, paramName=None):
        try:
            genome = self._genome()
            fasta, gtf = self._path(genome.getFastaFile()), self._path(genome.getGtfFile())
            if not gtf or not os.path.isfile(gtf):
                return [self.infoMessage('This genome has no GTF annotation.', 'Annotation')]
        except (RuntimeError, OSError) as error:
            return [self.errorMessage(str(error), 'Annotation')]

        def work():
            cache = self._cachePath(gtf, 'gtf_summary.json')
            if os.path.isfile(cache):
                with open(cache) as handle:
                    return json.load(handle)
            summary = summarizeGtf(gtf, self._contigs(fasta))
            with open(cache + PARTIAL_SUFFIX, 'w') as handle:
                json.dump(summary, handle)
            os.replace(cache + PARTIAL_SUFFIX, cache)
            return summary

        def show(summary):
            features, biotypes = Counter(summary['features']), Counter(summary['biotypes'])
            plot = EmPlotter(x=1, y=2, windowTitle='Annotation content', figsize=(15, 6))
            plotCounts(plot.createSubPlot('Features', 'Records', ''), features, 'GTF feature types', 'Records',
                       top=15)
            if biotypes:
                plotCounts(plot.createSubPlot('Biotypes', 'Genes', ''), biotypes, 'Gene biotypes (top 15)',
                           'Genes', top=15)
            plot.show()
            rows = [('Genes', '{:,}'.format(features.get('gene', 0))),
                    ('Transcripts', '{:,}'.format(features.get('transcript', 0))),
                    ('Exons', '{:,}'.format(features.get('exon', 0))),
                    ('CDS records', '{:,}'.format(features.get('CDS', 0))),
                    ('Protein-coding genes', '{:,}'.format(biotypes.get('protein_coding', 0))),
                    ('Annotated sequences', '{:,}'.format(len(summary['genesPerContig']))),
                    ('GTF sequences absent from the FASTA', '{:,}{}'.format(
                        len(summary['gtfOnly']), ': ' + ', '.join(summary['gtfOnly'][:10]) if summary['gtfOnly'] else '')),
                    ('FASTA sequences without annotation', '{:,}{}'.format(
                        len(summary['unannotated']), ': ' + ', '.join(summary['unannotated'][:10])
                        if summary['unannotated'] else ''))]
            TableView(headerList=['Annotation', 'Value'], dataList=rows, title='Annotation summary',
                      height=len(rows), width=900)

        return self._runInBackground('Reading the GTF annotation', work, show)
