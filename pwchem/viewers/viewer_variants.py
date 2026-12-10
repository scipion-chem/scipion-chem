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

"""Viewers for the variant branch of the RNA-seq workflow: Mutect2 calls,
VCF comparisons, VEP annotations, mutant peptide candidates and Arriba fusions."""

import csv
import gzip
import math
import re
import tkinter as tk
from collections import Counter
from tkinter import ttk

from pyworkflow.protocol.params import LabelParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer
from pwem.viewers import EmPlotter, TableView

from pwchem.protocols import (ProtGATKMutect2, ProtBCFToolsIsec, ProtVEP, ProtVEPToAminoacids, ProtArriba,
                              ProtPVACSeq)
from pwchem.utils.utilsRNA import iterVepRows

MAX_TABLE_ROWS = 5000
TRANSITIONS = {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}
COMPLEMENT = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
SUBSTITUTIONS = ['C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G']
AF_CONCORDANCE = 'Allele fraction concordance'
ANNOTATION_ROWS = 'Annotation rows'
CANDIDATE_EXPRESSION = 'Candidate expression'
ARRIBA_FUSIONS = 'Arriba fusions'


# -------------------------------------------------------
# VCF parsing
# -------------------------------------------------------

def toFloat(value):
    try:
        value = float(value)
        return value if math.isfinite(value) else None
    except (TypeError, ValueError):
        return None


def variantType(ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return 'SNV'
    if len(ref) == len(alt):
        return 'MNV'
    return 'Insertion' if len(alt) > len(ref) else 'Deletion'


def substitutionClass(ref, alt):
    """Pyrimidine-centred substitution class (C>T also counts G>A)."""
    if ref in 'AG':
        ref, alt = COMPLEMENT.get(ref, ref), COMPLEMENT.get(alt, alt)
    name = '{}>{}'.format(ref, alt)
    return name if name in SUBSTITUTIONS else None


def iterVcfRecords(path):
    """Yield VCF records with per-sample FORMAT values. Plain or gzip/BGZF input."""
    with open(path, 'rb') as handle:
        compressed = handle.read(2) == b'\x1f\x8b'
    opener = gzip.open if compressed else open
    samples = []
    with opener(path, 'rt') as handle:
        for line in handle:
            if line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                samples = line.rstrip('\r\n').split('\t')[9:]
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) < 8:
                continue
            record = {'CHROM': fields[0], 'POS': fields[1], 'REF': fields[3].upper(),
                      'ALT': fields[4].upper(), 'FILTER': fields[6], 'samples': {}}
            if len(fields) > 9:
                keys = fields[8].split(':')
                for sample, values in zip(samples, fields[9:]):
                    record['samples'][sample] = dict(zip(keys, values.split(':')))
            yield record


def sampleAlleleFraction(values):
    """Allele fraction of the first ALT from FORMAT/AF or FORMAT/AD."""
    if not values:
        return None
    fraction = toFloat((values.get('AF') or '').split(',')[0])
    if fraction is not None:
        return fraction
    depths = [toFloat(value) for value in (values.get('AD') or '').split(',')]
    if len(depths) > 1 and None not in depths and sum(depths) > 0:
        return depths[1] / sum(depths)
    return None


def sampleDepth(values):
    if not values:
        return None
    depth = toFloat(values.get('DP'))
    if depth is not None:
        return depth
    depths = [toFloat(value) for value in (values.get('AD') or '').split(',')]
    return sum(depths) if depths and None not in depths else None


def countVariantClasses(stats, record):
    """Add one record to the variant class, filter and substitution counts."""
    alts = record['ALT'].split(',')
    alt = alts[0]
    stats['records'] += 1
    stats['multiallelic'] += len(alts) > 1
    stats['chromosomes'][record['CHROM']] += 1
    for name in record['FILTER'].split(';'):
        stats['filters'][name] += 1
    stats['pass'] += record['FILTER'] == 'PASS'
    kind = variantType(record['REF'], alt)
    stats['types'][kind] += 1
    substitution = substitutionClass(record['REF'], alt) if kind == 'SNV' else None
    if substitution:
        stats['substitutions'][substitution] += 1
        stats['transitions' if (record['REF'], alt) in TRANSITIONS else 'transversions'] += 1


def collectSampleValues(stats, record, tumorSample=None, normalSample=None):
    """Add tumor allele fraction and depth and normal allele fraction of one record."""
    samples = record['samples']
    tumor = samples.get(tumorSample) if tumorSample else None
    if tumor is None and len(samples) == 1:
        tumor = samples[next(iter(samples))]
    for key, value in (('tumorAF', sampleAlleleFraction(tumor)), ('tumorDP', sampleDepth(tumor)),
                       ('normalAF', sampleAlleleFraction(samples.get(normalSample)))):
        if value is not None:
            stats[key].append(value)


def summarizeVcf(path, tumorSample=None, normalSample=None):
    """Count variant classes, filters and collect allele fractions and depths."""
    stats = {'records': 0, 'pass': 0, 'multiallelic': 0, 'types': Counter(), 'filters': Counter(),
             'substitutions': Counter(), 'transitions': 0, 'transversions': 0,
             'tumorAF': [], 'tumorDP': [], 'normalAF': [], 'chromosomes': Counter()}
    for record in iterVcfRecords(path):
        countVariantClasses(stats, record)
        collectSampleValues(stats, record, tumorSample, normalSample)
    return stats


def vcfTableRows(path, tumorSample=None, normalSample=None):
    columns = ['CHROM', 'POS', 'REF', 'ALT', 'Type', 'FILTER', 'Tumor AF', 'Tumor DP']
    if normalSample:
        columns += ['Normal AF', 'Normal DP']
    rows = []
    for record in iterVcfRecords(path):
        samples = record['samples']
        tumor = samples.get(tumorSample) if tumorSample else None
        if tumor is None and len(samples) == 1:
            tumor = next(iter(samples.values()))
        row = [record['CHROM'], record['POS'], record['REF'], record['ALT'],
               variantType(record['REF'], record['ALT'].split(',')[0]), record['FILTER'],
               formatNumber(sampleAlleleFraction(tumor), 3), formatNumber(sampleDepth(tumor), 0)]
        if normalSample:
            normal = samples.get(normalSample)
            row += [formatNumber(sampleAlleleFraction(normal), 3), formatNumber(sampleDepth(normal), 0)]
        rows.append(row)
    return columns, rows


def formatNumber(value, digits):
    if value is None:
        return ''
    return '{:.{}f}'.format(value, digits)


# -------------------------------------------------------
# Shared widgets and plots
# -------------------------------------------------------

def tableSortKey(value):
    number = toFloat(value)
    return (0, number, '') if number is not None else (1, 0, str(value).lower())


def showSearchableTable(parent, title, columns, rows):
    """Sortable table with a free-text filter over all columns."""
    window = tk.Toplevel(parent)
    window.title(title)
    query = tk.StringVar()
    ttk.Label(window, text='Search all columns:').pack(anchor='w', padx=5, pady=(5, 0))
    ttk.Entry(window, textvariable=query).pack(fill='x', padx=5)
    status = ttk.Label(window, text='')
    status.pack(anchor='w', padx=5)
    frame = ttk.Frame(window)
    frame.pack(fill='both', expand=True)
    tree = ttk.Treeview(frame, columns=columns, show='headings', height=22)
    vertical = ttk.Scrollbar(frame, orient='vertical', command=tree.yview)
    horizontal = ttk.Scrollbar(frame, orient='horizontal', command=tree.xview)
    tree.configure(yscrollcommand=vertical.set, xscrollcommand=horizontal.set)
    tree.grid(row=0, column=0, sticky='nsew')
    vertical.grid(row=0, column=1, sticky='ns')
    horizontal.grid(row=1, column=0, sticky='ew')
    frame.rowconfigure(0, weight=1)
    frame.columnconfigure(0, weight=1)
    state = {'rows': [list(map(str, row)) for row in rows]}

    def refresh(*args):
        tree.delete(*tree.get_children())
        term = query.get().lower()
        matches = [row for row in state['rows'] if not term or any(term in value.lower() for value in row)]
        for row in matches[:MAX_TABLE_ROWS]:
            tree.insert('', 'end', values=row)
        shown = min(len(matches), MAX_TABLE_ROWS)
        status.configure(text='{:,} of {:,} rows shown{}'.format(
            shown, len(state['rows']), '' if len(matches) <= MAX_TABLE_ROWS else
            ' (first {:,} matches; refine the search)'.format(MAX_TABLE_ROWS)))

    def sortBy(index, reverse=False):
        state['rows'].sort(key=lambda row: tableSortKey(row[index]), reverse=reverse)
        tree.heading(columns[index], command=lambda: sortBy(index, not reverse))
        refresh()

    for index, column in enumerate(columns):
        tree.heading(column, text=column, command=lambda i=index: sortBy(i))
        tree.column(column, width=max(80, min(260, 9 * len(column) + 30)), stretch=True)
    query.trace_add('write', refresh)
    refresh()


def plotCounts(ax, counts, title, xlabel='Count', top=None):
    """Horizontal bars with counts and percentages. A list of (name, value)
    pairs keeps its order; a Counter is sorted by decreasing count."""
    if isinstance(counts, Counter):
        items = counts.most_common(top)
    else:
        items = list(counts)
    items = items[::-1]
    total = sum(value for _, value in items)
    bars = ax.barh([name for name, _ in items], [value for _, value in items], color='#5b8db8')
    for bar, (_, value) in zip(bars, items):
        ax.text(bar.get_width(), bar.get_y() + bar.get_height() / 2,
                ' {:,} ({:.1f}%)'.format(value, 100 * value / total if total else 0), va='center', fontsize=8)
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_xlim(0, max([value for _, value in items] + [1]) * 1.35)


def plotSubstitutions(ax, substitutions):
    values = [substitutions.get(name, 0) for name in SUBSTITUTIONS]
    colors = ['#03bcee', '#010101', '#e32926', '#cac9c9', '#a1ce63', '#ebc6c4']
    ax.bar(SUBSTITUTIONS, values, color=colors)
    ax.set_title('SNV substitution spectrum\n(T>C includes A>G: possible A-to-I RNA editing)', fontsize=9)
    ax.set_ylabel('SNVs')


# -------------------------------------------------------
# Mutect2
# -------------------------------------------------------

class Mutect2Viewer(ProtocolViewer):
    """Quality control of Mutect2 candidate calls: variant classes, filters,
    substitution spectrum, tumor allele fractions and depths, and the call table."""

    _label = 'GATK Mutect2 results'
    _targets = [ProtGATKMutect2]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='Mutect2 calls')
        if getattr(self.protocol, 'outputVCF', None) is None:
            return
        form.addParam('summary', LabelParam, label='Show call summary')
        form.addParam('profile', LabelParam, label='Show variant profile (types, filters, spectrum)')
        form.addParam('fractions', LabelParam, label='Show allele fraction and depth distributions',
                      help='Tumor allele fraction (FORMAT/AF) and depth (FORMAT/DP). Useful to choose '
                           'depth and allele-fraction thresholds; low-depth, low-fraction calls in '
                           'RNA-seq are frequently artefacts.')
        form.addParam('table', LabelParam, label='Open variant table')

    def _getVisualizeDict(self):
        return {'summary': self._summary, 'profile': self._profile,
                'fractions': self._fractions, 'table': self._table}

    def _vcf(self):
        return self.protocol.outputVCF

    def _stats(self):
        vcf = self._vcf()
        return summarizeVcf(vcf.getFileName(), vcf.getTumorSample(), vcf.getNormalSample())

    def _summary(self, paramName=None):
        try:
            vcf, stats = self._vcf(), self._stats()
        except (OSError, ValueError, EOFError) as error:
            return [self.errorMessage(str(error), 'Mutect2 summary')]
        titv = stats['transitions'] / stats['transversions'] if stats['transversions'] else None
        tumorAF = sorted(stats['tumorAF'])
        tumorDP = sorted(stats['tumorDP'])
        rows = [('Calling mode', 'Tumor-normal' if vcf.getNormalSample() else 'Tumor-only'),
                ('Tumor sample', vcf.getTumorSample() or 'unknown'),
                ('Normal sample', vcf.getNormalSample() or '-'),
                ('FilterMutectCalls', 'applied' if vcf.getFilteringApplied() else 'not applied'),
                ('Records', '{:,}'.format(stats['records'])),
                ('PASS records', '{:,}'.format(stats['pass']) if vcf.getFilteringApplied() else 'n/a (not filtered)'),
                ('Multi-allelic records', '{:,}'.format(stats['multiallelic']))]
        rows += [('{} records'.format(name), '{:,}'.format(count)) for name, count in stats['types'].most_common()]
        rows += [('Ti/Tv ratio (SNVs)', '{:.2f}'.format(titv) if titv is not None else 'n/a'),
                 ('Median tumor allele fraction', formatNumber(medianValue(tumorAF), 3) or 'n/a'),
                 ('Median tumor depth', formatNumber(medianValue(tumorDP), 0) or 'n/a'),
                 ('Calls with tumor depth < 10', '{:,}'.format(sum(1 for value in tumorDP if value < 10))),
                 ('Contigs with calls', '{:,}'.format(len(stats['chromosomes']))),
                 ('Species / assembly', '{} / {}'.format(vcf.getScientificName() or 'unknown',
                                                        vcf.getAssembly() or 'unknown')),
                 ('VCF', vcf.getFileName())]
        TableView(headerList=['Metric', 'Value'], dataList=rows, title='Mutect2 call summary',
                  height=len(rows), width=900)
        return []

    def _profile(self, paramName=None):
        try:
            stats = self._stats()
        except (OSError, ValueError, EOFError) as error:
            return [self.errorMessage(str(error), 'Variant profile')]
        if not stats['records']:
            return [self.infoMessage('The VCF contains no variant records.', 'Variant profile')]
        plot = EmPlotter(x=1, y=3, windowTitle='Mutect2 variant profile', figsize=(15, 5))
        plotCounts(plot.createSubPlot('Variant types', 'Records', ''), stats['types'], 'Variant types', 'Records')
        plotCounts(plot.createSubPlot('FILTER', 'Records', ''), stats['filters'],
                   'FILTER values' if self._vcf().getFilteringApplied() else 'FILTER (not filtered)', 'Records')
        plotSubstitutions(plot.createSubPlot('Spectrum', '', 'SNVs'), stats['substitutions'])
        return [plot]

    def _fractions(self, paramName=None):
        try:
            stats = self._stats()
        except (OSError, ValueError, EOFError) as error:
            return [self.errorMessage(str(error), 'Allele fractions')]
        if not stats['tumorAF'] and not stats['tumorDP']:
            return [self.infoMessage('No FORMAT/AF or FORMAT/DP values were found.', 'Allele fractions')]
        plot = EmPlotter(x=1, y=2, windowTitle='Allele fraction and depth', figsize=(12, 5))
        ax = plot.createSubPlot('Allele fraction', 'Allele fraction', 'Calls')
        ax.hist(stats['tumorAF'], bins=40, range=(0, 1), alpha=0.7, label='Tumor')
        if stats['normalAF']:
            ax.hist(stats['normalAF'], bins=40, range=(0, 1), alpha=0.5, label='Normal')
        ax.legend()
        ax = plot.createSubPlot('Tumor depth', 'log10(depth)', 'Calls')
        ax.hist([math.log10(value) for value in stats['tumorDP'] if value > 0], bins=40, color='#73a9a2')
        ax.axvline(1, color='#d97958', linestyle='--', label='depth = 10')
        ax.legend()
        return [plot]

    def _table(self, paramName=None):
        vcf = self._vcf()
        try:
            columns, rows = vcfTableRows(vcf.getFileName(), vcf.getTumorSample(), vcf.getNormalSample())
        except (OSError, ValueError, EOFError) as error:
            return [self.errorMessage(str(error), 'Variant table')]
        showSearchableTable(self.getTkRoot(), 'Mutect2 calls', columns, rows)
        return []


def medianValue(values):
    if not values:
        return None
    middle = len(values) // 2
    return values[middle] if len(values) % 2 else (values[middle - 1] + values[middle]) / 2


# -------------------------------------------------------
# bcftools isec
# -------------------------------------------------------

class BCFToolsIsecViewer(ProtocolViewer):
    """Compare two call sets (e.g. cell line and allograft): partition sizes,
    allele-fraction concordance of shared variants and the selected records."""

    _label = 'VCF comparison results'
    _targets = [ProtBCFToolsIsec]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='VCF comparison')
        if getattr(self.protocol, 'outputVCF', None) is None:
            return
        form.addParam('partitions', LabelParam, label='Show shared and exclusive variants')
        form.addParam('concordance', LabelParam, label='Compare allele fractions of shared variants',
                      help='Shared variants with similar allele fractions in both samples are more '
                           'likely to be true, clonal events.')
        form.addParam('table', LabelParam, label='Open selected records')

    def _getVisualizeDict(self):
        return {'partitions': self._partitions, 'concordance': self._concordance, 'table': self._table}

    def _labels(self):
        names = []
        for index, pointer in enumerate((self.protocol.inputFirst, self.protocol.inputSecond), 1):
            obj = pointer.get()
            names.append((obj.getTumorSample() if obj is not None else None) or 'VCF {}'.format(index))
        if names[0] == names[1]:
            names = ['{} (first)'.format(names[0]), '{} (second)'.format(names[1])]
        return names

    def _partition(self, filename):
        return self.protocol._getExtraPath('partitions', filename)

    def _count(self, filename):
        return sum(1 for _ in iterVcfRecords(self._partition(filename)))

    def _partitions(self, paramName=None):
        try:
            first, second = self._labels()
            counts = [('Exclusive to ' + first, self._count('0000.vcf')),
                      ('Shared', self._count('0002.vcf')),
                      ('Exclusive to ' + second, self._count('0001.vcf'))]
        except (OSError, ValueError, EOFError) as error:
            return [self.errorMessage(str(error), 'VCF partitions')]
        plot = EmPlotter(windowTitle='VCF comparison', figsize=(8, 4))
        ax = plot.createSubPlot('Variants by partition (identical position and alleles)', 'Records', '')
        plotCounts(ax, counts, 'Variants by partition (identical position and alleles)', 'Records')
        union = sum(value for _, value in counts)
        ax.set_xlabel('Records; Jaccard index = {}'.format(
            '{:.3f}'.format(counts[1][1] / union) if union else 'n/a'))
        return [plot]

    @staticmethod
    def _fractions(path, sample):
        """Allele fraction of the tumor sample (the only sample in tumor-only VCFs)."""
        values = {}
        for record in iterVcfRecords(path):
            samples = record['samples']
            sampleValues = samples.get(sample) if sample else None
            if sampleValues is None and len(samples) == 1:
                sampleValues = next(iter(samples.values()))
            if sampleValues:
                fraction = sampleAlleleFraction(sampleValues)
                if fraction is not None:
                    values[(record['CHROM'], record['POS'], record['REF'], record['ALT'])] = fraction
        return values

    def _concordance(self, paramName=None):
        try:
            first = self._fractions(self._partition('0002.vcf'), self.protocol.inputFirst.get().getTumorSample())
            second = self._fractions(self._partition('0003.vcf'), self.protocol.inputSecond.get().getTumorSample())
        except (OSError, ValueError, EOFError) as error:
            return [self.errorMessage(str(error), AF_CONCORDANCE)]
        keys = sorted(first.keys() & second.keys())
        if not keys:
            return [self.infoMessage('No shared variants with allele fractions in both samples.',
                                     AF_CONCORDANCE)]
        x, y = [first[key] for key in keys], [second[key] for key in keys]
        labels = self._labels()
        plot = EmPlotter(windowTitle=AF_CONCORDANCE, figsize=(6, 6))
        ax = plot.createSubPlot('Shared variants (n = {:,})'.format(len(keys)),
                                'Allele fraction, ' + labels[0], 'Allele fraction, ' + labels[1])
        ax.scatter(x, y, s=10, alpha=0.6)
        ax.plot([0, 1], [0, 1], color='grey', linestyle='--', linewidth=0.8)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        return [plot]

    def _table(self, paramName=None):
        try:
            output = self.protocol.outputVCF
            columns, rows = vcfTableRows(output.getFileName(), output.getTumorSample())
        except (OSError, ValueError, EOFError) as error:
            return [self.errorMessage(str(error), 'Selected records')]
        showSearchableTable(self.getTkRoot(), 'Selected records: {}'.format(
            self.protocol.PARTITIONS[self.protocol.selection.get()]), columns[:-2] + ['AF', 'DP'], rows)
        return []


# -------------------------------------------------------
# VEP
# -------------------------------------------------------

def consequenceTerms(row):
    return [term for term in re.split(r'[,&]', row.get('Consequence') or '') if term]


class VEPViewer(ProtocolViewer):
    """Effect profile of the annotated variants, most affected genes and the
    annotation table (one row per variant and transcript effect)."""

    _label = 'VEP annotation results'
    _targets = [ProtVEP]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='VEP annotation')
        if getattr(self.protocol, 'outputAnnotations', None) is None:
            return
        form.addParam('summary', LabelParam, label='Show annotation summary')
        form.addParam('consequences', LabelParam, label='Show consequence and impact profile',
                      help='Computed over all annotation rows (before missense selection).')
        form.addParam('genes', LabelParam, label='Show genes with most selected variants')
        form.addParam('table', LabelParam, label='Open selected annotations')

    def _getVisualizeDict(self):
        return {'summary': self._summary, 'consequences': self._consequences,
                'genes': self._genes, 'table': self._table}

    def _summary(self, paramName=None):
        rows = [(line,) for line in self.protocol._summary()]
        TableView(headerList=['VEP annotation'], dataList=rows, title='VEP annotation summary',
                  height=max(3, len(rows)), width=1000)
        return []

    def consequenceTerms(self, paramName=None):
        try:
            consequences, impacts = Counter(), Counter()
            for row in iterVepRows(self.protocol.outputAllAnnotations.getFileName()):
                consequences.update(consequenceTerms(row))
                if row.get('IMPACT'):
                    impacts[row['IMPACT']] += 1
        except (OSError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Consequences')]
        if not consequences:
            return [self.infoMessage('The annotation table is empty.', 'Consequences')]
        plot = EmPlotter(x=1, y=2 if impacts else 1, windowTitle='VEP consequences', figsize=(14, 6))
        plotCounts(plot.createSubPlot('Consequences', ANNOTATION_ROWS, ''), consequences,
                   'Consequence terms (top 20)', ANNOTATION_ROWS, top=20)
        if impacts:
            plotCounts(plot.createSubPlot('Impact', ANNOTATION_ROWS, ''), impacts, 'Predicted impact',
                       ANNOTATION_ROWS)
        return [plot]

    def _genes(self, paramName=None):
        try:
            genes = {}
            for row in iterVepRows(self.protocol.outputAnnotations.getFileName()):
                symbol = row.get('SYMBOL') if row.get('SYMBOL') not in (None, '', '-') else row.get('Gene')
                genes.setdefault(symbol, set()).add(row['Uploaded_variation'] or row['Location'])
        except (OSError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Genes')]
        if not genes:
            return [self.infoMessage('No selected annotations.', 'Genes')]
        plot = EmPlotter(windowTitle='Genes with most selected variants', figsize=(8, 7))
        plotCounts(plot.createSubPlot('Genes', 'Distinct variants', ''),
                   Counter({gene: len(variants) for gene, variants in genes.items()}),
                   'Genes with most selected variants (top 30)', 'Distinct variants', top=30)
        return [plot]

    def _table(self, paramName=None):
        wanted = ['Uploaded_variation', 'Location', 'Allele', 'SYMBOL', 'Gene', 'Feature', 'Consequence',
                  'IMPACT', 'Protein_position', 'Amino_acids', 'Codons', 'Existing_variation',
                  'TSL', 'UNIPARC', 'SWISSPROT', 'ENSP']
        try:
            rows = list(iterVepRows(self.protocol.outputAnnotations.getFileName()))
        except (OSError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Annotations')]
        columns = [column for column in wanted if any(column in row for row in rows[:1000])] or wanted[:9]
        showSearchableTable(self.getTkRoot(), 'VEP annotations ({})'.format(
            self.protocol.outputAnnotations.getSelection()), columns,
            [[row.get(column, '') for column in columns] for row in rows])
        return []


# -------------------------------------------------------
# VEP to amino acids
# -------------------------------------------------------

class VEPToAminoacidsViewer(ProtocolViewer):
    """Mutant peptide candidates, reasons for rejected effects and the
    expression of the mutated genes."""

    _label = 'Mutant peptide results'
    _targets = [ProtVEPToAminoacids]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='Mutant peptides')
        if getattr(self.protocol, 'outputMutations', None) is None:
            return
        form.addParam('candidates', LabelParam, label='Open peptide candidates (candidates.csv)')
        form.addParam('mutations', LabelParam, label='Open accepted mutations with WT/MUT windows')
        form.addParam('rejected', LabelParam, label='Show rejected effects by reason',
                      help='Many reference_residue_mismatch rejections suggest that the protein '
                           'sequences and the VEP annotation do not share the same assembly/release.')
        form.addParam('expression', LabelParam, label='Show expression of candidate genes')

    def _getVisualizeDict(self):
        return {'candidates': self._candidates, 'mutations': self._mutations,
                'rejected': self._rejected, 'expression': self._expression}

    def _output(self):
        return self.protocol.outputMutations

    @staticmethod
    def _read(path, delimiter):
        with open(path, newline='') as handle:
            reader = csv.reader(handle, delimiter=delimiter)
            header = next(reader, [])
            return header, list(reader)

    def _open(self, path, delimiter, title):
        try:
            header, rows = self._read(path, delimiter)
        except OSError as error:
            return [self.errorMessage(str(error), title)]
        showSearchableTable(self.getTkRoot(), title, header, rows)
        return []

    def _candidates(self, paramName=None):
        return self._open(self._output().getFileName(), ',', 'Mutant peptide candidates')

    def _mutations(self, paramName=None):
        return self._open(self._output().getMutationsFile(), '\t', 'Accepted mutations')

    def _rejected(self, paramName=None):
        try:
            reasons = Counter(self.protocol.readRejectionReasons(self._output().getRejectedFile()))
            accepted = len(self._read(self._output().getMutationsFile(), '\t')[1])
        except OSError as error:
            return [self.errorMessage(str(error), 'Rejected effects')]
        if not reasons:
            return [self.infoMessage('No effects were rejected ({:,} accepted).'.format(accepted),
                                     'Rejected effects')]
        reasons['accepted'] = accepted
        plot = EmPlotter(windowTitle='Effects by outcome', figsize=(9, 5))
        plotCounts(plot.createSubPlot('Effects', 'Transcript effects', ''), reasons,
                   'Transcript effects by outcome', 'Transcript effects')
        return [plot]

    def _expression(self, paramName=None):
        try:
            header, rows = self._read(self._output().getFileName(), ',')
            column = header.index('FPKM')
            values = [toFloat(row[column]) for row in rows]
        except (OSError, ValueError) as error:
            return [self.errorMessage(str(error), CANDIDATE_EXPRESSION)]
        values = [value for value in values if value is not None]
        if not values:
            return [self.infoMessage('No candidates.', CANDIDATE_EXPRESSION)]
        zero = sum(1 for value in values if value == 0)
        plot = EmPlotter(windowTitle=CANDIDATE_EXPRESSION, figsize=(8, 5))
        ax = plot.createSubPlot('Expression of candidate peptides ({:,}; {:,} with FPKM = 0)'.format(
            len(values), zero), 'log2({} + 1)'.format(self._output().getExpressionColumn() or 'FPKM'),
            'Peptides')
        ax.hist([math.log2(value + 1) for value in values], bins=40, color='#5b8db8')
        return [plot]


# -------------------------------------------------------
# Arriba gene fusions
# -------------------------------------------------------

FUSION_COLUMNS = ['fusion_id', 'gene1', 'gene2', 'type', 'confidence', 'reading_frame', 'breakpoint1',
                  'breakpoint2', 'site1', 'site2', 'split_reads1', 'split_reads2', 'discordant_mates',
                  'coverage1', 'coverage2', 'tags', 'retained_protein_domains', 'peptide_sequence']


class ArribaViewer(ProtocolViewer):
    """Fusion events by type, confidence and reading frame, the fusion table,
    the discarded candidates by filter and the junction peptides."""

    _label = 'Arriba fusion results'
    _targets = [ProtArriba]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='Gene fusions')
        if getattr(self.protocol, 'outputFusions', None) is None:
            return
        form.addParam('summary', LabelParam, label='Show summary')
        form.addParam('profile', LabelParam, label='Show fusions by type, confidence and reading frame')
        form.addParam('fusions', LabelParam, label='Open fusions passing filters')
        form.addParam('filters', LabelParam, label='Show discarded candidates by filter',
                      help='Number of discarded candidates removed by each Arriba filter.')
        form.addParam('peptides', LabelParam, label='Open junction peptides')
        form.addParam('rejected', LabelParam, label='Show fusions without peptide by reason')

    def _getVisualizeDict(self):
        return {'summary': self._summary, 'profile': self._profile, 'fusions': self._fusions,
                'filters': self._filters, 'peptides': self._peptides, 'rejected': self._rejected}

    def _output(self):
        return self.protocol.outputFusions

    def _readFusions(self, path=None):
        return self.protocol.readFusions(path or self._output().getFileName())

    def _summary(self, paramName=None):
        rows = [(line,) for line in self.protocol._summary()]
        TableView(headerList=[ARRIBA_FUSIONS], dataList=rows, title='Arriba summary',
                  height=max(3, len(rows)), width=1000)
        return []

    def _profile(self, paramName=None):
        try:
            fusions = self._readFusions()
        except (OSError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Fusions')]
        if not fusions:
            return [self.infoMessage('No fusion passed the Arriba filters.', 'Fusions')]
        types = Counter(part for row in fusions for part in row['type'].split('/'))
        confidence = [(name, sum(1 for row in fusions if row['confidence'] == name))
                      for name in self.protocol.CONFIDENCES]
        frames = Counter(row['reading_frame'] for row in fusions)
        plot = EmPlotter(x=1, y=3, windowTitle=ARRIBA_FUSIONS, figsize=(16, 5))
        plotCounts(plot.createSubPlot('Type', 'Fusions', ''), types, 'Event type', 'Fusions')
        plotCounts(plot.createSubPlot('Confidence', 'Fusions', ''), confidence, 'Confidence', 'Fusions')
        plotCounts(plot.createSubPlot('Reading frame', 'Fusions', ''), frames, 'Reading frame', 'Fusions')
        return [plot]

    def _fusions(self, paramName=None):
        try:
            fusions = self._readFusions()
        except (OSError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Fusions')]
        showSearchableTable(self.getTkRoot(), ARRIBA_FUSIONS, FUSION_COLUMNS,
                            [[row.get(column, '') for column in FUSION_COLUMNS] for row in fusions])
        return []

    def _filters(self, paramName=None):
        try:
            discarded = self._readFusions(self._output().getDiscardedFile())
        except (OSError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Filters')]
        filters = Counter(re.sub(r'\(.*\)$', '', name) for row in discarded
                          for name in row['filters'].split(',') if name and name != '.')
        if not filters:
            return [self.infoMessage('No discarded candidates.', 'Filters')]
        plot = EmPlotter(windowTitle='Discarded candidates by filter', figsize=(9, 7))
        plotCounts(plot.createSubPlot('Filters', 'Candidates', ''), filters,
                   'Candidates removed by each filter ({:,} discarded)'.format(len(discarded)), 'Candidates')
        return [plot]

    def _peptides(self, paramName=None):
        try:
            with open(self._output().getPeptidesFile(), newline='') as handle:
                reader = csv.reader(handle)
                header = next(reader, [])
                rows = list(reader)
        except OSError as error:
            return [self.errorMessage(str(error), 'Junction peptides')]
        showSearchableTable(self.getTkRoot(), 'Fusion junction peptides', header, rows)
        return []

    def _rejected(self, paramName=None):
        try:
            with open(self._output().getRejectedFile(), newline='') as handle:
                reasons = Counter(row['reason'] for row in csv.DictReader(handle, delimiter='\t'))
        except (OSError, KeyError) as error:
            return [self.errorMessage(str(error), 'Rejected fusions')]
        if not reasons:
            return [self.infoMessage('Every fusion produced a peptide.', 'Rejected fusions')]
        reasons['unique peptides generated'] = self._output().getNumPeptides()
        plot = EmPlotter(windowTitle='Fusions by peptide outcome', figsize=(9, 5))
        plotCounts(plot.createSubPlot('Outcome', 'Fusions', ''), reasons, 'Fusions by peptide outcome', 'Fusions')
        return [plot]


# -------------------------------------------------------
# pVACseq mutant peptides
# -------------------------------------------------------

class PVACSeqViewer(VEPToAminoacidsViewer):
    """Mutant peptides of every protein-altering mutation (and Arriba fusions):
    candidates, all effects, peptides by mutation type and expression."""

    _label = 'pVACseq mutant peptides'
    _targets = [ProtPVACSeq]

    def _defineParams(self, form):
        form.addSection(label='Mutant peptides')
        if getattr(self.protocol, 'outputMutations', None) is None:
            return
        form.addParam('summary', LabelParam, label='Show summary')
        form.addParam('candidates', LabelParam, label='Open peptide candidates (candidates.csv)')
        form.addParam('mutations', LabelParam, label='Open all peptide effects')
        form.addParam('types', LabelParam, label='Show unique peptides by mutation type')
        if self.protocol.inputExpression.get() is not None:
            form.addParam('expression', LabelParam, label='Show expression of candidate genes')

    def _getVisualizeDict(self):
        return {'summary': self._summary, 'candidates': self._candidates, 'mutations': self._mutations,
                'types': self._types, 'expression': self._expression}

    def _summary(self, paramName=None):
        rows = [(line,) for line in self.protocol._summary()]
        TableView(headerList=['pVACseq'], dataList=rows, title='pVACseq summary',
                  height=max(3, len(rows)), width=1000)
        return []

    def _types(self, paramName=None):
        try:
            header, rows = self._read(self._output().getFileName(), ',')
            column = header.index('variant_type')
        except (OSError, ValueError) as error:
            return [self.errorMessage(str(error), 'Mutation types')]
        if not rows:
            return [self.infoMessage('No mutant peptides.', 'Mutation types')]
        plot = EmPlotter(windowTitle='Peptides by mutation type', figsize=(9, 5))
        plotCounts(plot.createSubPlot('Types', 'Unique peptides', ''), Counter(row[column] for row in rows),
                   'Unique mutant peptides by mutation type', 'Unique peptides')
        return [plot]
