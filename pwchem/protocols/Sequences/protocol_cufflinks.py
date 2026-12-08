# **************************************************************************
# *
# * Authors:    Laura Pérez Liens (laura.perez@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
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
import csv
import hashlib
import math
import os
import re
import shutil
import tempfile

from pwem.protocols import EMProtocol
from pyworkflow.protocol.params import EnumParam, FileParam, PointerParam, StringParam

from pwchem.objects import RNASeqExpression
from pwchem.utils.utilsRNA import GATKPreparationMixin


class ProtCufflinks(GATKPreparationMixin, EMProtocol):
    """Assemble transcripts with Cufflinks or compare them with Cuffdiff.

    Cufflinks uses guided assembly (-g). Cuffdiff accepts one coordinate-sorted
    BAM per condition, with configurable labels and no biological replicates.
    Defaults are four threads and fr-unstranded. The native FPKM and
    differential tables, assembled GTF and all tool outputs are retained.

    BAM dictionaries must agree in name, length and order; different FASTA
    files are accepted only when their named sequences have identical SHA-256
    digests. The uncompressed GTF must contain compatible exons with gene_id
    and transcript_id. Inputs are linked locally and never modified. Spliced
    alignments require XS strand tags; SplitNCigarReads changes CIGARs and may
    affect expression estimates. Reference-matched annotations and transcript
    identifiers are needed for downstream interpretation.

    CARVER uses the final prepared BAM for Cufflinks; when a normal is present
    it compares the first and normal BAMs with Cuffdiff. An additional branch
    compares the first and allograft BAMs with the same tumor,normal labels.
    Without a normal, first and allograft samples run separately with Cufflinks.
    VEPtoAminoacids uses the first sample output isoforms.fpkm_tracking.
    Cuffdiff condition columns must be selected explicitly downstream. The
    expression branch remains independent of variant calling.
    """

    _label = 'Cufflinks / Cuffdiff'
    CUFFLINKS = 0
    CUFFDIFF = 1
    CUFFDIFF_CONDITION = 'mode == {}'.format(CUFFDIFF)
    MODES = ['Cufflinks (one sample)', 'Cuffdiff (two samples)']
    LIBRARY_TYPES = ['fr-unstranded', 'fr-firststrand', 'fr-secondstrand']

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('mode', EnumParam, default=self.CUFFLINKS, choices=self.MODES,
                      label='Analysis mode:')
        form.addParam('inputAlignment', PointerParam, pointerClass='AlignmentFile',
                      label='First alignment:', help='Prepared coordinate-sorted BAM.')
        form.addParam('inputComparison', PointerParam, pointerClass='AlignmentFile',
                      condition=self.CUFFDIFF_CONDITION, label='Comparison alignment:',
                      help='Second BAM for Cuffdiff. Only one BAM per condition is supported; '
                           'there are no biological replicates.')
        form.addParam('annotationFile', FileParam, default='', allowsNull=True,
                      label='Annotation GTF:',
                      help='Optional override. Otherwise use the first alignment reference GTF.')
        form.addSection(label='Expression options')
        form.addParam('firstLabel', StringParam, default='tumor', condition=self.CUFFDIFF_CONDITION,
                      label='First condition label:')
        form.addParam('secondLabel', StringParam, default='normal', condition=self.CUFFDIFF_CONDITION,
                      label='Second condition label:')
        form.addParam('libraryType', EnumParam, default=0, choices=self.LIBRARY_TYPES,
                      label='Library type:')
        form.addParallelSection(threads=4, mpi=1)

    def _insertAllSteps(self):
        self._insertFunctionStep(self.prepareInputsStep)
        self._insertFunctionStep(self.expressionStep)
        self._insertFunctionStep(self.createOutputStep)

    def _getAlignments(self):
        alignments = [self.inputAlignment.get()]
        if self.mode.get() == self.CUFFDIFF:
            alignments.append(self.inputComparison.get())
        return alignments

    def _getAnnotation(self):
        override = self.annotationFile.get()
        alignment = self.inputAlignment.get()
        path = override or (alignment.getReferenceGtf() if alignment is not None else None)
        return os.path.abspath(path) if path else None

    def _getLabels(self):
        return [(self.firstLabel.get() or '').strip(), (self.secondLabel.get() or '').strip()]

    def _getProgram(self):
        return 'cuffdiff' if self.mode.get() == self.CUFFDIFF else 'cufflinks'

    def _getOutputDir(self):
        return self._getExtraPath(self._getProgram())

    def _getCommandFile(self):
        return self._getExtraPath('cufflinks_commands.txt')

    def _getAlignmentPath(self, index):
        return self._getExtraPath('inputs', 'sample{}.bam'.format(index + 1))

    def _getAnnotationPath(self):
        return self._getExtraPath('inputs', 'annotation.gtf')

    def prepareInputsStep(self):
        errors = self._validate()
        if errors:
            raise RuntimeError('Invalid expression inputs: ' + '; '.join(errors))
        os.makedirs(self._getExtraPath(), exist_ok=True)
        with open(self._getCommandFile(), 'w') as commandFile:
            commandFile.write('')
        firstContigs = None
        for index, alignment in enumerate(self._getAlignments()):
            if not alignment.getReferenceScientificName() or not alignment.getReferenceAssembly():
                self.warning('Sample {} lacks species or assembly metadata; reference compatibility '
                             'cannot be established from metadata alone.'.format(index + 1))
            bam = self._getAlignmentPath(index)
            self.stageFile(alignment.getFileName(), bam)
            self.runTool('samtools', ['quickcheck', '-v', bam])
            header = bam + '.header.sam'
            self.runTool('samtools', ['view', '-H', '-o', header, bam])
            contigs, _, order = self.readSamHeader(header)
            if order != 'coordinate':
                raise RuntimeError('Sample {} BAM must declare coordinate sorting.'.format(index + 1))
            if firstContigs is None:
                firstContigs = contigs
            elif list(firstContigs.items()) != list(contigs.items()):
                raise RuntimeError('Cuffdiff BAMs must use the same sequence names, lengths and order.')
        annotation = self._getAnnotationPath()
        self.stageFile(self._getAnnotation(), annotation)
        self._checkAnnotation(annotation, firstContigs)

    def _checkAnnotation(self, path, contigs):
        extraContigs = self.checkGtfAnnotation(path, contigs)
        if extraContigs:
            self.warning('GTF contains {} sequence(s) absent from the BAM dictionary.'.format(len(extraContigs)))

    def expressionStep(self):
        program = self._getProgram()
        os.makedirs(self._getExtraPath(), exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=program + '_', dir=self._getExtraPath()) as runDir:
            arguments = ['-o', runDir, '--num-threads', self.numberOfThreads.get(),
                         '--library-type', self.LIBRARY_TYPES[self.libraryType.get()], '--no-update-check']
            if self.mode.get() == self.CUFFDIFF:
                arguments.extend(['-L', ','.join(self._getLabels()), self._getAnnotationPath(),
                                  self._getAlignmentPath(0), self._getAlignmentPath(1)])
            else:
                arguments.extend(['-g', self._getAnnotationPath(), self._getAlignmentPath(0)])
            self.runTool(program, arguments)
            self._checkOutputs(runDir)
            target = self._getOutputDir()
            if os.path.isdir(target):
                shutil.rmtree(target)
            os.replace(runDir, target)

    @staticmethod
    def _checkTable(path, required):
        GATKPreparationMixin.checkNonempty(path, 'Expression table')
        with open(path) as handle:
            columns = handle.readline().rstrip('\r\n').split('\t')
        if len(columns) != len(set(columns)) or not set(required).issubset(columns):
            raise RuntimeError('Unexpected expression table header: {}'.format(path))
        return columns

    def _hasExpressionColumns(self, columns):
        if self.mode.get() == self.CUFFLINKS:
            return 'FPKM' in columns
        return {column for column in columns if column.endswith('_FPKM')} == {
            label + '_FPKM' for label in self._getLabels()}

    def _checkDiffLabels(self, path, filename):
        with open(path, newline='') as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                if [row.get('sample_1'), row.get('sample_2')] != self._getLabels():
                    raise RuntimeError('Condition labels in {} do not match the input order.'.format(filename))

    def _checkOutputs(self, directory):
        for filename in ('isoforms.fpkm_tracking', 'genes.fpkm_tracking'):
            columns = self._checkTable(os.path.join(directory, filename), ['tracking_id', 'gene_id', 'locus'])
            if not self._hasExpressionColumns(columns):
                raise RuntimeError('Missing expression columns in {}.'.format(filename))
        if self.mode.get() == self.CUFFDIFF:
            required = ['test_id', 'sample_1', 'sample_2', 'status', 'p_value', 'q_value', 'significant']
            for filename in ('isoform_exp.diff', 'gene_exp.diff'):
                path = os.path.join(directory, filename)
                self._checkTable(path, required)
                self._checkDiffLabels(path, filename)
        elif not os.path.isfile(os.path.join(directory, 'transcripts.gtf')):
            raise RuntimeError('Cufflinks did not produce transcripts.gtf.')

    def createOutputStep(self):
        directory = self._getOutputDir()
        self._checkOutputs(directory)
        first = self.inputAlignment.get()
        output = RNASeqExpression(filename=os.path.join(directory, 'isoforms.fpkm_tracking'))
        output.setGenesFile(os.path.join(directory, 'genes.fpkm_tracking'))
        output.setProgram(self._getProgram())
        output.setSampleName(first.getSampleName())
        output.setReferenceGtf(self._getAnnotationPath())
        output.setReferenceFasta(first.getReferenceFasta())
        output.setScientificName(first.getReferenceScientificName())
        output.setAssembly(first.getReferenceAssembly())
        output.setCommand(self.readCommandHistory())
        if self.mode.get() == self.CUFFDIFF:
            output.setComparisonSample(self.inputComparison.get().getSampleName())
            firstLabel, secondLabel = self._getLabels()
            output.setSampleLabel(firstLabel)
            output.setComparisonLabel(secondLabel)
            output.setIsoformDiffFile(os.path.join(directory, 'isoform_exp.diff'))
            output.setGeneDiffFile(os.path.join(directory, 'gene_exp.diff'))
        else:
            output.setSampleLabel(first.getSampleName())
            output.setTranscriptsFile(os.path.join(directory, 'transcripts.gtf'))
        self._defineOutputs(outputExpression=output)
        self._defineSourceRelation(self.inputAlignment, output)
        if self.mode.get() == self.CUFFDIFF:
            self._defineSourceRelation(self.inputComparison, output)

    def _validate(self):
        errors = []
        if self.mode.get() not in (self.CUFFLINKS, self.CUFFDIFF):
            errors.append('Select a valid expression mode.')
        alignments = self._getAlignments()
        errors.extend(self._validateAlignments(alignments))
        errors.extend(self._validateAnnotation())
        if self.mode.get() == self.CUFFDIFF:
            errors.extend(self._validateCuffdiff(alignments))
        if self.numberOfThreads.get() < 1:
            errors.append('At least one thread is required.')
        if self.libraryType.get() not in range(len(self.LIBRARY_TYPES)):
            errors.append('Select a valid library type.')
        return errors

    def _validateAlignments(self, alignments):
        errors = []
        for index, alignment in enumerate(alignments, start=1):
            if alignment is None:
                errors.append('Sample {} AlignmentFile is required.'.format(index))
                continue
            if alignment.getFormat() != 'BAM':
                errors.append('Sample {} alignment must be BAM.'.format(index))
            try:
                self.checkNonempty(alignment.getFileName(), 'Sample {} BAM'.format(index))
                if alignment.getReferenceFasta():
                    self.checkNonempty(alignment.getReferenceFasta(), 'Sample {} reference'.format(index))
            except RuntimeError as error:
                errors.append(str(error))
        return errors

    def _validateAnnotation(self):
        errors = []
        try:
            annotation = self._getAnnotation()
            self.checkNonempty(annotation, 'Annotation GTF')
            with open(annotation, 'rb') as handle:
                if annotation.lower().endswith('.gz') or handle.read(2) == b'\x1f\x8b':
                    errors.append('Annotation GTF must be uncompressed.')
        except (RuntimeError, OSError) as error:
            errors.append(str(error))
        return errors

    def _validateCuffdiff(self, alignments):
        errors = []
        labels = self._getLabels()
        if any(not re.fullmatch(r'[A-Za-z0-9_.-]+', label) for label in labels) or labels[0] == labels[1]:
            errors.append('Cuffdiff labels must be distinct, non-empty identifiers.')
        if ',' in self._getExtraPath('inputs'):
            errors.append('Cuffdiff working paths cannot contain commas (reserved for replicate lists).')
        if all(alignment is not None for alignment in alignments):
            errors.extend(self._validateComparisonReferences(alignments))
        return errors

    @staticmethod
    def _validateComparisonReferences(alignments):
        errors = []
        paths = [alignment.getFileName() for alignment in alignments]
        if all(path and os.path.isfile(path) for path in paths) and os.path.samefile(*paths):
            errors.append('Cuffdiff requires different BAM files, including aliases.')
        refs = [alignment.getReferenceFasta() for alignment in alignments]
        if all(path and os.path.isfile(path) for path in refs) and not os.path.samefile(*refs):
            try:
                if ProtCufflinks._fastaDigests(refs[0]) != ProtCufflinks._fastaDigests(refs[1]):
                    errors.append('Cuffdiff reference FASTA sequences differ.')
            except (OSError, ValueError) as error:
                errors.append('Cannot compare reference FASTA sequences: {}.'.format(error))
        for getter in ('getReferenceScientificName', 'getReferenceAssembly'):
            values = [getattr(alignment, getter)() for alignment in alignments]
            if all(values) and values[0] != values[1]:
                errors.append('Cuffdiff reference metadata disagree: {}.'.format(getter))
        return errors

    @staticmethod
    def _fastaHeaderName(line, path):
        fields = line[1:].split()
        if not fields:
            raise ValueError('Empty FASTA identifier in {}'.format(path))
        return fields[0]

    @classmethod
    def _fastaDigests(cls, path):
        """Compare named FASTA sequences, independent of wrapping and case."""
        sequences, name, digest = [], None, None
        with open(path, 'rb') as handle:
            for line in handle:
                if line.startswith(b'>'):
                    if name is not None:
                        sequences.append((name, digest.hexdigest()))
                    name, digest = cls._fastaHeaderName(line, path), hashlib.sha256()
                elif line.strip():
                    if digest is None:
                        raise ValueError('Sequence before FASTA header in {}'.format(path))
                    digest.update(b''.join(line.split()).upper())
        if name is not None:
            sequences.append((name, digest.hexdigest()))
        if not sequences or len({name for name, _ in sequences}) != len(sequences):
            raise ValueError('Missing or duplicate FASTA identifiers in {}'.format(path))
        return sequences

    @staticmethod
    def _countFpkm(path):
        """Return (features, features with a valid FPKM > 0) of a Cufflinks tracking table."""
        count = positive = 0
        with open(path, newline='') as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                count += 1
                try:
                    value = float(row.get('FPKM', ''))
                except (TypeError, ValueError):
                    continue
                if row.get('FPKM_status') == 'OK' and math.isfinite(value) and value > 0:
                    positive += 1
        return count, positive

    def _countAssembledTranscripts(self, path):
        identifiers = set()
        for _, fields, _ in self.iterGtfRecords(path):
            match = (re.search(r'(?:^|;)\s*transcript_id\s+"([^"\n]+)"', fields[8])
                     if fields[2] == 'transcript' else None)
            if match:
                identifiers.add(match.group(1))
        return len(identifiers)

    @staticmethod
    def _validQValue(row):
        try:
            qvalue = float(row.get('q_value', ''))
        except (TypeError, ValueError):
            return False
        return math.isfinite(qvalue) and 0 <= qvalue <= 1

    @staticmethod
    def _changeDirection(row):
        """Return 'first', 'second' or None for a significant Cuffdiff row."""
        try:
            change = float(row.get('log2(fold_change)', ''))
        except (TypeError, ValueError):
            return None
        if math.isnan(change) or change == 0:
            return None
        return 'first' if change < 0 else 'second'

    @classmethod
    def _diffRowCategories(cls, row):
        """Cuffdiff categories a row counts towards, besides the total."""
        if row.get('status') != 'OK':
            return ['untested']
        flag = row.get('significant', '').lower()
        if not cls._validQValue(row) or flag not in ('yes', 'no'):
            return ['tested', 'unknown']
        if flag == 'no':
            return ['tested', 'nonsignificant']
        direction = cls._changeDirection(row)
        return ['tested', 'significant'] + ([direction] if direction else [])

    @classmethod
    def _countDiff(cls, path):
        counts = dict.fromkeys(('total', 'tested', 'significant', 'first', 'second',
                                'nonsignificant', 'untested', 'unknown'), 0)
        with open(path, newline='') as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                counts['total'] += 1
                for category in cls._diffRowCategories(row):
                    counts[category] += 1
        return counts

    def _cufflinksSummary(self, obj):
        summary = []
        for label, path in [('Genes', obj.getGenesFile()), ('Transcripts', obj.getFileName())]:
            summary.append('{}: {} quantified; {} with valid FPKM > 0'.format(label, *self._countFpkm(path)))
        summary.append('Assembled transcripts: {}'.format(self._countAssembledTranscripts(obj.getTranscriptsFile())))
        return summary

    def _cuffdiffSummary(self, obj):
        summary = ['First condition: {} ({})'.format(obj.getSampleLabel(), obj.getSampleName()),
                   'Second condition: {} ({})'.format(obj.getComparisonLabel(), obj.getComparisonSample()),
                   'Native log2 fold change: second condition / first condition.',
                   'Cuffdiff uses one BAM per condition without biological replicates.']
        for label, path in [('Genes', obj.getGeneDiffFile()), ('Transcripts', obj.getIsoformDiffFile())]:
            summary.append('{}: {total} total; {tested} tested; {significant} significant '
                           '({first} higher in first, {second} higher in second); '
                           '{nonsignificant} not significant; {untested} untested or failed; '
                           '{unknown} tested with unknown significance.'.format(label, **self._countDiff(path)))
        return summary

    def _summary(self):
        summary = ['Expression analysis: {}'.format(self._getProgram())]
        if not hasattr(self, 'outputExpression'):
            return summary
        obj = self.outputExpression
        summary.extend(['Sample: {}'.format(obj.getSampleName() or 'unknown'),
                        'Species: {}'.format(obj.getScientificName() or 'unknown'),
                        'Assembly: {}'.format(obj.getAssembly() or 'unknown'),
                        'Library type: {}'.format(self.LIBRARY_TYPES[self.libraryType.get()])])
        try:
            if self.mode.get() == self.CUFFLINKS:
                summary.extend(self._cufflinksSummary(obj))
            else:
                summary.extend(self._cuffdiffSummary(obj))
        except (OSError, ValueError, RuntimeError) as error:
            summary.append('Result statistics unavailable: {}'.format(error))
        return summary

    def _methods(self):
        if not hasattr(self, 'outputExpression'):
            return []
        return ['Transcript and gene expression were analysed with {} using the supplied GTF '
                'and {} coordinate-sorted BAM alignment(s). Native FPKM tables were retained.'
                .format(self._getProgram(), len(self._getAlignments()))]

    @staticmethod
    def iterGtfRecords(path):
        """Yield line number, fields and end coordinate for valid GTF records."""
        with open(path) as handle:
            for number, line in enumerate(handle, 1):
                if not line.strip() or line.startswith('#'):
                    continue
                fields = line.rstrip('\r\n').split('\t')
                if len(fields) != 9:
                    raise RuntimeError('GTF line {} must contain nine tab-separated columns.'.format(number))
                try:
                    start, end = int(fields[3]), int(fields[4])
                    if start < 1 or end < start:
                        raise ValueError
                except ValueError as error:
                    raise RuntimeError('Invalid GTF coordinates at line {}.'.format(number)) from error
                yield number, fields, end


    @classmethod
    def checkGtfAnnotation(cls, path, contigs, featureTypes=('exon', 'CDS', 'UTR', 'five_prime_utr', 'three_prime_utr'),
                           attribute='transcript_id'):
        """Validate GTF coordinates and feature identifiers against a BAM dictionary.

        Return annotation-only contigs for the caller to report. Cufflinks
        requires transcript-bearing features with transcript_id attributes.
        """
        sharedFeatures = 0
        sharedExons = 0
        extraContigs = set()
        pattern = re.compile(r'(?:^|;)\s*' + re.escape(attribute) + r'\s+"[^"\n]+"')
        for number, fields, end in cls.iterGtfRecords(path):
            name = fields[0]
            if name not in contigs:
                extraContigs.add(name)
                continue
            if end > contigs[name]:
                raise RuntimeError('GTF line {} exceeds BAM sequence {} length.'.format(number, name))
            if fields[2] not in featureTypes:
                continue
            if not pattern.search(fields[8]):
                raise RuntimeError('GTF transcript feature lacks {} at line {}.'.format(attribute, number))
            if not re.search(r'(?:^|;)\s*gene_id\s+"[^"\n]+"', fields[8]):
                raise RuntimeError('GTF transcript feature lacks gene_id at line {}.'.format(number))
            sharedFeatures += 1
            sharedExons += fields[2] == 'exon'
        if not sharedFeatures:
            raise RuntimeError('GTF has no transcript features on the BAM reference sequences.')
        if not sharedExons:
            raise RuntimeError('GTF has no usable exon features on the BAM reference sequences.')
        return extraContigs
