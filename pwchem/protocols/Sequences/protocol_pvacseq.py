# **************************************************************************
# *
# * Authors:    Laura Pérez Liens (laura.perez@cnb.csic.es)
# *
# * Unidad de Bioinformatica of Centro Nacional de Biotecnologia, CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307 USA
# *
# * All comments concerning this program package may be sent to the
# * e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

import csv
import gzip
import json
import math
import os
import re

from pyworkflow.protocol.params import (
    BooleanParam, EnumParam, FloatParam, IntParam, LEVEL_ADVANCED, PathParam,
    PointerParam, StringParam
)
from pwem.protocols import EMProtocol

from pwchem.constants import PVACTOOLS_DIC
from pwchem.objects import MutationReport
from pwchem.utils.utilsRNA import GATKPreparationMixin, findSetItem
from .protocol_vep_to_aminoacids import ProtVEPToAminoacids


class ProtPVACSeq(GATKPreparationMixin, EMProtocol):
    """
    Generate tumor-specific peptides of every protein-altering mutation with pVACseq.

    The VEP mutations protocol only handles missense changes. This protocol
    uses pVACseq (pVACtools) to build mutant peptides from a somatic VCF for:

    - missense variants,
    - in-frame insertions and deletions,
    - frameshifts (the novel sequence runs up to the first stop codon),
    - stop-lost variants (the protein is extended).

    Optionally, the junction peptides of an Arriba FusionReport are added,
    so that a single table gathers every candidate of the sample.


    ---------------------------------------------------------------------
    Workflow
    ---------------------------------------------------------------------

    1. VEP annotates the VCF with the options pVACseq needs::

           --vcf --symbol --terms SO --tsl --biotype --hgvs --fasta
           --transcript_version --plugin Frameshift --plugin Wildtype

       Annotation comes from the GTF of the selected genome (default; no
       cache download, the GTF is sorted, bgzipped and indexed locally) or
       from an installed VEP cache. The Frameshift and Wildtype plugins are
       installed by ``pvacseq install_vep_plugin``.
    2. ``pvacseq generate_protein_fasta`` builds the mutant (MT) and
       wild-type (WT) peptides with (peptideLength - 1) / 2 residues on each
       side of the mutation: 25 aa for missense changes with the default.
       In-frame insertions are longer by the inserted residues; frameshifts
       contain the upstream flank plus the new sequence up to the stop codon
       (capped by downstreamLength).
    3. Peptides are linked to their genomic variant through the VEP
       annotation, joined with Cufflinks expression and written as tables.

    Only variants whose genotype in the tumor sample carries the alternative
    allele are used. Transcripts with incomplete CDS are excluded by default.


    ---------------------------------------------------------------------
    Tumor specificity
    ---------------------------------------------------------------------

    pVACseq does not remove germline variants. Use a VCF that is already
    somatic: Mutect2 tumor-normal, or bcftools isec against a normal sample
    or a known-variant VCF ("Exclusive to first VCF").


    ---------------------------------------------------------------------
    Output
    ---------------------------------------------------------------------

    outputMutations : MutationReport
        - candidates.csv: one row per unique mutant peptide. The first three
          columns are ``seq,symbol,FPKM`` as in the reference pipeline,
          followed by variant type, transcript, protein change, genomic
          variant, wild-type peptide and source (pVACseq or Arriba).
        - mutations.tsv: every peptide and transcript effect (not deduplicated).
        - peptides.fasta: unique mutant peptides.
        - annotated.vcf (VEP) and pvacseq_peptides.fasta (raw pVACseq output)
          remain in the protocol directory.

    Without expression input, FPKM is empty. Requires the pVACtools
    environment and VEP in the RNA-seq environment.
    """

    _label = 'pVACseq mutant peptides'

    ANNOTATION_GTF = 0
    ANNOTATION_CACHE = 1
    ANNOTATION_SOURCES = ['GTF of the reference genome', 'Installed VEP cache']

    CANDIDATE_COLUMNS = ['seq', 'symbol', 'FPKM', 'variant_type', 'transcript', 'protein_change',
                         'variant', 'wt_seq', 'source']
    MUTATION_COLUMNS = ['effect_id'] + CANDIDATE_COLUMNS
    HEADER = re.compile(r'^(?P<kind>MT|WT)\.(?P<index>\d+)\.(?P<gene>.+)\.'
                        r'(?P<transcript>[A-Za-z_]+\d+(?:\.\d+)?)\.'
                        r'(?P<type>missense|inframe_ins|inframe_del|FS|stop_lost|[A-Za-z_]+)\.'
                        r'(?P<change>.+)$')

    # -------------------------------------------------------
    # Parameters
    # -------------------------------------------------------

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('inputVCF', PointerParam, pointerClass='VCFFile', label='Somatic variants:',
                      help='Somatic VCF, e.g. Mutect2 tumor-normal or the bcftools isec result.')
        form.addParam('sampleName', StringParam, default='', label='Tumor sample:',
                      help='Sample of the VCF whose genotypes are used. Empty uses the tumor '
                           'sample stored in the VCF object, or the only sample of the VCF.')
        form.addParam('inputGenomes', PointerParam, pointerClass='SetOfGenomes',
                      label='Reference genomes:',
                      help='Genome used for the alignment: its FASTA (and GTF) annotate the variants.')
        form.addParam('genomeIndex', StringParam, label='Genome:',
                      help='Genome of the set. Click the wand to choose it; it can be left empty '
                           'when the set contains a single genome.')
        form.addParam('inputFusions', PointerParam, pointerClass='FusionReport', allowsNull=True,
                      label='Arriba fusions (optional):',
                      help='Add the fusion junction peptides of the Arriba protocol to the candidates.')
        form.addParam('inputExpression', PointerParam, pointerClass='RNASeqExpression', allowsNull=True,
                      label='Cufflinks/Cuffdiff expression (optional):',
                      help='Adds the FPKM of each gene symbol, as in the reference pipeline.')
        form.addParam('expressionColumn', StringParam, default='', condition='inputExpression',
                      label='FPKM column:',
                      help='Empty selects FPKM for Cufflinks or the first condition for Cuffdiff.')

        form.addSection(label='Annotation')
        form.addParam('annotationSource', EnumParam, choices=self.ANNOTATION_SOURCES,
                      default=self.ANNOTATION_GTF, label='VEP annotation source:',
                      help='GTF uses the annotation of the selected genome and needs no download. '
                           'A cache must match the VEP release (116) and the assembly.')
        cacheCondition = 'annotationSource == %d' % self.ANNOTATION_CACHE
        form.addParam('cacheDirectory', PathParam, condition=cacheCondition,
                      label='VEP cache root:')
        form.addParam('species', StringParam, default='mus_musculus',
                      condition=cacheCondition, label='Ensembl species:')
        form.addParam('cacheVersion', IntParam, default=116,
                      condition=cacheCondition, label='Cache release:')

        form.addSection(label='Peptides')
        form.addParam('peptideLength', IntParam, default=25, label='Peptide length (aa):',
                      help='Odd length: (length - 1) / 2 residues on each side of the mutation.')
        form.addParam('passOnly', BooleanParam, default=False, label='Only PASS variants:',
                      help='Use only records with FILTER = PASS (e.g. after FilterMutectCalls).')
        form.addParam('biotypes', StringParam, default='protein_coding', label='Transcript biotypes:',
                      help='Comma-separated VEP biotypes of the transcripts used.')
        form.addParam('allowIncomplete', BooleanParam, default=False,
                      label='Allow incomplete transcripts:',
                      help='Include transcripts with incomplete CDS (cds_start_NF/cds_end_NF).')
        form.addParam('downstreamLength', StringParam, default='1000', expertLevel=LEVEL_ADVANCED,
                      label='Maximum frameshift length:',
                      help='Cap of the novel sequence after a frameshift, or "full".')
        form.addParam('minimumFPKM', FloatParam, default=0, condition='inputExpression',
                      label='Minimum FPKM:', help='Discard candidates below this expression.')
        form.addParallelSection(threads=4, mpi=1)

    # -------------------------------------------------------
    # Steps
    # -------------------------------------------------------

    def _insertAllSteps(self):
        self._insertFunctionStep(self.prepareStep)
        self._insertFunctionStep(self.vepStep)
        self._insertFunctionStep(self.pvacseqStep)
        self._insertFunctionStep(self.reportStep)
        self._insertFunctionStep(self.createOutputStep)

    def prepareStep(self):
        errors = self._validate()
        if errors:
            raise RuntimeError('Invalid pVACseq inputs: ' + '; '.join(errors))
        os.makedirs(self._getExtraPath(), exist_ok=True)
        with open(self._getCommandFile(), 'w') as commandFile:
            commandFile.write('')
        settings = {'sample': self.resolveSample(self.inputVCF.get(), self.sampleName.get())}
        genome = self._getGenome()
        reference = self.getPreparedReference()
        self.stageFile(genome.getFastaFile(), reference)
        self.reuseIndex(genome.getFastaFile() + '.fai', reference + '.fai', genome.getFastaFile(),
                        self.validFastaIndex)
        self.ensureFastaIndex(reference)
        if self.annotationSource.get() == self.ANNOTATION_GTF:
            self._prepareGtf(genome.getGtfFile())
        pluginDir = self._getPluginDir()
        os.makedirs(pluginDir, exist_ok=True)
        self.runTool('pvacseq', ['install_vep_plugin', pluginDir])
        for plugin in ('Frameshift.pm', 'Wildtype.pm'):
            self.checkNonempty(os.path.join(pluginDir, plugin), 'VEP plugin')
        self._writeSettings(settings)

    def _prepareGtf(self, gtf):
        """Sort, bgzip and tabix-index the GTF as required by VEP --gtf."""
        target = self._getGtfPath()
        os.makedirs(os.path.dirname(target), exist_ok=True)
        for path in (target, target + '.tbi'):
            self.removeIndex(path)
        script = ("zcat -f {gtf} | grep -v '^#' | LC_ALL=C sort -t \"$(printf '\\t')\" -k1,1 -k4,4n -k5,5n "
                  "| bgzip -c > {out} && tabix -p gff {out}").format(gtf=self.quote(gtf), out=self.quote(target))
        self.runTool('bash', ['-o', 'pipefail', '-c', script])
        self.checkNonempty(target + '.tbi', 'GTF tabix index')

    def vepStep(self):
        annotated = self._getAnnotatedVcf()
        self.removeIndex(annotated)
        args = ['--input_file', self.inputVCF.get().getFileName(), '--output_file', annotated,
                '--format', 'vcf', '--vcf', '--symbol', '--terms', 'SO', '--tsl', '--biotype', '--hgvs',
                '--fasta', self.getPreparedReference(), '--transcript_version',
                '--plugin', 'Frameshift', '--plugin', 'Wildtype', '--dir_plugins', self._getPluginDir(),
                '--fork', self.numberOfThreads.get(), '--no_stats', '--force_overwrite']
        if self.annotationSource.get() == self.ANNOTATION_GTF:
            args.extend(['--gtf', self._getGtfPath()])
        else:
            args.extend(['--cache', '--offline', '--dir_cache', os.path.abspath(self.cacheDirectory.get()),
                         '--cache_version', self.cacheVersion.get(), '--species', self.species.get(),
                         '--assembly', self._getGenome().getAssembly()])
        self.runTool('vep', args)
        self.checkNonempty(annotated, 'VEP annotated VCF')
        self.readCsqFormat(annotated)

    def pvacseqStep(self):
        output = self._getRawPeptides()
        self.removeIndex(output)
        args = ['generate_protein_fasta', self._getAnnotatedVcf(), self.getFlank(self.peptideLength.get()),
                output, '-d', (self.downstreamLength.get() or '1000').strip(),
                '--biotypes', (self.biotypes.get() or 'protein_coding').replace(' ', '')]
        sample = self._readSettings()['sample']
        if sample:
            args.extend(['-s', sample])
        if self.passOnly.get():
            args.append('--pass-only')
        if self.allowIncomplete.get():
            args.append('--allow-incomplete-transcripts')
        self.runTool('pvacseq', args)
        if not os.path.isfile(output):
            # pVACseq writes nothing when no variant produces a peptide.
            open(output, 'w').close()

    def reportStep(self):
        expression, column = {}, ''
        if self.inputExpression.get() is not None:
            column = self._getExpressionColumn()
            expression = ProtVEPToAminoacids.readSymbolExpression(
                self.inputExpression.get().getFileName(), column)
        variants = self.readVariantIndex(self._getAnnotatedVcf())
        rows = self.readPvacseqPeptides(self._getRawPeptides(), variants)
        fusions = self.inputFusions.get()
        if fusions is not None:
            rows.extend(self.readFusionPeptides(fusions.getPeptidesFile()))
        counts = self.writeReport(rows, self._getOutputDir(), expression,
                                  self.minimumFPKM.get() if expression else 0)
        settings = self._readSettings()
        settings.update({'counts': counts, 'expressionColumn': column})
        self._writeSettings(settings)

    def createOutputStep(self):
        vcf, genome = self.inputVCF.get(), self._getGenome()
        settings = self._readSettings()
        output = MutationReport(
            filename=self._getOutputPath('candidates.csv'),
            mutationsFile=self._getOutputPath('mutations.tsv'),
            peptidesFile=self._getOutputPath('peptides.fasta'),
            scientificName=vcf.getScientificName() or genome.getScientificName(),
            assembly=vcf.getAssembly() or genome.getAssembly(),
            peptideLength=self.peptideLength.get(), flankSize=self.getFlank(self.peptideLength.get()),
            expressionColumn=settings.get('expressionColumn') or None,
            minimumFPKM=self.minimumFPKM.get() if self.inputExpression.get() is not None else 0)
        self._defineOutputs(outputMutations=output)
        for pointer in (self.inputVCF, self.inputGenomes, self.inputFusions, self.inputExpression):
            if pointer.get() is not None:
                self._defineSourceRelation(pointer, output)

    # -------------------------------------------------------
    # Helpers (static to be testable without running tools)
    # -------------------------------------------------------

    @staticmethod
    def getFlank(length):
        return (length - 1) // 2

    @staticmethod
    def readVcfSamples(path):
        opener = gzip.open if path.endswith('.gz') else open
        with opener(path, 'rt') as handle:
            for line in handle:
                if line.startswith('#CHROM'):
                    return line.rstrip('\r\n').split('\t')[9:]
        raise RuntimeError('VCF has no #CHROM header: {}'.format(path))

    @classmethod
    def resolveSample(cls, vcf, requested=''):
        samples = cls.readVcfSamples(vcf.getFileName())
        requested = (requested or '').strip() or (vcf.getTumorSample() or '')
        if requested:
            if requested not in samples:
                raise RuntimeError('Sample {} is not in the VCF ({}).'.format(requested, ', '.join(samples)))
            return requested
        if len(samples) == 1:
            return samples[0]
        if not samples:
            raise RuntimeError('pVACseq needs a VCF with genotype columns.')
        raise RuntimeError('The VCF has several samples ({}); set the tumor sample.'.format(', '.join(samples)))

    @staticmethod
    def readCsqFormat(path):
        """Return the CSQ field names, checking that pVACseq requirements are present."""
        opener = gzip.open if path.endswith('.gz') else open
        with opener(path, 'rt') as handle:
            for line in handle:
                if line.startswith('##INFO=<ID=CSQ'):
                    fields = line.split('Format: ', 1)[1].split('"', 1)[0].split('|')
                    missing = {'Feature', 'Protein_position', 'FrameshiftSequence', 'WildtypeProtein'} - set(fields)
                    if missing:
                        raise RuntimeError('VEP annotation lacks {}.'.format(', '.join(sorted(missing))))
                    return fields
                if line.startswith('#CHROM'):
                    break
        raise RuntimeError('No VEP CSQ annotation in {}'.format(path))

    @classmethod
    def readVariantIndex(cls, path):
        """Map (transcript, first protein position) to genomic variants."""
        fields = cls.readCsqFormat(path)
        index = {}
        opener = gzip.open if path.endswith('.gz') else open
        with opener(path, 'rt') as handle:
            for line in handle:
                if line.startswith('#'):
                    continue
                columns = line.rstrip('\r\n').split('\t')
                variant = '{}:{}:{}>{}'.format(columns[0], columns[1], columns[3], columns[4])
                for key in cls._csqProteinKeys(columns[7], fields):
                    if variant not in index.setdefault(key, []):
                        index[key].append(variant)
        return index

    @staticmethod
    def _csqProteinKeys(infoField, fields):
        """(transcript, first protein position) of every CSQ entry of a VCF INFO field."""
        info = {key: value for key, _, value in (item.partition('=') for item in infoField.split(';'))}
        keys = []
        for entry in info.get('CSQ', '').split(','):
            values = dict(zip(fields, entry.split('|')))
            position = values.get('Protein_position', '').split('-')[0]
            if values.get('Feature') and position:
                keys.append((values['Feature'], position))
        return keys

    @staticmethod
    def readFasta(path):
        records, name = [], None
        with open(path) as handle:
            for line in handle:
                line = line.strip()
                if line.startswith('>'):
                    name = line[1:]
                    records.append([name, ''])
                elif line and name is not None:
                    records[-1][1] += line
        return records

    @classmethod
    def readPvacseqPeptides(cls, path, variants=None):
        """Pair pVACseq MT/WT peptides and describe each mutant peptide."""
        variants = variants or {}
        wildtypes, rows = {}, []
        for name, sequence in cls.readFasta(path):
            match = cls.HEADER.match(name)
            if match is None:
                raise RuntimeError('Unexpected pVACseq FASTA header: {}'.format(name))
            if match.group('kind') == 'WT':
                wildtypes[match.group('index')] = sequence
                continue
            change = match.group('change')
            position = re.match(r'\d+', change)
            transcript = match.group('transcript')
            found = variants.get((transcript, position.group(0)), []) if position else []
            rows.append({'effect_id': 'pvacseq_{}'.format(match.group('index')),
                         'seq': sequence.rstrip('*'), 'symbol': match.group('gene'),
                         'variant_type': match.group('type'), 'transcript': transcript,
                         'protein_change': change, 'variant': ';'.join(found), 'source': 'pVACseq',
                         'index': match.group('index')})
        for row in rows:
            row['wt_seq'] = wildtypes.get(row.pop('index'), '')
        return rows

    @staticmethod
    def readFusionPeptides(path):
        rows = []
        with open(path, newline='') as handle:
            for row in csv.DictReader(handle):
                rows.append({'effect_id': row['fusion_id'], 'seq': row['seq'], 'symbol': row['symbol'],
                             'variant_type': 'fusion_{}'.format(row['reading_frame']), 'transcript': '',
                             'protein_change': row['window'],
                             'variant': '{}|{}'.format(row['breakpoint1'], row['breakpoint2']),
                             'wt_seq': '', 'source': 'Arriba'})
        return rows

    @classmethod
    def writeReport(cls, rows, directory, expression=None, minimumFPKM=0):
        """Write candidates.csv (unique peptides), mutations.tsv and peptides.fasta."""
        os.makedirs(directory, exist_ok=True)
        counts = {'effects': 0, 'peptides': 0, 'belowFPKM': 0, 'invalid': 0}
        seen = set()
        with open(os.path.join(directory, 'candidates.csv'), 'w', newline='') as candidatesHandle, \
                open(os.path.join(directory, 'mutations.tsv'), 'w', newline='') as mutationsHandle, \
                open(os.path.join(directory, 'peptides.fasta'), 'w') as fastaHandle:
            candidates = csv.writer(candidatesHandle)
            mutations = csv.writer(mutationsHandle, delimiter='\t', lineterminator='\n')
            candidates.writerow(cls.CANDIDATE_COLUMNS)
            mutations.writerow(cls.MUTATION_COLUMNS)
            for row in rows:
                if not re.fullmatch(r'[ACDEFGHIKLMNPQRSTVWY]+', row['seq']):
                    counts['invalid'] += 1
                    continue
                fpkm = expression.get(row['symbol'], 0.0) if expression else ''
                if expression and fpkm < minimumFPKM:
                    counts['belowFPKM'] += 1
                    continue
                row = dict(row, FPKM=fpkm)
                counts['effects'] += 1
                mutations.writerow([row[column] for column in cls.MUTATION_COLUMNS])
                if row['seq'] in seen:
                    continue
                seen.add(row['seq'])
                counts['peptides'] += 1
                candidates.writerow([row[column] for column in cls.CANDIDATE_COLUMNS])
                fastaHandle.write('>{}|{}|{}|{}\n{}\n'.format(
                    row['effect_id'], row['symbol'], row['variant_type'], row['protein_change'], row['seq']))
        return counts

    # -------------------------------------------------------
    # Paths and settings
    # -------------------------------------------------------

    def _getGenome(self):
        return findSetItem(self.inputGenomes.get(), self.genomeIndex.get(), 'genome')[1]

    def _getExpressionColumn(self):
        column = (self.expressionColumn.get() or '').strip()
        return column or self.inputExpression.get().getSampleFpkmColumn()

    def _getGtfPath(self):
        return self._getExtraPath('annotation', 'genes.gtf.gz')

    def _getPluginDir(self):
        return os.path.abspath(self._getExtraPath('vep_plugins'))

    def _getAnnotatedVcf(self):
        return self._getExtraPath('annotated.vcf')

    def _getRawPeptides(self):
        return self._getExtraPath('pvacseq_peptides.fasta')

    def _getOutputDir(self):
        return self._getExtraPath('mutations')

    def _getOutputPath(self, name):
        return os.path.join(self._getOutputDir(), name)

    def _getSettingsFile(self):
        return self._getExtraPath('pvacseq_settings.json')

    def _readSettings(self):
        with open(self._getSettingsFile()) as handle:
            return json.load(handle)

    def _writeSettings(self, settings):
        with open(self._getSettingsFile(), 'w') as handle:
            json.dump(settings, handle, indent=2, sort_keys=True)

    def _getCommandFile(self):
        return self._getExtraPath('pvacseq_commands.txt')

    # -------------------------------------------------------
    # Validation, summary and methods
    # -------------------------------------------------------

    def _validate(self):
        errors = []
        vcf = self.inputVCF.get()
        if vcf is None or not vcf.getFileName() or not os.path.isfile(vcf.getFileName()):
            errors.append('An existing input VCF is required.')
        try:
            genome = self._getGenome()
        except (RuntimeError, AttributeError, TypeError) as error:
            errors.append(str(error) or 'Select a reference genome.')
            genome = None
        if genome is not None:
            errors.extend(self._validateGenome(genome, vcf))
        errors.extend(self._validateParameters())
        errors.extend(self._validateOptionalInputs())
        return errors

    def _validateGenome(self, genome, vcf):
        errors = []
        if not genome.getFastaFile() or not os.path.isfile(genome.getFastaFile()):
            errors.append('The selected genome has no FASTA file.')
        if self.annotationSource.get() == self.ANNOTATION_GTF and not (
                genome.hasGtfFile() and os.path.isfile(genome.getGtfFile())):
            errors.append('The selected genome has no GTF; use a VEP cache instead.')
        if vcf is not None and vcf.getAssembly() and genome.getAssembly() \
                and vcf.getAssembly() != genome.getAssembly():
            errors.append('VCF and genome assemblies differ.')
        if self.annotationSource.get() == self.ANNOTATION_CACHE:
            info = os.path.join(self.cacheDirectory.get() or '', self.species.get() or '',
                                '{}_{}'.format(self.cacheVersion.get(), genome.getAssembly()), 'info.txt')
            if not os.path.isfile(info):
                errors.append('VEP cache info.txt not found: {}'.format(info))
        return errors

    def _validateParameters(self):
        errors = []
        length = self.peptideLength.get()
        if length is None or length < 9 or length % 2 == 0:
            errors.append('Peptide length must be an odd number of at least 9.')
        downstream = (self.downstreamLength.get() or '').strip()
        if downstream != 'full' and not downstream.isdigit():
            errors.append('Maximum frameshift length must be a positive integer or "full".')
        if not re.fullmatch(r'\w+(,\w+)*', (self.biotypes.get() or '').replace(' ', ''), re.ASCII):
            errors.append('Biotypes must be a comma-separated list.')
        if self.numberOfThreads.get() < 1:
            errors.append('At least one thread is required.')
        return errors

    def _validateOptionalInputs(self):
        errors = []
        fusions = self.inputFusions.get()
        if fusions is not None and not (fusions.getPeptidesFile() and os.path.isfile(fusions.getPeptidesFile())):
            errors.append('The Arriba fusion peptides file is missing.')
        if self.inputExpression.get() is not None:
            minimum = self.minimumFPKM.get()
            if minimum is None or not math.isfinite(minimum) or minimum < 0:
                errors.append('Minimum FPKM must be finite and nonnegative.')
        return errors

    def _summary(self):
        summary = ['Peptide length: {} aa ({} residues on each side of the mutation); annotation: {}.'.format(
            self.peptideLength.get(), self.getFlank(self.peptideLength.get()),
            self.ANNOTATION_SOURCES[self.annotationSource.get()])]
        if getattr(self, 'outputMutations', None) is None:
            return summary
        try:
            settings = self._readSettings()
            counts = settings['counts']
            summary.extend(['Tumor sample: {}'.format(settings.get('sample') or 'single sample'),
                            'Unique mutant peptides: {}; peptide effects: {}'.format(
                                counts['peptides'], counts['effects'])])
            if counts.get('belowFPKM'):
                summary.append('Effects below the minimum FPKM: {}'.format(counts['belowFPKM']))
            if counts.get('invalid'):
                summary.append('Peptides with non-standard residues skipped: {}'.format(counts['invalid']))
            types = {}
            with open(self.outputMutations.getFileName(), newline='') as handle:
                for row in csv.DictReader(handle):
                    types[row['variant_type']] = types.get(row['variant_type'], 0) + 1
            summary.extend('  - {}: {}'.format(name, count) for name, count in sorted(types.items()))
        except (OSError, ValueError, KeyError) as error:
            summary.append('Result statistics unavailable: {}'.format(error))
        return summary

    def _methods(self):
        if getattr(self, 'outputMutations', None) is None:
            return []
        return ['Variants were annotated with Ensembl VEP (Frameshift and Wildtype plugins) and mutant '
                'peptides of {} amino acids were generated with pVACseq {} generate_protein_fasta.'
                .format(self.peptideLength.get(), PVACTOOLS_DIC['version'])]
