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
import glob
import json
import os
import re
import shlex

from pyworkflow.protocol.params import (
    BooleanParam, EnumParam, FileParam, FloatParam, IntParam, LEVEL_ADVANCED,
    PointerParam, StringParam
)
from pwem.protocols import EMProtocol

from pwchem import Plugin
from pwchem.constants import ARRIBA_DIC
from pwchem.objects import FusionReport
from pwchem.utils.utilsRNA import GATKPreparationMixin


class ProtArriba(GATKPreparationMixin, EMProtocol):
    """
    Detect gene fusions and other transcript rearrangements with Arriba.

    Mutect2 calls SNVs and small indels. Arriba complements it with events
    that are invisible to a pileup-based caller: gene fusions (translocations,
    inversions, large deletions and duplications that join two genes),
    read-through transcripts, internal tandem duplications and viral
    integration sites. It uses the chimeric alignments reported by STAR.

    Fusion junctions encode peptides absent from the normal proteome, so
    the predicted junction peptides are written in the same format as the
    SNV peptide candidates of the VEP mutations protocol.


    ---------------------------------------------------------------------
    Input
    ---------------------------------------------------------------------

    inputAlignment : AlignmentFile
        STAR alignment produced with ``STAR chimeric detection (fusions)``
        enabled in the RNA-seq alignment protocol, so that chimeric reads are
        stored as supplementary alignments (``--chimOutType WithinBAM``).
        The BAM header is checked: its STAR @PG command line must contain
        ``--chimSegmentMin`` > 0 and ``--chimOutType WithinBAM``.

        The STAR BAM can be used directly or after Picard (read groups,
        MarkDuplicates). Arriba marks duplicates itself. BAMs processed with
        GATK SplitNCigarReads are rejected, because splitting spliced reads
        destroys the alignments Arriba relies on.

        The reference FASTA and GTF are taken from the alignment metadata.
        The GTF must be the one used for the alignment (gene_name, gene_id,
        transcript_id, exon and CDS features are used).


    ---------------------------------------------------------------------
    Arriba databases
    ---------------------------------------------------------------------

    Arriba ships curated files for GRCh37/hg19, GRCh38/hg38, GRCm38/mm10
    and GRCm39/mm39, selected automatically from the reference assembly:

    blacklist (-b)
        Recurrent artifacts and transcripts found in healthy tissue. It is
        the most important filter against false positives. Automatic
        selection, a custom file or no blacklist can be chosen. Without a
        blacklist the ``blacklist`` filter is disabled (-f blacklist).
    known fusions (-k, -t)
        Recurrent cancer fusions (Mitelman, CancerGeneCensus...). They boost
        sensitivity and are reported in the ``tags`` column.
    protein domains (-p)
        Protein domains retained by each fusion
        (``retained_protein_domains`` column).

    For other assemblies the databases are skipped with a warning and Arriba
    runs with its built-in filters only.


    ---------------------------------------------------------------------
    Fusion peptides
    ---------------------------------------------------------------------

    Arriba translates the fusion transcript (``peptide_sequence``). The
    breakpoint is marked with ``|``; codons made of non-template bases are
    enclosed between two pipes; lowercase residues differ from the reference
    (codon spanning the breakpoint, frameshift, SNVs, non-coding sequence).

    For each fusion with at least ``minConfidence`` confidence, a window
    spanning the junction is extracted:

    - in-frame: (peptideLength - 1) / 2 residues upstream of the breakpoint
      and the rest downstream (12 + 13 with the default 25). Windows are
      neither padded nor shortened.
    - out-of-frame: the upstream flank plus the whole novel downstream
      sequence up to the first stop codon (variable length), since every
      residue after a frameshift is new. Can be disabled.

    Fusions with a stop codon before the junction, unknown reading frame,
    no predicted peptide, ambiguous residues (?) or too short sequence are
    listed in rejected.tsv with the reason. Non-template residues between
    pipes are kept as part of the novel downstream sequence.


    ---------------------------------------------------------------------
    Output
    ---------------------------------------------------------------------

    outputFusions : FusionReport
        - fusions.tsv: fusions passing all Arriba filters (main file).
        - fusions.discarded.tsv: discarded candidates with the filters
          that removed them.
        - fusion_peptides.csv: one row per unique junction peptide with
          ``seq,symbol`` (symbol = GENE1--GENE2) followed by fusion details.
        - fusion_peptides.fasta and rejected.tsv.
        - fusions.vcf: fusions as breakend records for IGV or other tools,
          built with Arriba's convert_fusions_to_vcf.sh.

    Arriba runs in its own conda environment (arriba-2.5.1) because it
    cannot be installed together with the RNA-seq tools.
    """

    _label = 'Arriba gene fusions'

    BLACKLIST_AUTO = 0
    BLACKLIST_CUSTOM = 1
    BLACKLIST_NONE = 2
    BLACKLIST_MODES = ['Automatic (bundled, by assembly)', 'Custom file', 'Disabled']
    STRANDEDNESS_MODES = ['auto', 'no', 'yes', 'reverse']
    CONFIDENCES = ['low', 'medium', 'high']

    # Assembly aliases of the database files bundled with Arriba.
    DATABASE_ASSEMBLIES = [
        (('grch38', 'hg38'), 'hg38_GRCh38'),
        (('grch37', 'hg19', 'hs37d5'), 'hg19_hs37d5_GRCh37'),
        (('grcm39', 'mm39'), 'mm39_GRCm39'),
        (('grcm38', 'mm10'), 'mm10_GRCm38'),
    ]

    PEPTIDE_COLUMNS = ['seq', 'symbol', 'fusion_id', 'confidence', 'reading_frame', 'type',
                       'breakpoint1', 'breakpoint2', 'split_reads1', 'split_reads2',
                       'discordant_mates', 'junction_position', 'window']
    REJECTED_COLUMNS = ['fusion_id', 'gene1', 'gene2', 'breakpoint1', 'breakpoint2',
                        'confidence', 'reading_frame', 'reason']

    # -------------------------------------------------------
    # Parameters
    # -------------------------------------------------------

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam(
            'inputAlignment', PointerParam, pointerClass='AlignmentFile',
            label='STAR alignment:',
            help='STAR BAM aligned with "STAR chimeric detection (fusions)" enabled. '
                 'It can be used directly or after Picard, but not after GATK '
                 'SplitNCigarReads. Reference FASTA and GTF are read from its metadata.'
        )

        group = form.addGroup('Arriba databases')
        group.addParam(
            'blacklistMode', EnumParam, choices=self.BLACKLIST_MODES,
            default=self.BLACKLIST_AUTO, label='Blacklist:',
            help='Automatic selects the blacklist bundled with Arriba for GRCh37, GRCh38, '
                 'GRCm38 or GRCm39 from the reference assembly. It is the main filter '
                 'against recurrent artifacts; disabling it increases false positives.'
        )
        group.addParam(
            'blacklistFile', FileParam, condition='blacklistMode == %d' % self.BLACKLIST_CUSTOM,
            label='Blacklist file:', help='Blacklist in Arriba format (TSV, may be gzipped).'
        )
        group.addParam(
            'useKnownFusions', BooleanParam, default=True,
            label='Use bundled known fusions:',
            help='Known/recurrent fusions of the assembly (-k and -t). They increase '
                 'sensitivity and are reported in the tags column.'
        )
        group.addParam(
            'useProteinDomains', BooleanParam, default=True,
            label='Use bundled protein domains:',
            help='Annotate the protein domains retained by each fusion (-p).'
        )

        form.addSection(label='Calling')
        form.addParam(
            'strandedness', EnumParam, choices=self.STRANDEDNESS_MODES, default=0,
            label='Library strandedness:', help='Arriba -s. auto infers it from the data.'
        )
        form.addParam(
            'interestingContigs', StringParam, default='',
            label='Contigs to analyse:',
            help='Arriba -i: space-separated contigs; fusions on other contigs are ignored. '
                 'Empty uses the Arriba default (1-22 X Y and viral AC_*/NC_*), which also '
                 'covers mouse. Names are accepted with or without the chr prefix and * '
                 'is a wildcard. Set it for other species, e.g. "*" for all contigs.'
        )
        form.addParam(
            'minSupport', IntParam, default=2, label='Minimum supporting reads:',
            help='Arriba -S: split reads and discordant mates combined.'
        )
        form.addParam(
            'maxEvalue', FloatParam, default=0.3, label='Maximum e-value:',
            help='Arriba -E. Higher values increase sensitivity and false positives.'
        )
        form.addParam(
            'fragmentLength', IntParam, default=200, label='Fragment length (single-end):',
            help='Arriba -F. Mean fragment length, used only for single-end data.'
        )
        form.addParam(
            'fillGaps', BooleanParam, default=False, label='Fill transcript gaps from the assembly:',
            help='Arriba -I. Fill incomplete fusion transcripts ("...") with the reference '
                 'sequence, so that more peptides can be predicted.'
        )
        form.addParam(
            'extraArgs', StringParam, default='', expertLevel=LEVEL_ADVANCED,
            label='Additional Arriba arguments:',
            help='Passed verbatim, e.g. "-f read_through" to disable a filter.'
        )

        form.addSection(label='Fusion peptides')
        form.addParam(
            'minConfidence', EnumParam, choices=self.CONFIDENCES, default=1,
            label='Minimum confidence:',
            help='Fusions below this Arriba confidence are kept in fusions.tsv but '
                 'no peptide is generated for them.'
        )
        form.addParam(
            'peptideLength', IntParam, default=25, label='Peptide length (aa):',
            help='Window spanning the junction: (length - 1) / 2 residues upstream of '
                 'the breakpoint and the rest downstream.'
        )
        form.addParam(
            'includeOutOfFrame', BooleanParam, default=True,
            label='Out-of-frame peptides up to the stop codon:',
            help='For frameshift fusions, report the upstream flank plus the whole novel '
                 'sequence up to the first stop codon.'
        )
        form.addParallelSection(threads=1, mpi=1)

    # -------------------------------------------------------
    # Steps
    # -------------------------------------------------------

    def _insertAllSteps(self):
        self._insertFunctionStep(self.prepareInputsStep)
        self._insertFunctionStep(self.arribaStep)
        self._insertFunctionStep(self.peptidesStep)
        self._insertFunctionStep(self.createOutputStep)

    def prepareInputsStep(self):
        errors = self._validate()
        if errors:
            raise RuntimeError('Invalid Arriba inputs: ' + '; '.join(errors))
        os.makedirs(self._getExtraPath(), exist_ok=True)
        with open(self._getCommandFile(), 'w') as commandFile:
            commandFile.write('')
        alignment = self.inputAlignment.get()
        header = self._getExtraPath('input.header.sam')
        self.runTool('samtools', ['view', '-H', '-o', header, alignment.getFileName()])
        self.checkChimericHeader(header)
        settings = {'databases': self._resolveDatabases(alignment)}
        with open(self._getSettingsFile(), 'w') as handle:
            json.dump(settings, handle, indent=2, sort_keys=True)

    def arribaStep(self):
        alignment = self.inputAlignment.get()
        databases = self._readSettings()['databases']
        for path in (self._getFusionsFile(), self._getDiscardedFile()):
            self.removeIndex(path)
        args = [
            '-x', alignment.getFileName(),
            '-a', alignment.getReferenceFasta(),
            '-g', alignment.getReferenceGtf(),
            '-o', self._getFusionsFile(),
            '-O', self._getDiscardedFile(),
            '-s', self.STRANDEDNESS_MODES[self.strandedness.get()],
            '-S', self.minSupport.get(),
            '-E', self.maxEvalue.get(),
            '-F', self.fragmentLength.get(),
            '-@', max(1, self.numberOfThreads.get()),
        ]
        if databases.get('blacklist'):
            args.extend(['-b', databases['blacklist']])
        else:
            args.extend(['-f', 'blacklist'])
        if databases.get('knownFusions'):
            args.extend(['-k', databases['knownFusions'], '-t', databases['knownFusions']])
        if databases.get('proteinDomains'):
            args.extend(['-p', databases['proteinDomains']])
        contigs = (self.interestingContigs.get() or '').split()
        if contigs:
            args.extend(['-i', ','.join(contigs)])
        if self.fillGaps.get():
            args.append('-I')
        args.extend(shlex.split(self.extraArgs.get() or ''))
        self.runTool('arriba', args)
        self.checkNonempty(self._getFusionsFile(), 'Arriba fusions')
        self.readFusions(self._getFusionsFile())

        vcf = self._getVcfFile()
        self.removeIndex(vcf)
        script = os.path.join(self._getArribaPrefix(), 'bin', 'convert_fusions_to_vcf.sh')
        try:
            # The script indexes the FASTA; use a local link so the source folder is untouched.
            reference = self.getPreparedReference()
            self.stageFile(alignment.getReferenceFasta(), reference)
            self.reuseIndex(alignment.getReferenceFasta() + '.fai', reference + '.fai',
                            alignment.getReferenceFasta(), self.validFastaIndex)
            self.ensureFastaIndex(reference)
            self.runTool(script, [reference, self._getFusionsFile(), vcf])
        except Exception as error:
            self.warning('Fusions could not be converted to VCF: {}'.format(error))
            self.removeIndex(vcf)

    def peptidesStep(self):
        fusions = self.readFusions(self._getFusionsFile())
        counts = self.writeFusionPeptides(
            fusions, self._getPeptidesFile(), self._getPeptidesFasta(), self._getRejectedFile(),
            self.peptideLength.get(), self.CONFIDENCES[self.minConfidence.get()],
            self.includeOutOfFrame.get())
        settings = self._readSettings()
        settings['counts'] = counts
        with open(self._getSettingsFile(), 'w') as handle:
            json.dump(settings, handle, indent=2, sort_keys=True)

    def createOutputStep(self):
        alignment = self.inputAlignment.get()
        counts = self._readSettings()['counts']
        vcf = self._getVcfFile()
        output = FusionReport(
            filename=self._getFusionsFile(),
            discardedFile=self._getDiscardedFile(),
            peptidesFile=self._getPeptidesFile(),
            peptidesFasta=self._getPeptidesFasta(),
            rejectedFile=self._getRejectedFile(),
            vcfFile=vcf if os.path.isfile(vcf) and os.path.getsize(vcf) > 0 else None,
            sampleName=alignment.getSampleName(),
            scientificName=alignment.getReferenceScientificName(),
            assembly=alignment.getReferenceAssembly(),
            referenceFasta=alignment.getReferenceFasta(),
            peptideLength=self.peptideLength.get(),
            minConfidence=self.CONFIDENCES[self.minConfidence.get()],
            numFusions=counts['fusions'],
            numPeptides=counts['peptides'],
        )
        self._defineOutputs(outputFusions=output)
        self._defineSourceRelation(self.inputAlignment, output)

    # -------------------------------------------------------
    # Input checks and databases
    # -------------------------------------------------------

    @staticmethod
    def checkChimericHeader(header):
        """Require STAR chimeric output within the BAM and no SplitNCigarReads."""
        starCommands, programs = [], []
        with open(header) as handle:
            for line in handle:
                if not line.startswith('@PG\t'):
                    continue
                tags = {key: value for key, _, value in
                        (field.partition(':') for field in line.rstrip('\r\n').split('\t')[1:] if ':' in field)}
                programs.append(' '.join((tags.get('ID', ''), tags.get('PN', ''), tags.get('CL', ''))))
                if tags.get('ID', '').startswith('STAR') or tags.get('PN') == 'STAR':
                    starCommands.append(tags.get('CL', ''))
        if any('SplitNCigarReads' in program for program in programs):
            raise RuntimeError('The BAM was processed with GATK SplitNCigarReads. Use the STAR '
                               'alignment (optionally after Picard) as Arriba input.')
        if not starCommands:
            raise RuntimeError('The BAM header has no STAR @PG record. Arriba requires a STAR '
                               'alignment with chimeric detection enabled.')
        command = starCommands[-1]
        segment = re.search(r'--chimSegmentMin\s+(\d+)', command)
        if not segment or int(segment.group(1)) <= 0 or not re.search(r'--chimOutType\s+WithinBAM', command):
            raise RuntimeError('STAR was run without chimeric output in the BAM. Repeat the RNA-seq '
                               'alignment with "STAR chimeric detection (fusions)" enabled.')

    @classmethod
    def getDatabaseKey(cls, assembly):
        name = re.sub(r'[^a-z0-9]', '', (assembly or '').lower())
        for aliases, key in cls.DATABASE_ASSEMBLIES:
            if any(name == alias or name.startswith(alias + 'p') for alias in aliases):
                return key
        return None

    @staticmethod
    def findDatabaseFile(directory, prefix, key, extension):
        matches = sorted(glob.glob(os.path.join(directory, '{}_{}_v*{}'.format(prefix, key, extension))))
        return matches[-1] if matches else None

    def _getArribaPrefix(self):
        prefix = Plugin.runCondaCommand(self, '', ARRIBA_DIC, 'printenv CONDA_PREFIX', retOut=True)
        return (prefix or '').strip()

    def _resolveDatabases(self, alignment):
        databases = {'blacklist': None, 'knownFusions': None, 'proteinDomains': None, 'assemblyKey': None}
        if self.blacklistMode.get() == self.BLACKLIST_CUSTOM:
            self.checkNonempty(self.blacklistFile.get(), 'Blacklist')
            databases['blacklist'] = os.path.abspath(self.blacklistFile.get())
        needBundled = (self.blacklistMode.get() == self.BLACKLIST_AUTO
                       or self.useKnownFusions.get() or self.useProteinDomains.get())
        if not needBundled:
            return databases
        key = self.getDatabaseKey(alignment.getReferenceAssembly())
        if key is None:
            self.warning('Arriba has no bundled databases for assembly "{}"; running without '
                         'them.'.format(alignment.getReferenceAssembly() or 'unknown'))
            return databases
        databases['assemblyKey'] = key
        directory = os.path.join(self._getArribaPrefix(), 'var', 'lib', 'arriba')
        wanted = [('blacklist', 'blacklist', '.tsv.gz', self.blacklistMode.get() == self.BLACKLIST_AUTO),
                  ('knownFusions', 'known_fusions', '.tsv.gz', self.useKnownFusions.get()),
                  ('proteinDomains', 'protein_domains', '.gff3', self.useProteinDomains.get())]
        for field, prefix, extension, enabled in wanted:
            if enabled:
                databases[field] = self.findDatabaseFile(directory, prefix, key, extension)
                if databases[field] is None:
                    self.warning('Bundled Arriba {} for {} not found in {}.'.format(prefix, key, directory))
        return databases

    # -------------------------------------------------------
    # Fusion table and peptides
    # -------------------------------------------------------

    @staticmethod
    def readFusions(path):
        """Read an Arriba fusions TSV as a list of dictionaries."""
        with open(path, newline='') as handle:
            header = handle.readline().rstrip('\r\n')
            if not header.startswith('#gene1\tgene2'):
                raise RuntimeError('Not an Arriba fusions file: {}'.format(path))
            columns = header.lstrip('#').split('\t')
            fusions = []
            for number, line in enumerate(handle, start=1):
                fields = line.rstrip('\r\n').split('\t')
                if len(fields) != len(columns):
                    raise RuntimeError('Malformed Arriba row {} in {}'.format(number, path))
                row = dict(zip(columns, fields))
                row['fusion_id'] = 'fusion_{}'.format(number)
                fusions.append(row)
        return fusions

    @staticmethod
    def splitPeptide(peptide):
        """Split an Arriba peptide_sequence into (upstream, downstream) at the breakpoint.

        Non-template codons between two pipes belong to the novel downstream part.
        Returns None when the breakpoint cannot be located unambiguously.
        """
        parts = peptide.split('|')
        if len(parts) == 2:
            return parts[0], parts[1]
        if len(parts) == 3:
            return parts[0], parts[1] + parts[2]
        return None

    @classmethod
    def getFusionPeptide(cls, row, length, includeOutOfFrame=True):
        """Return (window, junctionPosition) or (None, reason) for an Arriba fusion."""
        frame = row.get('reading_frame', '.')
        peptide = row.get('peptide_sequence', '.')
        if frame == 'stop-codon':
            return None, 'stop_codon_before_junction'
        if peptide in ('', '.'):
            return None, 'no_peptide_predicted'
        if frame not in ('in-frame', 'out-of-frame'):
            return None, 'unknown_reading_frame'
        if frame == 'out-of-frame' and not includeOutOfFrame:
            return None, 'out_of_frame_excluded'
        parts = cls.splitPeptide(peptide)
        if parts is None:
            return None, 'unexpected_breakpoint_format'
        upstream, downstream = parts
        if '*' in upstream:
            return None, 'stop_codon_before_junction'
        downstream = downstream.split('*', 1)[0]
        upstreamLength = (length - 1) // 2
        if len(upstream) < upstreamLength:
            return None, 'too_close_to_protein_start'
        if not downstream:
            return None, 'no_residues_after_junction'
        if frame == 'in-frame':
            downstreamLength = length - upstreamLength
            if len(downstream) < downstreamLength:
                return None, 'incomplete_sequence_after_junction'
            downstream = downstream[:downstreamLength]
        window = upstream[len(upstream) - upstreamLength:] + downstream
        if not re.fullmatch(r'[A-Za-z]+', window):
            return None, 'ambiguous_residue'
        return window, upstreamLength

    @classmethod
    def writeFusionPeptides(cls, fusions, csvPath, fastaPath, rejectedPath, length,
                            minConfidence='medium', includeOutOfFrame=True):
        """Write unique junction peptides (CSV and FASTA) and rejected fusions."""
        minimum = cls.CONFIDENCES.index(minConfidence)
        seen = set()
        counts = {'fusions': len(fusions), 'peptides': 0, 'rejected': 0}
        with open(csvPath, 'w', newline='') as csvHandle, open(fastaPath, 'w') as fastaHandle, \
                open(rejectedPath, 'w', newline='') as rejectedHandle:
            writer = csv.writer(csvHandle)
            rejected = csv.writer(rejectedHandle, delimiter='\t', lineterminator='\n')
            writer.writerow(cls.PEPTIDE_COLUMNS)
            rejected.writerow(cls.REJECTED_COLUMNS)
            for row in fusions:
                confidence = row.get('confidence', '')
                if confidence not in cls.CONFIDENCES:
                    window, reason = None, 'unknown_confidence'
                elif cls.CONFIDENCES.index(confidence) < minimum:
                    window, reason = None, 'below_min_confidence'
                else:
                    window, reason = cls.getFusionPeptide(row, length, includeOutOfFrame)
                if window is None:
                    counts['rejected'] += 1
                    rejected.writerow([row['fusion_id'], row['gene1'], row['gene2'], row['breakpoint1'],
                                       row['breakpoint2'], confidence, row.get('reading_frame', ''), reason])
                    continue
                junction = reason
                sequence = window.upper()
                if sequence in seen:
                    continue
                seen.add(sequence)
                counts['peptides'] += 1
                symbol = '{}--{}'.format(row['gene1'], row['gene2'])
                writer.writerow([sequence, symbol, row['fusion_id'], confidence, row['reading_frame'],
                                 row['type'], row['breakpoint1'], row['breakpoint2'], row['split_reads1'],
                                 row['split_reads2'], row['discordant_mates'], junction,
                                 window[:junction] + '|' + window[junction:]])
                fastaHandle.write('>{}|{}|{}|{}|{}|{}\n{}\n'.format(
                    row['fusion_id'], symbol, row['breakpoint1'], row['breakpoint2'],
                    confidence, row['reading_frame'], sequence))
        return counts

    # -------------------------------------------------------
    # Paths
    # -------------------------------------------------------

    def _getFusionsFile(self):
        return self._getExtraPath('fusions.tsv')

    def _getDiscardedFile(self):
        return self._getExtraPath('fusions.discarded.tsv')

    def _getPeptidesFile(self):
        return self._getExtraPath('fusion_peptides.csv')

    def _getPeptidesFasta(self):
        return self._getExtraPath('fusion_peptides.fasta')

    def _getRejectedFile(self):
        return self._getExtraPath('rejected.tsv')

    def _getVcfFile(self):
        return self._getExtraPath('fusions.vcf')

    def _getSettingsFile(self):
        return self._getExtraPath('arriba_settings.json')

    def _readSettings(self):
        with open(self._getSettingsFile()) as handle:
            return json.load(handle)

    def _getCommandFile(self):
        return self._getExtraPath('arriba_commands.txt')

    # -------------------------------------------------------
    # Validation, summary and methods
    # -------------------------------------------------------

    def _validate(self):
        alignment = self.inputAlignment.get()
        if alignment is None:
            return ['A STAR AlignmentFile is required.']
        return self._validateAlignment(alignment) + self._validateParameters()

    @staticmethod
    def _validateAlignment(alignment):
        errors = []
        for path, label in ((alignment.getFileName(), 'BAM'),
                            (alignment.getReferenceFasta(), 'Reference FASTA'),
                            (alignment.getReferenceGtf(), 'Reference GTF')):
            if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
                errors.append('{} is missing or empty: {}'.format(label, path))
        if alignment.getFormat() and alignment.getFormat() != 'BAM':
            errors.append('The alignment must be BAM.')
        if alignment.getAligner() and alignment.getAligner() != 'STAR':
            errors.append('Arriba requires a STAR alignment (found {}).'.format(alignment.getAligner()))
        return errors

    def _validateParameters(self):
        errors = []
        if self.blacklistMode.get() == self.BLACKLIST_CUSTOM and not (
                self.blacklistFile.get() and os.path.isfile(self.blacklistFile.get())):
            errors.append('Select an existing blacklist file.')
        if self.peptideLength.get() is None or self.peptideLength.get() < 8:
            errors.append('Peptide length must be at least 8 residues.')
        if self.minSupport.get() is None or self.minSupport.get() < 1:
            errors.append('Minimum supporting reads must be positive.')
        if self.maxEvalue.get() is None or self.maxEvalue.get() <= 0:
            errors.append('Maximum e-value must be positive.')
        if self.fragmentLength.get() is None or self.fragmentLength.get() <= 0:
            errors.append('Fragment length must be positive.')
        try:
            shlex.split(self.extraArgs.get() or '')
        except ValueError as error:
            errors.append('Invalid additional arguments: {}'.format(error))
        return errors

    def _summary(self):
        summary = ['Blacklist: {}'.format(self.BLACKLIST_MODES[self.blacklistMode.get()]),
                   'Peptides: confidence >= {}, length {}'.format(
                       self.CONFIDENCES[self.minConfidence.get()], self.peptideLength.get())]
        output = getattr(self, 'outputFusions', None)
        if output is not None:
            summary.insert(0, 'Fusions passing filters: {}; unique junction peptides: {}'.format(
                output.getNumFusions(), output.getNumPeptides()))
            try:
                databases = self._readSettings()['databases']
                summary.append('Databases ({}): blacklist {}, known fusions {}, protein domains {}'.format(
                    databases.get('assemblyKey') or 'none',
                    *[os.path.basename(databases[key]) if databases.get(key) else 'not used'
                      for key in ('blacklist', 'knownFusions', 'proteinDomains')]))
            except (OSError, ValueError, KeyError) as error:
                summary.append('Database information unavailable: {}'.format(error))
        return summary

    def _methods(self):
        if not hasattr(self, 'outputFusions'):
            return []
        return ['Gene fusions were detected with Arriba {} from STAR chimeric alignments, and '
                'peptides spanning the fusion junctions were extracted from the predicted '
                'fusion proteins.'.format(ARRIBA_DIC['version'])]
