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
import gzip
import http.client
import json
import os
import re
import shlex
import shutil
import subprocess
import time
import zlib
import urllib.error
import urllib.request
from urllib.parse import urlparse

from pwem.protocols import EMProtocol
from pyworkflow.protocol.params import (
    BooleanParam,
    EnumParam,
    StringParam
)

from pwchem import Plugin
from pwchem.constants import RNASEQ_DIC
from pwchem.objects import VCFFile, SetOfVCFFiles
from pwchem.utils.utilsRNA import GATKPreparationMixin
from pwchem.utils.utilsSpecies import GenomicResourceMixin, COMMON_SPECIES, getProviderSpeciesName, parseCustomSpecies


class ProtDownloadVCF(GenomicResourceMixin, EMProtocol):
    """Download indexed known-variant VCFs from Ensembl, NCBI or EVA.

    Species, assembly and release are selected explicitly or resolved using
    Latest. NCBI requests can use EVA when a suitable dbSNP resource is absent.
    Provider resources are not biologically interchangeable for BQSR.
    Multiple species are handled independently; successful files and metadata
    are published as a SetOfVCFFiles.

    Downloads are staged locally. Complete chromosome collections are joined
    with bcftools; original indexes are not reused after concatenation or
    repair. Records are checked strictly by default; optional repair retains
    the original VCF and an exclusion report. Assembly labels alone do not
    establish sequence or REF-allele compatibility with a reference FASTA.
    """

    # ---------------------------------------------------------------------
    # Sources
    # ---------------------------------------------------------------------

    SOURCE_ENSEMBL = 0
    SOURCE_NCBI = 1

    SOURCE_CONDITION = 'source == %d'

    # ---------------------------------------------------------------------
    # Species selection
    # ---------------------------------------------------------------------

    SPECIES_COMMON = 0
    SPECIES_CUSTOM = 1

    # ---------------------------------------------------------------------
    # Ensembl REST
    # ---------------------------------------------------------------------

    ENSEMBL_REST_DATA_URL = (
        'https://rest.ensembl.org/info/data'
        '?content-type=application/json'
    )

    ENSEMBL_REST_ASSEMBLY_URL = (
        'https://rest.ensembl.org/info/assembly/{}'
        '?content-type=application/json'
    )

    ENSEMBL_FTP_BASE_URL = (
        'https://ftp.ensembl.org/pub/'
    )

    # Ensembl Genomes hosts non-vertebrate divisions such as plants.
    # The 'current' alias is used because Ensembl Genomes releases do not
    # necessarily have the same release number as the main Ensembl site.
    ENSEMBL_GENOMES_FTP_BASE_URL = (
        'https://ftp.ebi.ac.uk/ensemblgenomes/pub/'
    )

    ENSEMBL_GENOMES_DIVISIONS = (
        'plants',
        'metazoa',
        'fungi',
        'protists',
        'bacteria'
    )

    # ---------------------------------------------------------------------
    # NCBI dbSNP
    # ---------------------------------------------------------------------

    NCBI_DBSNP_VCF_URL = (
        'https://ftp.ncbi.nih.gov/snp/latest_release/VCF/'
    )

    # ---------------------------------------------------------------------
    # European Variation Archive (EVA)
    # ---------------------------------------------------------------------

    EVA_RELEASE = '9'

    EVA_BASE_URL = (
        'https://ftp.ebi.ac.uk/pub/databases/eva/rs_releases/'
        'release_{}/by_species/'.format(EVA_RELEASE)
    )

    # ---------------------------------------------------------------------
    # Allowed remote hosts
    # ---------------------------------------------------------------------

    ALLOWED_HOSTS = {
        'rest.ensembl.org',
        'ftp.ensembl.org',
        'ftp.ebi.ac.uk',
        'ftp.ncbi.nih.gov'
    }
    EMPTY_PARAMETER_ERROR = '{} cannot be empty.'
    ENSEMBL_SPECIES = 'Ensembl species'

    VCF_GZ_SUFFIX = '.vcf.gz'
    VCF_FILENAME = 'variants' + VCF_GZ_SUFFIX
    HREF_PATTERN = r'href="([^"]+)"'

    _label = 'download vcf'

    # =====================================================================
    # Parameters
    # =====================================================================

    def _defineParams(self, form):
        form.addSection(label='Source')

        form.addParam(
            'source',
            EnumParam,
            choices=[
                'Ensembl',
                'NCBI'
            ],
            default=self.SOURCE_ENSEMBL,
            label='Source: ',
            help=(
                'Select the database used to download known variant VCF '
                'files.\n\n'
                'When NCBI is selected, dbSNP is used when a VCF is '
                'available. NCBI currently maintains dbSNP VCF releases '
                'for human assemblies; for non-human species, variant '
                'data are automatically retrieved from the European '
                'Variation Archive (EVA).'
            )
        )

        form.addSection(label='Species selection')

        form.addParam(
            'speciesSelection',
            EnumParam,
            choices=[
                'Common species',
                'Custom species'
            ],
            default=self.SPECIES_COMMON,
            label='Species selection: ',
            help=(
                'Select species from the common species list or '
                'enter scientific species names manually.'
            )
        )

        form.addParam(
            'commonSpecies',
            StringParam,
            default='',
            condition=(
                'speciesSelection == %d'
                % self.SPECIES_COMMON
            ),
            label='Common species: ',
            help=(
                'Select one or more common species using the wizard.'
            )
        )

        form.addParam(
            'customSpecies',
            StringParam,
            default='',
            condition=(
                'speciesSelection == %d'
                % self.SPECIES_CUSTOM
            ),
            label='Species: ',
            help=(
                'Enter one or more scientific species names separated '
                'by semicolons.\n\n'
                'Examples:\n'
                'Bos taurus\n'
                'Bos taurus;Oryza sativa'
            )
        )

        form.addParam(
            'assemblies',
            StringParam,
            default='Latest',
            condition=(
                self.SOURCE_CONDITION
                % self.SOURCE_ENSEMBL
            ),
            label='Assemblies: ',
            help=(
                'Use "Latest" to resolve the current assembly for '
                'every selected species.\n\n'
                'Alternatively, provide one assembly per species.\n\n'
                'Examples:\n'
                'Latest\n'
                'GRCh38\n'
                'GRCh38;GRCm39'
            )
        )

        form.addParam(
            'releases',
            StringParam,
            default='Latest',
            condition=(
                self.SOURCE_CONDITION
                % self.SOURCE_ENSEMBL
            ),
            label='Ensembl releases: ',
            help=(
                'Use "Latest" to query the current Ensembl release.\n\n'
                'Alternatively, provide one release per species.\n\n'
                'Examples:\n'
                'Latest\n'
                '116\n'
                '116;116'
            )
        )

        form.addParam(
            'ncbiAssemblies',
            StringParam,
            default='Latest',
            condition=(
                self.SOURCE_CONDITION
                % self.SOURCE_NCBI
            ),
            label='NCBI assemblies: ',
            help=(
                'Use "Latest" to resolve the current NCBI assembly for '
                'every selected species.\n\n'
                'Alternatively, provide a versioned NCBI assembly '
                'accession (GCF_ or GCA_).\n\n'
                'If dbSNP does not provide a VCF for the selected species '
                'and assembly, the protocol automatically searches EVA.\n\n'
                'Example:\n'
                'GCF_000001405.40'
            )
        )

        form.addSection(label='Download options')

        form.addParam('overwrite', BooleanParam, default=False, label='Overwrite existing files: ')
        form.addParam('repairMalformedRecords', BooleanParam, default=True,
                      label='Repair malformed records:',
                      help='Exclude records that GATK cannot read (REF not made of A/C/G/T/N bases, e.g. '
                           'Ensembl rs1553632783 with REF <W>), keeping the original file and an '
                           'exclusion report (.excluded.tsv). If disabled, such records stop the download.')

        form.addParallelSection(threads=4, mpi=0)

    # =====================================================================
    # Steps
    # =====================================================================

    def _insertAllSteps(self):
        self._insertFunctionStep(self.resolveVCFsStep)

        self._insertFunctionStep(self.downloadVCFsStep)

        self._insertFunctionStep(self.createOutputStep)

    # =====================================================================
    # Resolve
    # =====================================================================

    def resolveVCFsStep(self):
        vcfInfo = self._getSelectedVCFs()

        if self.source.get() == self.SOURCE_ENSEMBL:
            self._resolveEnsemblVCFs(vcfInfo)
        else:
            self._resolveNcbiVCFs(vcfInfo)

        self._writeVCFInfo(vcfInfo)

    # =====================================================================
    # Species
    # =====================================================================


    def _getSelectedSpecies(self):
        if self.speciesSelection.get() == self.SPECIES_COMMON:
            selected = self.splitParameterValues(self.commonSpecies.get())
        else:
            selected = parseCustomSpecies(self.customSpecies.get())

        if not selected:
            raise ValueError('At least one species must be selected.')

        return list(dict.fromkeys(selected))

    # =====================================================================
    # VCF information
    # =====================================================================

    def _getSelectedVCFs(self):
        species = self._getSelectedSpecies()

        if self.source.get() == self.SOURCE_ENSEMBL:
            return self._getSelectedEnsemblVCFs(species)

        return self._getSelectedNcbiVCFs(species)

    # ---------------------------------------------------------------------
    # Ensembl information
    # ---------------------------------------------------------------------

    def _getSelectedEnsemblVCFs(self, species):
        assemblies = self.expandParameterValues(self.assemblies.get(), len(species), 'assemblies')

        releases = self.expandParameterValues(self.releases.get(), len(species), 'releases')

        vcfInfo = []

        for speciesName, assembly, release in zip(species, assemblies, releases):
            scientificName = speciesName.strip()

            ensemblName = getProviderSpeciesName(scientificName, 'ensembl')

            speciesInfo = COMMON_SPECIES.get(scientificName)

            defaultAssembly = speciesInfo.get('assembly') if speciesInfo else None

            vcfInfo.append({
                'scientificName': scientificName,
                'ensemblName': ensemblName,
                'defaultAssembly': defaultAssembly,
                'assembly': assembly,
                'release': release,
                'source': 'Ensembl',
                'database': 'Ensembl Variation',
                'variantType': 'known',
                'vcfFile': None,
                'indexFile': None,
                'error': None
            })

        return vcfInfo

    # ---------------------------------------------------------------------
    # NCBI information
    # ---------------------------------------------------------------------

    def _getSelectedNcbiVCFs(self, species):
        assemblies = self.expandParameterValues(
            self.ncbiAssemblies.get(),
            len(species),
            'NCBI assemblies'
        )

        vcfInfo = []

        for speciesName, assemblyRequest in zip(species, assemblies):
            scientificName = speciesName.strip()

            ncbiTaxon = getProviderSpeciesName(scientificName, 'ncbi')

            accession = None

            if assemblyRequest.lower() != 'latest':
                accession = assemblyRequest.upper()

            vcfInfo.append({
                'scientificName': scientificName,
                'ncbiTaxon': ncbiTaxon,
                'assemblyRequest': assemblyRequest,
                'accession': accession,
                'assembly': 'Latest',
                'release': 'latest',
                'requestedSource': 'NCBI',
                'source': None,
                'database': None,
                'variantType': 'known',
                'vcfFile': None,
                'indexFile': None,
                'error': None
            })

        return vcfInfo

    # ---------------------------------------------------------------------
    # Parameter utilities
    # ---------------------------------------------------------------------


    # =====================================================================
    # Ensembl resolution
    # =====================================================================

    def _resolveEnsemblVCFs(self, vcfInfo):
        latestRelease = None

        for info in vcfInfo:
            try:
                info['requestedRelease'] = info['release']
                if info['release'].lower() == 'latest':
                    if latestRelease is None:
                        latestRelease = self.getLatestEnsemblRelease()

                    info['release'] = str(latestRelease)

                info['assembly'] = (
                    self._resolveEnsemblAssembly(info['assembly'], info)
                )

            except (RuntimeError, ValueError, OSError) as error:
                info['error'] = str(error)
                info['vcfFile'] = None
                info['indexFile'] = None

                self.warning(
                    'Could not resolve Ensembl data for {}: {}'
                    .format(
                        info['scientificName'],
                        error
                    )
                )


    def _resolveEnsemblAssembly(self, assembly, info):
        assembly = assembly.strip()

        if assembly.lower() != 'latest':
            return assembly

        if info.get('requestedRelease', 'Latest').lower() != 'latest':
            raise RuntimeError('Specify an assembly for an explicit historical release; '
                               'the current assembly cannot establish historical compatibility.')

        return self._getLatestEnsemblAssembly(info['ensemblName'])

    def _getLatestEnsemblAssembly(self, species):
        species = self._validateUrlComponent(species, self.ENSEMBL_SPECIES)

        url = self.ENSEMBL_REST_ASSEMBLY_URL.format(species)

        data = self._requestJson(url, 'latest assembly for {}'.format(species))

        assembly = data.get('assembly_name')

        if not assembly:
            raise RuntimeError(
                'The Ensembl REST response does not contain '
                'an assembly name for {}.'.format(
                    species
                )
            )

        return assembly

    # =====================================================================
    # NCBI resolution
    # =====================================================================

    def _resolveNcbiVCFs(self, vcfInfo):
        """Resolve assemblies needed by the NCBI/EVA source.

        For an explicit GCF_/GCA_ accession, resolve its assembly name through
        NCBI, retaining versioned accession identity.

        For ``Latest``:
          * Homo sapiens is resolved through NCBI because dbSNP provides the
            human VCF there.
          * Non-human species are left unresolved here. They are handled
            directly by EVA during the download step, where the newest
            assembly actually available in the selected EVA release is chosen.
        """

        for info in vcfInfo:
            try:
                self._resolveNcbiAssembly(info)
            except (RuntimeError, ValueError, OSError) as error:
                info['error'] = str(error)
                info['vcfFile'] = None
                info['indexFile'] = None

                self.warning(
                    'Could not resolve NCBI data for {}: {}'.format(info['scientificName'], error)
                )

    def _resolveNcbiAssembly(self, info):
        """Fill accession, assembly name, taxonomy and compatible accessions of one species."""
        assemblyRequest = str(info.get('assemblyRequest', 'Latest')).strip()
        isLatest = assemblyRequest.lower() == 'latest'
        isHuman = self._normaliseEvaName(info['scientificName']) == 'homosapiens'
        if isLatest and not isHuman:
            info['accession'] = None
            info['assembly'] = 'Latest'
            return

        if info.get('accession') is None:
            info['accession'] = self._getNcbiReferenceAccession(info['ncbiTaxon'])

        info['assembly'] = self._getNcbiAssemblyName(info['accession'])
        report = self._getNcbiAssemblyReport(info['accession'])
        assemblyInfo = report.get('assemblyInfo') or report.get('assembly_info') or {}
        status = str(assemblyInfo.get('assemblyStatus') or assemblyInfo.get('assembly_status') or '').lower()
        if status in ('suppressed', 'retired'):
            raise RuntimeError('NCBI assembly {} is {}.'.format(info['accession'], status))
        info['taxonomyId'] = self.validateNcbiOrganism(info['scientificName'], report.get('organism') or {})
        info['compatibleAccessions'] = [info['accession']] + self._pairedAccessions(assemblyInfo)

    @staticmethod
    def _pairedAccessions(assemblyInfo):
        """Return the paired RefSeq/GenBank accession when NCBI states it is identical."""
        paired = assemblyInfo.get('pairedAssembly') or assemblyInfo.get('paired_assembly') or {}
        different = paired.get('refseqGenbankAreDifferent', paired.get('refseq_genbank_are_different'))
        return [paired['accession']] if paired.get('accession') and different is False else []

    def _getNcbiReferenceAccession(self, taxon):
        """Return the NCBI reference assembly (newest if none), preferring RefSeq.

        dbSNP VCF availability is checked later. Resolving a GenBank
        assembly here therefore does not imply that dbSNP provides a VCF
        for that assembly.
        """

        reports = []
        for source in ('RefSeq', 'GenBank'):
            reports = self._getNcbiAssemblyReports(taxon, source)
            if reports:
                break

        if not reports:
            raise RuntimeError(
                'NCBI does not provide a current RefSeq or GenBank '
                'assembly for {}.'.format(taxon)
            )

        latestReport = self.selectNcbiAssembly(reports)

        accession = (
            latestReport.get('accession')
            or latestReport.get('currentAccession')
            or latestReport.get('current_accession')
        )

        if not accession:
            raise RuntimeError(
                'The NCBI assembly report for {} does not '
                'contain an accession.'.format(taxon)
            )

        return accession

    def _getNcbiAssemblyReports(self, taxon, assemblySource):
        """Retrieve NCBI assembly reports for one taxon and source."""

        outputFile = self._getTmpPath(
            '{}_{}_ncbi_summary.jsonl'.format(self.safeName(taxon), assemblySource.lower())
        )

        arguments = (
            'summary genome taxon {} '
            '--assembly-source {} '
            '--tax-exact-match '
            '--as-json-lines '
            '> {}'
        ).format(
            shlex.quote(taxon),
            assemblySource,
            shlex.quote(outputFile)
        )

        return self._runNcbiSummary(arguments, outputFile)

    def _runNcbiSummary(self, arguments, outputFile):
        if os.path.exists(outputFile):
            os.remove(outputFile)
        try:
            Plugin.runCondaCommand(self, arguments, RNASEQ_DIC, 'datasets')
            return self.readJsonLines(outputFile)
        except Exception as error:
            raise RuntimeError('Could not retrieve NCBI assembly metadata: {}'.format(error)) from error

    def _getNcbiAssemblyReport(self, accession):
        cache = getattr(self, '_ncbiAssemblyReports', {})
        if accession in cache:
            return cache[accession]
        outputFile = self._getTmpPath('{}_assembly.jsonl'.format(self.safeName(accession)))
        arguments = 'summary genome accession {} --as-json-lines > {}'.format(
            shlex.quote(accession), shlex.quote(outputFile)
        )
        reports = self._runNcbiSummary(arguments, outputFile)
        matching = [report for report in reports
                    if report.get('accession', '').upper() == accession.upper()]
        if len(matching) != 1:
            raise RuntimeError('Could not retrieve an exact NCBI assembly report for {}.'.format(accession))
        cache[accession] = matching[0]
        self._ncbiAssemblyReports = cache
        return matching[0]

    def _getNcbiAssemblyName(self, accession):
        report = self._getNcbiAssemblyReport(accession)
        assemblyInfo = report.get('assemblyInfo') or report.get('assembly_info') or {}
        return (assemblyInfo.get('assemblyName') or assemblyInfo.get('assembly_name')
                or report.get('assemblyName') or report.get('assembly_name') or accession)

    # =====================================================================
    # Download
    # =====================================================================

    def downloadVCFsStep(self):
        vcfInfo = self._readVCFInfo()

        if self.source.get() == self.SOURCE_ENSEMBL:
            self._downloadEnsemblVCFs(vcfInfo)
        else:
            self._downloadNcbiVCFs(vcfInfo)

        self._writeVCFInfo(vcfInfo)

    # =====================================================================
    # Ensembl download
    # =====================================================================

    def _downloadIndexedVCF(self, info, outputDir, vcfUrl, **indexOptions):
        os.makedirs(outputDir, exist_ok=True)
        outputVCF = os.path.join(outputDir, self.VCF_FILENAME)
        self._downloadFile(vcfUrl, outputVCF)
        indexFile = self._ensureVCFIndex(outputVCF, vcfUrl, **indexOptions)
        info.update(vcfFile=outputVCF, indexFile=indexFile, error=None, downloadUrl=vcfUrl)

    def _downloadChromosomeVCFs(
            self, info, outputDir, baseUrl, filenames
    ):
        """Download and concatenate chromosome VCFs for GATK."""

        os.makedirs(outputDir, exist_ok=True)

        chromosomeDir = os.path.join(outputDir, 'chromosomes')
        os.makedirs(chromosomeDir, exist_ok=True)

        chromosomeVCFs = []

        for filename in filenames:

            vcfUrl = baseUrl + filename
            localVCF = os.path.join(chromosomeDir, filename)

            self.info('Downloading chromosome VCF: {}'.format(filename))

            self._downloadFile(vcfUrl, localVCF)

            self._ensureVCFIndex(
                localVCF,
                vcfUrl,
                assembly=info['assembly']
            )

            chromosomeVCFs.append(localVCF)

        outputVCF = os.path.join(outputDir, self.VCF_FILENAME)

        # Build the final VCF in a temporary path.
        temporaryVCF = outputVCF + '.tmp.vcf.gz'

        arguments = (
            'concat -a --threads {} -Oz -o {} {}'
        ).format(
            self._getThreads(),
            shlex.quote(temporaryVCF),
            ' '.join(shlex.quote(path) for path in chromosomeVCFs)
        )

        try:
            Plugin.runCondaCommand(
                self, arguments, RNASEQ_DIC, 'bcftools'
            )

            if not self.isNonemptyFile(temporaryVCF):
                raise RuntimeError(
                    'bcftools did not generate the combined VCF.'
                )

            # Chromosome files were already validated; check only the header
            # of the concatenation instead of parsing every record again.
            self._validateVCFHeader(temporaryVCF)

            # Replace the old output only after successful concatenation.
            self._removeLocalVCFIndexes(outputVCF)
            os.replace(temporaryVCF, outputVCF)

            indexFile = self._createLocalVCFIndex(outputVCF)

        finally:
            if os.path.exists(temporaryVCF):
                os.remove(temporaryVCF)

        info.update(
            vcfFile=outputVCF,
            indexFile=indexFile,
            error=None,
            downloadUrl=baseUrl,
            chromosomeFiles=filenames
        )

    def _downloadEnsemblVCFs(self, vcfInfo):
        for info in vcfInfo:
            if info.get('error'):
                continue

            try:
                filename, baseUrl, provider = self._findEnsemblVCF(info)


                info['database'] = provider

                if provider == 'Ensembl Genomes':
                    if info.get('requestedRelease', '').lower() == 'latest':
                        raise RuntimeError('The Ensembl Genomes release series differs from main Ensembl; '
                                           'specify the desired Ensembl Genomes release explicitly.')

                ensemblName = self._validateUrlComponent(info['ensemblName'], self.ENSEMBL_SPECIES)

                assembly = self._validateUrlComponent(info['assembly'], 'assembly')

                outputDir = self._getExtraPath(
                    '{}_{}_release-{}'.format(ensemblName, assembly, info['release'])
                )

                if isinstance(filename, list):
                    self._downloadChromosomeVCFs(
                        info,
                        outputDir,
                        baseUrl,
                        filename
                    )
                else:
                    self._downloadIndexedVCF(
                        info,
                        outputDir,
                        baseUrl + filename,
                        assembly=info['assembly']
                    )

            except (RuntimeError, ValueError, OSError, EOFError) as error:
                info['error'] = str(error)
                info['vcfFile'] = None
                info['indexFile'] = None

                self.warning(
                    'Could not download Ensembl VCF for {}: {}'
                    .format(
                        info['scientificName'],
                        error
                    )
                )
            finally:
                self._writeVCFInfo(vcfInfo)

    def _findEnsemblVCF(self, info):
        """Find a VCF in Ensembl main, then in Ensembl Genomes.

        Returns
        -------
        tuple
            ``(filename, base_url, provider)``.
        """

        ensemblName = self._validateUrlComponent(info['ensemblName'], self.ENSEMBL_SPECIES)

        release = self._validateUrlComponent(info['release'], 'Ensembl release')

        mainError = None

        # The main Ensembl FTP requires a numbered release. When REST is
        # unavailable, use the Ensembl Genomes "current" directories instead.
        if release != 'current':
            mainUrl = '{}release-{}/variation/vcf/{}/'.format(
                self.ENSEMBL_FTP_BASE_URL,
                release,
                ensemblName
            )

            try:
                filename = self._findVCFInRemoteDirectory(mainUrl, info['scientificName'], info['assembly'])
                return filename, mainUrl, 'Ensembl Variation'

            except RuntimeError as error:
                mainError = error
                self.info(
                    'No usable VCF found for {} in Ensembl main. '
                    'Trying Ensembl Genomes.'.format(
                        info['scientificName']
                    )
                )

        genomesResult = self._findEnsemblGenomesVCF(info)

        if genomesResult:
            filename, baseUrl, division = genomesResult
            self.info(
                'Using Ensembl Genomes {} VCF for {}: {}'
                .format(
                    division,
                    info['scientificName'],
                    filename
                )
            )
            return filename, baseUrl, 'Ensembl Genomes'

        raise RuntimeError(
            'No VCF file was found for {} in Ensembl main or '
            'Ensembl Genomes.'.format(
                info['scientificName']
            )
        ) from mainError

    def _findEnsemblGenomesVCF(self, info):
        """Search the Ensembl Genomes divisions for a species VCF."""

        ensemblName = self._validateUrlComponent(info['ensemblName'], self.ENSEMBL_SPECIES)

        for division in self.ENSEMBL_GENOMES_DIVISIONS:
            division = self._validateUrlComponent(division, 'Ensembl Genomes division')

            baseUrl = '{}release-{}/{}/variation/vcf/{}/'.format(
                self.ENSEMBL_GENOMES_FTP_BASE_URL,
                self._validateUrlComponent(info['release'], 'Ensembl Genomes release'),
                division,
                ensemblName
            )

            try:
                filename = self._findVCFInRemoteDirectory(baseUrl, info['scientificName'], info['assembly'])
                return filename, baseUrl, division

            except RuntimeError:
                continue

        return None

    EXCLUDED_VCF_WORDS = ('incl_consequences', 'phenotype', 'somatic', 'structural')
    CHROMOSOME_NAME = r'\d+|X|Y|MT'

    def _remoteVCFCandidates(self, html, url):
        candidates = sorted({
            filename for filename in re.findall(self.HREF_PATTERN, html)
            if filename.endswith(self.VCF_GZ_SUFFIX)
            and not any(word in filename.lower() for word in self.EXCLUDED_VCF_WORDS)
        })
        if not candidates:
            raise RuntimeError('No suitable known-variant VCFs found in {}'.format(url))
        return candidates

    def _chromosomeVCFs(self, candidates, speciesName):
        """Map chromosome name to its per-chromosome VCF filename."""
        chromosomePattern = re.compile(
            r'^' + re.escape(speciesName) + r'-chr(' + self.CHROMOSOME_NAME + r')\.vcf\.gz$', re.IGNORECASE)
        chromosomeFiles = {}
        for filename in candidates:
            match = chromosomePattern.fullmatch(filename)
            if not match:
                continue
            chromosome = match.group(1).upper()
            if chromosome in chromosomeFiles:
                raise RuntimeError('Duplicate chromosome VCF for {}.'.format(chromosome))
            chromosomeFiles[chromosome] = filename
        return chromosomeFiles

    def _checkChromosomeCompleteness(self, chromosomeFiles, speciesName, scientificName, assembly):
        data = self._requestJson(self.ENSEMBL_REST_ASSEMBLY_URL.format(speciesName),
                                 'chromosomes for {}'.format(scientificName))
        if assembly and data.get('assembly_name') != assembly:
            raise RuntimeError('Cannot establish chromosome completeness: provider assembly {} differs from {}.'
                               .format(data.get('assembly_name'), assembly))
        required = {str(region['name']).upper() for region in data.get('top_level_region', [])
                    if region.get('coord_system') == 'chromosome'
                    and re.fullmatch(self.CHROMOSOME_NAME, str(region.get('name', '')), re.IGNORECASE)}
        if not required:
            raise RuntimeError('Cannot establish the expected chromosomes for {}.'.format(scientificName))
        missing = required - set(chromosomeFiles)
        if missing:
            raise RuntimeError('Missing chromosome VCFs for {}: {}'.format(
                scientificName, ', '.join(sorted(missing, key=self._naturalSortKey))))

    def _findVCFInRemoteDirectory(self, url, scientificName, assembly=None):
        """Select a complete VCF or a collection of chromosome VCFs."""
        candidates = self._remoteVCFCandidates(self._readRemoteDirectory(url), url)
        speciesName = scientificName.lower().replace(' ', '_')

        combined = [
            name for name in candidates
            if name.lower() == speciesName + self.VCF_GZ_SUFFIX
            or re.search(r'(?:^|[._-])(?:all|toplevel|whole_genome)[._-]', name.lower())
        ]
        if len(combined) == 1:
            return self._validateUrlComponent(combined[0], 'Ensembl VCF filename')
        if len(combined) > 1:
            raise RuntimeError('Multiple combined VCFs found for {}.'.format(scientificName))

        chromosomeFiles = self._chromosomeVCFs(candidates, speciesName)
        if not chromosomeFiles:
            raise RuntimeError('Cannot select a complete reference VCF for {} in {}.'.format(scientificName, url))
        self._checkChromosomeCompleteness(chromosomeFiles, speciesName, scientificName, assembly)
        return [self._validateUrlComponent(chromosomeFiles[chromosome], 'Ensembl VCF filename')
                for chromosome in sorted(chromosomeFiles, key=self._naturalSortKey)]

    # =====================================================================
    # NCBI dbSNP / EVA download
    # =====================================================================

    def _downloadNcbiVCFs(self, vcfInfo):
        """Download from NCBI dbSNP, using EVA for non-human Latest requests."""

        try:
            directoryHtml = self._readRemoteDirectory(self.NCBI_DBSNP_VCF_URL)

            availableFiles = set(re.findall(self.HREF_PATTERN, directoryHtml))

        except RuntimeError as error:
            self.warning(
                'Could not read the NCBI dbSNP VCF directory: {}. '
                'Trying EVA for the selected species.'.format(error)
            )
            availableFiles = set()

        for info in vcfInfo:
            if info.get('error'):
                continue

            try:
                assemblyRequest = str(info.get('assemblyRequest', 'Latest')).strip()

                isLatest = assemblyRequest.lower() == 'latest'

                isHuman = self._normaliseEvaName(info['scientificName']) == 'homosapiens'

                # NCBI no longer maintains non-human dbSNP VCF releases.
                # If the user requested Latest, let EVA choose the newest
                # assembly that EVA itself actually provides.
                if isLatest and not isHuman:
                    self.info(
                        'NCBI does not maintain a current dbSNP VCF for '
                        '{}. Selecting the latest assembly available in EVA.'
                        .format(
                            info['scientificName']
                        )
                    )

                    self._downloadEvaVCF(info)
                    continue

                accession = self._validateUrlComponent(info['accession'], 'NCBI accession')

                filename = '{}.gz'.format(accession)

                if filename in availableFiles:
                    self._downloadNcbiVCF(info, accession, filename, availableFiles)
                    continue

                self.info(
                    'NCBI dbSNP does not provide a VCF for {} '
                    '({}, {}). Trying EVA.'.format(
                        info['scientificName'],
                        info['assembly'],
                        accession
                    )
                )

                self._downloadEvaVCF(info)

            except (RuntimeError, ValueError, OSError, EOFError) as error:
                info['error'] = str(error)
                info['vcfFile'] = None
                info['indexFile'] = None

                self.warning(
                    'Could not download a reference VCF for {}: {}'
                    .format(
                        info['scientificName'],
                        error
                    )
                )
            finally:
                self._writeVCFInfo(vcfInfo)

    def _downloadNcbiVCF(self, info, accession, filename, availableFiles):
        """Download one VCF from the NCBI dbSNP latest release."""

        outputDir = self._getExtraPath(
            'ncbi_{}_{}'.format(self.safeName(info['scientificName']), accession)
        )

        self._downloadIndexedVCF(
            info, outputDir, self.NCBI_DBSNP_VCF_URL + filename,
            availableFiles=availableFiles, remoteFilename=filename
        )

        info['requestedSource'] = 'NCBI'
        info['source'] = 'NCBI'
        info['database'] = 'dbSNP'
        info['release'] = 'latest'

    # =====================================================================
    # EVA fallback
    # =====================================================================

    def _downloadEvaVCF(self, info):
        """Download the matching current-ID VCF from EVA."""

        filename, indexName, baseUrl, evaAssembly = (
            self._findEvaVCF(info)
        )

        outputDir = self._getExtraPath(
            'eva_{}_{}_release-{}'.format(
                self.safeName(info['scientificName']),
                self.safeName(evaAssembly),
                self.EVA_RELEASE
            )
        )

        self._downloadIndexedVCF(
            info, outputDir, baseUrl + filename,
            availableFiles={indexName} if indexName else set(), remoteFilename=filename
        )

        info['requestedSource'] = 'NCBI'
        info['source'] = 'EVA'
        info['database'] = 'European Variation Archive'
        info['release'] = self.EVA_RELEASE
        info['evaAssembly'] = evaAssembly

        self.info(
            'Using EVA release {} for {} ({}, EVA assembly directory {}).'
            .format(
                self.EVA_RELEASE,
                info['scientificName'],
                info['assembly'],
                evaAssembly
            )
        )

    def _findEvaVCF(self, info):
        """Find a suitable current-ID VCF in EVA.

        If the user requested ``Latest``, select the newest assembly among the
        assemblies that are actually present in EVA. For an explicit assembly
        request, require an exact accession or an NCBI-confirmed identical pair.
        """

        speciesDirectory = self._getEvaSpeciesDirectory(info['scientificName'])

        speciesUrl = (
            self.EVA_BASE_URL
            + speciesDirectory
            + '/'
        )

        html = self._readRemoteDirectory(speciesUrl)

        entries = re.findall(self.HREF_PATTERN, html)

        assemblyDirectories = [
            entry.rstrip('/')
            for entry in entries
            if entry.endswith('/') and (not entry.startswith('/')) and (not entry.startswith('?'))
        ]

        if not assemblyDirectories:
            raise RuntimeError(
                'EVA does not provide assembly directories for {} '
                'in release {}.'.format(
                    info['scientificName'],
                    self.EVA_RELEASE
                )
            )

        assemblyRequest = str(info.get('assemblyRequest', 'Latest')).strip()

        if assemblyRequest.lower() == 'latest':
            evaAssembly = self._getLatestEvaAssembly(speciesUrl, assemblyDirectories, info)
        else:
            evaAssembly = self._matchEvaAssemblyDirectory(assemblyDirectories, info)

        assemblyUrl = (
            speciesUrl
            + self._validateUrlComponent(evaAssembly, 'EVA assembly')
            + '/'
        )

        assemblyHtml = self._readRemoteDirectory(assemblyUrl)

        files = set(re.findall(self.HREF_PATTERN, assemblyHtml))

        accessions = None
        if assemblyRequest.lower() != 'latest':
            accessions = info.get('compatibleAccessions') or [info.get('accession')]
        filename = self._selectEvaCurrentVCF(files, accessions)
        if filename is None:
            raise RuntimeError('EVA has no current-ID VCF matching the requested assembly for {}.'.format(
                info['scientificName']
            ))

        indexName = next((filename + ext for ext in ('.tbi', '.csi')
                          if filename + ext in files), None)

        # The EVA VCF filename contains the assembly accession, e.g.
        # 9913_GCA_002263795.2_current_ids.vcf.gz.
        evaAccession = self._getEvaAccessionFromFilename(filename)
        if not evaAccession:
            raise RuntimeError('EVA filename does not identify a versioned assembly accession.')
        report = self._getNcbiAssemblyReport(evaAccession)
        info['taxonomyId'] = self.validateNcbiOrganism(info['scientificName'], report.get('organism') or {})

        info['assembly'] = evaAssembly

        if evaAccession:
            info['accession'] = evaAccession

        return (
            filename,
            indexName,
            assemblyUrl,
            evaAssembly
        )

    def _selectEvaCurrentVCF(self, files, accessions=None):
        candidates = sorted({name for name in files if name.endswith('_current_ids.vcf.gz')})
        if accessions:
            allowed = {str(accession).upper() for accession in accessions if accession}
            candidates = [name for name in candidates
                          if self._getEvaAccessionFromFilename(name) in allowed]
        if not candidates:
            return None
        if len(candidates) != 1:
            raise RuntimeError('EVA provides multiple current-ID VCFs; assembly selection is ambiguous.')
        return self._validateUrlComponent(candidates[0], 'EVA VCF filename')

    def _getEvaAssemblyCandidate(self, speciesUrl, directory):
        """Return the EVA VCF candidate for an assembly directory."""
        validatedDirectory = self._validateUrlComponent(directory, 'EVA assembly')

        assemblyUrl = speciesUrl + validatedDirectory + '/'

        assemblyHtml = self._readRemoteDirectory(assemblyUrl)

        files = set(re.findall(self.HREF_PATTERN, assemblyHtml))

        filename = self._selectEvaCurrentVCF(files)
        if filename is None:
            return None

        accession = self._getEvaAccessionFromFilename(filename)

        return {
            'directory': directory,
            'filename': filename,
            'accession': accession,
            'releaseDate': ''
        }

    def _setEvaCandidateReleaseDates(self, candidates):
        """Add NCBI release dates to EVA assembly candidates."""

        for candidate in candidates.values():
            accession = candidate.get('accession')

            if not accession:
                continue

            try:
                candidate['releaseDate'] = (
                    self._getNcbiAssemblyReleaseDate(accession)
                )
            except RuntimeError:
                candidate['releaseDate'] = ''

    def _getLatestEvaAssembly(self, speciesUrl, directories, info):
        """Return the newest assembly that actually has a VCF in EVA.

        EVA exposes several aliases for the same assembly (assembly names and
        GCA accessions). Each candidate directory is inspected and the
        accession embedded in its ``*_current_ids.vcf.gz`` filename is used to
        obtain the NCBI assembly release date. The newest dated assembly wins.

        If release dates cannot be resolved, the candidate with the highest
        versioned accession is used as a deterministic fallback.
        """

        candidates = {}

        for directory in directories:
            try:
                candidate = self._getEvaAssemblyCandidate(speciesUrl, directory)
            except (RuntimeError, ValueError):
                continue

            if not candidate:
                continue

            key = candidate['accession'] or directory

            # EVA can expose both an assembly-name directory and a GCA
            # directory pointing to the same VCF. Keep only one.
            if key not in candidates:
                candidates[key] = candidate

        if not candidates:
            raise RuntimeError(
                'EVA does not provide a current-ID VCF for {} '
                'in release {}.'.format(
                    info['scientificName'],
                    self.EVA_RELEASE
                )
            )

        self._setEvaCandidateReleaseDates(candidates)

        datedCandidates = [
            candidate
            for candidate in candidates.values()
            if candidate.get('releaseDate')
        ]

        if datedCandidates:
            selected = max(
                datedCandidates,
                key=lambda candidate: (
                    candidate['releaseDate'],
                    self._evaAccessionSortKey(candidate.get('accession'))
                )
            )
        else:
            selected = max(
                candidates.values(),
                key=lambda candidate: (
                    self._evaAccessionSortKey(candidate.get('accession')),
                    self._naturalSortKey(candidate['directory'])
                )
            )

        accession = selected.get('accession')
        releaseDate = selected.get('releaseDate')

        if accession and releaseDate:
            assemblyDetails = ' ({}, released {})'.format(accession, releaseDate)
        elif accession:
            assemblyDetails = ' ({})'.format(accession)
        else:
            assemblyDetails = ''

        self.info(
            'Latest EVA assembly selected for {}: {}{}.'
            .format(
                info['scientificName'],
                selected['directory'],
                assemblyDetails
            )
        )

        return selected['directory']

    @staticmethod
    def _getEvaAccessionFromFilename(filename):
        """Extract a versioned GCA/GCF accession from an EVA VCF filename."""

        match = re.search('((?:GCA|GCF)_\\d+\\.\\d+)', str(filename), re.IGNORECASE)

        return (
            match.group(1).upper() if match else None
        )

    def _getNcbiAssemblyReleaseDate(self, accession):
        """Return the NCBI release/submission date for one assembly."""
        report = self._getNcbiAssemblyReport(accession)
        assemblyInfo = report.get('assemblyInfo') or report.get('assembly_info') or {}
        return str(assemblyInfo.get('releaseDate') or assemblyInfo.get('release_date')
                   or assemblyInfo.get('submissionDate') or assemblyInfo.get('submission_date') or '')

    @staticmethod
    def _evaAccessionSortKey(accession):
        """Create a deterministic sortable key for a GCA/GCF accession."""

        match = re.fullmatch(
            r'(?:GCA|GCF)_(\d+)\.(\d+)',
            str(accession or '').strip(),
            re.IGNORECASE
        )

        if not match:
            return (0, 0)

        return (
            int(match.group(1)),
            int(match.group(2))
        )

    @staticmethod
    def _naturalSortKey(value):
        """Natural-sort strings containing numeric assembly versions."""

        return tuple(
            int(part) if part.isdigit() else part.lower()
            for part in re.split('(\\d+)', str(value))
        )

    def _getEvaSpeciesDirectory(self, scientificName):
        """Return the EVA by_species directory for a scientific name."""

        expected = self._normaliseEvaName(scientificName)

        expectedDirectory = scientificName.strip().lower().replace(' ', '_')

        expectedDirectory = self._validateUrlComponent(expectedDirectory, 'EVA species')

        directUrl = (
            self.EVA_BASE_URL
            + expectedDirectory
            + '/'
        )

        try:
            self._readRemoteDirectory(directUrl)
            return expectedDirectory

        except RuntimeError:
            pass

        html = self._readRemoteDirectory(self.EVA_BASE_URL)

        directories = [
            entry.rstrip('/')
            for entry in re.findall(self.HREF_PATTERN, html)
            if entry.endswith('/') and (not entry.startswith('/')) and (not entry.startswith('?'))
        ]

        for directory in directories:
            if self._normaliseEvaName(directory) == expected:
                return self._validateUrlComponent(directory, 'EVA species')

        raise RuntimeError(
            'Species {} was not found in EVA release {}.'.format(scientificName, self.EVA_RELEASE)
        )

    def _matchEvaAssemblyName(self, directories, assemblyName):
        """Match an EVA directory using the assembly name."""
        if (
                not assemblyName
                or str(assemblyName).lower() == 'latest'
                or self._isNcbiAssemblyAccession(assemblyName)
        ):
            return None

        normalisedName = self._normaliseEvaName(assemblyName)

        for directory in directories:
            if self._normaliseEvaName(directory) == normalisedName:
                return directory

        return None

    def _matchEvaExactAccession(self, directories, candidates):
        """Match an EVA directory using an exact NCBI accession."""
        for candidate in candidates:
            candidate = str(candidate).strip()

            for directory in directories:
                if directory.lower() == candidate.lower():
                    return directory

        return None

    def _matchEvaAssemblyDirectory(self, directories, info):
        """Prefer exact versioned accessions; verify name aliases against the VCF."""
        accessions = info.get('compatibleAccessions') or [info.get('accession')]
        directory = self._matchEvaExactAccession(directories, accessions)
        if directory:
            return directory
        directory = self._matchEvaAssemblyName(directories, info.get('assembly'))
        if directory:
            return directory
        raise RuntimeError('No EVA assembly matching {} ({}) was found for {}.'.format(
            info.get('assembly'), info.get('accession'), info['scientificName']
        ))

    @staticmethod
    def _isNcbiAssemblyAccession(value):
        """Return whether a value is a versioned GCF/GCA accession."""

        return bool(re.fullmatch('(?:GCF|GCA)_\\d+\\.\\d+', str(value).strip(), re.IGNORECASE))

    @staticmethod
    def _normaliseEvaName(value):
        """Normalise species/assembly names for EVA directory matching."""

        return re.sub('[^a-z0-9]+', '', str(value).lower())


    # =====================================================================
    # HTTP utilities
    # =====================================================================

    HTTP_TIMEOUT = 120
    DOWNLOAD_TIMEOUT = 300
    # Transient network errors (refused/reset connections, 5xx, 429) are retried.
    HTTP_ATTEMPTS = 4
    HTTP_RETRY_WAIT = 10

    HTTP_HEADERS = {
        'User-Agent': 'Scipion-Chem'
    }

    JSON_HEADERS = {
        'Accept': 'application/json',
        'User-Agent': 'Scipion-Chem'
    }

    @classmethod
    def _validateUrlComponent(cls, value, componentName):
        """Validate a value before using it in a remote URL."""

        value = str(value).strip()

        if not value:
            raise ValueError(cls.EMPTY_PARAMETER_ERROR.format(componentName))

        if value in ('.', '..') or not re.fullmatch(r'[A-Za-z0-9_.-]+', value):
            raise ValueError('Invalid {}: {}'.format(componentName, value))

        return value

    @classmethod
    def _validateRemoteUrl(cls, url):
        """Validate an HTTPS URL against the remote-host allowlist."""

        parsedUrl = urlparse(url)

        if parsedUrl.scheme != 'https':
            raise ValueError('Only HTTPS URLs are allowed.')

        if parsedUrl.hostname not in cls.ALLOWED_HOSTS:
            raise ValueError('Remote host is not allowed: {}'.format(parsedUrl.hostname))

        if parsedUrl.username or parsedUrl.password:
            raise ValueError('Credentials are not allowed in remote URLs.')

        if parsedUrl.port not in (None, 443):
            raise ValueError('Only the default HTTPS port is allowed.')

        pathParts = [part for part in parsedUrl.path.split('/') if part]

        if any((part in ('.', '..') for part in pathParts)):
            raise ValueError('Path traversal is not allowed in remote URLs.')

        return url

    @classmethod
    def _openRemoteRequest(cls, url, *, headers=None, method=None, timeout=None):
        """Open a validated request to an allowed remote server."""

        validatedUrl = cls._validateRemoteUrl(url)

        request = urllib.request.Request(
            validatedUrl,
            headers=headers or cls.HTTP_HEADERS,
            method=method
        )

        for attempt in range(1, cls.HTTP_ATTEMPTS + 1):
            try:
                return urllib.request.urlopen(  # NOSONAR
                    request,
                    timeout=timeout or cls.HTTP_TIMEOUT
                )
            except urllib.error.HTTPError as error:
                # Missing files (404) and other client errors are answers, not failures.
                if attempt == cls.HTTP_ATTEMPTS or (error.code < 500 and error.code != 429):
                    raise
            except (OSError, http.client.HTTPException):
                if attempt == cls.HTTP_ATTEMPTS:
                    raise
            time.sleep(cls.HTTP_RETRY_WAIT * attempt)


    def _downloadFile(self, url, outputFile):
        """Publish a download only after the transfer finishes."""
        if not self.overwrite.get() and self.isNonemptyFile(outputFile):
            return

        partialFile = outputFile + '.part'
        try:
            with self._openRemoteRequest(url, timeout=self.DOWNLOAD_TIMEOUT) as response:
                expectedSize = response.headers.get('Content-Length')
                with open(partialFile, 'wb') as output:
                    shutil.copyfileobj(response, output)
            if not self.isNonemptyFile(partialFile):
                raise RuntimeError('Downloaded file is empty: {}'.format(url))
            if expectedSize is not None and os.path.getsize(partialFile) != int(expectedSize):
                raise RuntimeError('Incomplete download: {}'.format(url))
            if outputFile.endswith(self.VCF_GZ_SUFFIX):
                self._validateVCFHeader(partialFile)
                self._removeLocalVCFIndexes(outputFile)
            os.replace(partialFile, outputFile)
        except (OSError, ValueError, EOFError, http.client.HTTPException) as error:
            raise RuntimeError('Could not download {}: {}'.format(url, error)) from error
        finally:
            if os.path.exists(partialFile):
                os.remove(partialFile)

    @classmethod
    def _validateVCFHeader(cls, filename):
        try:
            GATKPreparationMixin.readVCFContigs(filename, compressed=True)
        except (OSError, EOFError, UnicodeError, zlib.error) as error:
            raise RuntimeError('Invalid compressed VCF: {}'.format(filename)) from error
        assemblies = set()
        with gzip.open(filename, 'rt') as handle:
            if not handle.readline().startswith('##fileformat=VCFv'):
                raise RuntimeError('Downloaded file is not a VCF: {}'.format(filename))
            for line in handle:
                if line.startswith('##'):
                    assembly = cls._getVCFAssembly(line)
                    if assembly is not None:
                        assemblies.add(assembly)
                    continue
                columns = line.rstrip().split('\t')
                if columns[:8] == ['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO']:
                    return assemblies
                break
        raise RuntimeError('VCF column header is missing or invalid: {}'.format(filename))

    # Records whose REF is not made of explicit bases (e.g. Ensembl's '<W>')
    # are rejected by htsjdk/GATK; every other field is parsed by bcftools.
    INVALID_REF_EXPRESSION = 'REF~"[^ACGTNacgtn]"'
    MALFORMED_REASON = 'invalid REF; expected A/C/G/T/N bases'

    _bcftoolsPrefix = None

    @classmethod
    def _getBcftoolsPrefix(cls):
        """Call the environment binary directly: activating conda costs ~3 s per call."""
        if ProtDownloadVCF._bcftoolsPrefix is None:
            binary = Plugin.getEnvPath(RNASEQ_DIC, os.path.join('bin', 'bcftools'))
            ProtDownloadVCF._bcftoolsPrefix = (
                'exec ' + shlex.quote(binary) if os.access(binary, os.X_OK) else
                '{} && exec bcftools'.format(Plugin.getEnvActivationCommand(RNASEQ_DIC)))
        return ProtDownloadVCF._bcftoolsPrefix

    @classmethod
    def _runBcftools(cls, arguments, stdoutFile=None):
        """Run bcftools from the RNA-seq environment (also usable without a protocol)."""
        command = '{} {}'.format(cls._getBcftoolsPrefix(),
                                 ' '.join(shlex.quote(str(value)) for value in arguments))
        with (open(stdoutFile, 'w') if stdoutFile else open(os.devnull, 'w')) as output:
            result = subprocess.run(command, shell=True, executable='/bin/bash', env=Plugin.getEnviron(),
                                    stdout=output, stderr=subprocess.PIPE, text=True)
        if result.returncode != 0:
            errors = [line for line in result.stderr.splitlines() if line and not line.startswith('[W::')]
            raise RuntimeError(' '.join(errors[-3:]) or 'bcftools exited with code {}'.format(result.returncode))

    def _getThreads(self):
        threads = getattr(self, 'numberOfThreads', None)
        return max(1, threads.get()) if threads is not None and threads.get() else 1

    @classmethod
    def _findMalformedRecords(cls, filename, recordsFile, threads=1):
        """Single bcftools pass: parse every record and list those with an invalid REF.

        Truncated or unparsable files make bcftools fail. Returns the number of
        malformed records written (without header) to recordsFile.
        """
        try:
            cls._runBcftools(['view', '--threads', threads, '--no-header',
                              '--include', cls.INVALID_REF_EXPRESSION, filename], stdoutFile=recordsFile)
        except RuntimeError as error:
            raise RuntimeError('Invalid compressed VCF or unparsable record in {}: {}'.format(
                filename, error)) from error
        with open(recordsFile) as handle:
            return sum(1 for line in handle if line.strip())

    @classmethod
    def _validateVCFRecords(cls, filename, threads=1):
        """Check the header and all records with bcftools (C, multithreaded).

        Much faster than parsing in Python. Malformed records stop execution
        with their location; enable repair to exclude them instead.
        """
        assemblies = cls._validateVCFHeader(filename)
        recordsFile = filename + '.malformed.tmp'
        try:
            count = cls._findMalformedRecords(filename, recordsFile, threads)
            if count:
                with open(recordsFile) as handle:
                    columns = handle.readline().rstrip('\r\n').split('\t')
                raise RuntimeError(
                    'Malformed VCF {}: {} record(s) with an invalid REF, first at {} (ID={}, REF={!r}). '
                    'No records were filtered. Enable "Repair malformed records" to exclude them with '
                    'a report, or use a corrected source VCF.'.format(
                        filename, count, ':'.join(columns[:2]), columns[2] if len(columns) > 2 else '?',
                        columns[3] if len(columns) > 3 else '?'))
        finally:
            if os.path.exists(recordsFile):
                os.remove(recordsFile)
        return assemblies

    @staticmethod
    def _hasVCFRecords(filename):
        with gzip.open(filename, 'rt') as handle:
            return any(not line.startswith('#') for line in handle)

    def _repairVCF(self, filename):
        """Exclude malformed records with bcftools, keeping the original and a report.

        One pass detects malformed records; only if there are any, a second
        pass writes the filtered BGZF VCF together with its CSI index.
        """
        self._validateVCFHeader(filename)
        threads = self._getThreads()
        records = filename + '.malformed.tmp'
        temporary = filename + '.repair.tmp.vcf.gz'
        report = filename + '.excluded.tsv'
        temporaryReport = report + '.tmp'
        backup = filename + '.original'
        number = 1
        while os.path.exists(backup):
            backup = filename + '.original.{}'.format(number)
            number += 1
        try:
            excluded = self._findMalformedRecords(filename, records, threads)
            if not excluded:
                return False
            self._runBcftools(['view', '--threads', threads, '--exclude', self.INVALID_REF_EXPRESSION,
                               '--output-type', 'z', '--write-index=csi', '--output', temporary, filename])
            if not self._hasVCFRecords(temporary):
                raise RuntimeError('VCF repair would leave no valid records: {}'.format(filename))
            with open(records) as source, open(temporaryReport, 'w', newline='') as target:
                writer = csv.writer(target, delimiter='\t', lineterminator='\n')
                writer.writerow(['reason', 'original_record'])
                writer.writerows([self.MALFORMED_REASON, line.rstrip('\r\n')]
                                 for line in source if line.strip())
            if os.path.exists(report):
                shutil.copy2(report, backup + '.previous-exclusions.tsv')
            # Keep the source intact until the complete filtered file exists.
            os.replace(filename, backup)
            try:
                # Publish the audit marker before the repaired data. A failed
                # publication must not expose a filtered file as an original
                # eligible for reuse of the provider's unfiltered index.
                os.replace(temporaryReport, report)
                self._removeLocalVCFIndexes(filename)
                os.replace(temporary, filename)
                os.replace(temporary + '.csi', filename + '.csi')
            except OSError:
                os.replace(backup, filename)
                previousReport = backup + '.previous-exclusions.tsv'
                if os.path.exists(previousReport):
                    shutil.copy2(previousReport, report)
                elif os.path.exists(report):
                    os.remove(report)
                raise
            self.warning('Repaired VCF {}: excluded {} malformed records. '
                         'Original: {}. Report: {}. Alleles were not inferred or replaced.'
                         .format(filename, excluded, backup, report))
            return True
        finally:
            for path in (records, temporary, temporary + '.csi', temporaryReport):
                if os.path.exists(path):
                    os.remove(path)

    @staticmethod
    def _getVCFAssembly(line):
        match = re.search(r'(?:^|,)assembly=([^,>]+)', line)
        if match:
            return match.group(1).strip('"')
        if line.startswith('##assembly='):
            return line.partition('=')[2].strip()
        if line.startswith('##reference=') and '.dna.' in line:
            name = line.strip().rsplit('/', 1)[-1].split('.dna.', 1)[0]
            if '.' in name:
                return name.split('.', 1)[1]
        return None

    @classmethod
    def _readRemoteDirectory(cls, url):
        """Read an allowed remote directory."""

        try:
            with cls._openRemoteRequest(url) as response:
                return response.read().decode('utf-8')

        except (
                OSError,
                http.client.HTTPException,
                ValueError
        ) as error:
            raise RuntimeError('Cannot access remote directory: {}'.format(error)) from error

    @classmethod
    def _remoteFileExists(cls, url):
        """Return whether a remote file exists."""

        try:
            with cls._openRemoteRequest(url, method='HEAD'):
                return True

        except (
                OSError,
                http.client.HTTPException,
                ValueError
        ):
            return False

    @staticmethod
    def _isVCFIndex(path):
        if not path:
            return False
        signature = {'.tbi': b'TBI\x01', '.csi': b'CSI\x01'}.get(os.path.splitext(path)[1])
        return signature is not None and GATKPreparationMixin.hasIndexSignature(path, signature)

    def _removeLocalVCFIndexes(self, vcfFile):
        """Remove any existing local VCF indexes."""
        for extension in ('.tbi', '.csi'):
            indexPath = vcfFile + extension
            if os.path.isfile(indexPath):
                os.remove(indexPath)

    def _getLocalVCFIndex(self, vcfFile):
        """Reuse a non-empty index that is not older than the VCF."""
        validIndexes = []
        for extension in ('.tbi', '.csi'):
            indexPath = vcfFile + extension
            if not os.path.isfile(indexPath):
                continue
            if (self._isVCFIndex(indexPath)
                    and os.path.getmtime(indexPath) >= os.path.getmtime(vcfFile)):
                validIndexes.append(indexPath)
            else:
                os.remove(indexPath)
        return validIndexes[0] if validIndexes else None

    def _downloadVCFIndex(self, vcfFile, vcfUrl, remoteFilename, availableFiles=None):
        """Download a remote VCF index, if available."""
        for extension in ('.tbi', '.csi'):
            indexName = remoteFilename + extension
            indexUrl = vcfUrl + extension

            if availableFiles is not None:
                exists = indexName in availableFiles
            else:
                exists = self._remoteFileExists(indexUrl)

            if not exists:
                continue

            indexPath = vcfFile + extension

            try:
                self._downloadFile(indexUrl, indexPath)

                if self._isVCFIndex(indexPath):
                    return indexPath
                os.remove(indexPath)
                self.warning('Downloaded index has an invalid signature: {}'.format(indexUrl))

            except RuntimeError as error:
                self.warning(
                    'Could not download VCF index {}: {}. Trying another '
                    'index or generating one locally.'.format(indexUrl, error)
                )

        return None

    def _createLocalVCFIndex(self, vcfFile):
        """Create a CSI index locally using bcftools."""
        self.info('No remote VCF index available. Generating CSI index.')

        arguments = 'index -f -c --threads {} {}'.format(self._getThreads(), shlex.quote(vcfFile))

        try:
            Plugin.runCondaCommand(self, arguments, RNASEQ_DIC, 'bcftools')
        except Exception as error:
            raise RuntimeError(
                'Could not generate a VCF index for {}. Ensure bcftools '
                'is installed and the VCF is BGZF-compressed and sorted: {}'
                .format(vcfFile, error)
            ) from error

        indexPath = vcfFile + '.csi'

        if not self._isVCFIndex(indexPath):
            raise RuntimeError(
                'bcftools did not create the expected VCF index: {}'.format(indexPath)
            )

        return indexPath

    def _checkDeclaredAssembly(self, vcfFile, assembly):
        declaredAssemblies = self._validateVCFHeader(vcfFile)
        if assembly is None:
            return
        if declaredAssemblies and assembly not in declaredAssemblies:
            raise RuntimeError('VCF reference {} does not match the requested assembly {}.'.format(
                ', '.join(sorted(declaredAssemblies)), assembly))
        if not declaredAssemblies:
            self.warning('VCF header does not identify its assembly; compatibility with {} '
                         'could not be verified.'.format(assembly))

    def _checkOrRepairRecords(self, vcfFile):
        """Return True when malformed records were excluded from the VCF."""
        if hasattr(self, 'repairMalformedRecords') and self.repairMalformedRecords.get():
            return self._repairVCF(vcfFile)
        self._validateVCFRecords(vcfFile, self._getThreads())
        return False

    def _ensureVCFIndex(self, vcfFile, vcfUrl, availableFiles=None, remoteFilename=None, assembly=None):
        """Reuse/download a VCF index or create a CSI index locally.

        A remote TBI is preferred for compatibility with downstream tools.
        When the source has no index, bcftools creates a CSI index.
        """
        self._checkDeclaredAssembly(vcfFile, assembly)
        repaired = self._checkOrRepairRecords(vcfFile)
        # A provider index describes the unfiltered source and must never be
        # attached to a repaired file, including when resuming this protocol.
        if repaired or os.path.exists(vcfFile + '.excluded.tsv'):
            indexPath = self._getLocalVCFIndex(vcfFile)
            return indexPath or self._createLocalVCFIndex(vcfFile)

        if remoteFilename is None:
            remoteFilename = vcfUrl.rsplit('/', 1)[-1]

        if self.overwrite.get():
            self._removeLocalVCFIndexes(vcfFile)
        else:
            indexPath = self._getLocalVCFIndex(vcfFile)
            if indexPath is not None:
                return indexPath

        indexPath = self._downloadVCFIndex(vcfFile, vcfUrl, remoteFilename, availableFiles)

        if indexPath is not None:
            return indexPath

        return self._createLocalVCFIndex(vcfFile)

    # =====================================================================
    # JSON utilities
    # =====================================================================

    @classmethod
    def _requestJson(cls, url, description):
        try:
            with cls._openRemoteRequest(url, headers=cls.JSON_HEADERS) as response:
                return json.loads(response.read().decode('utf-8'))

        except (
            OSError,
            http.client.HTTPException,
            ValueError
        ) as error:
            raise RuntimeError('Could not retrieve {}: {}'.format(description, error)) from error


    # =====================================================================
    # Persistent VCF information
    # =====================================================================

    def _getVCFInfoFile(self):
        return self._getExtraPath('vcfs.json')

    def _writeVCFInfo(self, vcfInfo):
        filename = self._getVCFInfoFile()
        partialFile = filename + '.part'
        with open(partialFile, 'w') as outputFile:
            json.dump(vcfInfo, outputFile, indent=2, sort_keys=True)
        os.replace(partialFile, filename)

    def _readVCFInfo(self):
        with open(self._getVCFInfoFile()) as inputFile:
            return json.load(inputFile)

    # =====================================================================
    # Output
    # =====================================================================

    def createOutputStep(self):
        vcfsInfo = self._readVCFInfo()

        outputVCFs = SetOfVCFFiles().create(outputPath=self._getPath())

        outputVCFs.setObjLabel('Known variants VCFs')

        for info in vcfsInfo:
            if (info.get('error') or not self.isNonemptyFile(info.get('vcfFile'))
                    or not self.isNonemptyFile(info.get('indexFile'))):
                continue

            vcf = VCFFile(filename=info['vcfFile'])

            vcf.setScientificName(info['scientificName'])

            vcf.setAssembly(info['assembly'])

            vcf.setSource(info['source'])

            vcf.setDatabase(info['database'])

            vcf.setRelease(info['release'])

            vcf.setVariantType(info['variantType'])

            vcf.setIsCompressed(True)

            if info.get('indexFile'):
                vcf.setIndexFile(info['indexFile'])

            vcf.setObjLabel('{} ({})'.format(info['scientificName'], info['assembly']))

            outputVCFs.append(vcf)

        if outputVCFs.getSize() == 0:
            raise RuntimeError('No reference VCFs were downloaded. Check the species warnings.')

        self._defineOutputs(outputVCFs=outputVCFs)

    # =====================================================================
    # Validation
    # =====================================================================

    def _validateEnsemblParams(self, species, errors):
        assemblies = self.splitParameterValues(self.assemblies.get())

        releases = self.splitParameterValues(self.releases.get())

        self._validateParameterCount(assemblies, species, 'Assemblies', errors)

        self._validateParameterCount(releases, species, 'Ensembl releases', errors)

        for assembly in assemblies:
            try:
                self._validateUrlComponent(assembly, 'Ensembl assembly')
            except ValueError as error:
                errors.append(str(error))

        for release in releases:
            if release.lower() == 'latest':
                continue

            try:
                releaseValue = int(release)

                if releaseValue <= 0:
                    raise ValueError

            except ValueError:
                errors.append(
                    'Ensembl release must be "Latest" '
                    'or a positive integer: {}'.format(
                        release
                    )
                )

    def _validateNcbiParams(self, species, errors):
        assemblies = self.splitParameterValues(self.ncbiAssemblies.get())

        self._validateParameterCount(assemblies, species, 'NCBI assemblies', errors)

        accessionPattern = re.compile('^(GCF|GCA)_\\d+\\.\\d+$', re.IGNORECASE)

        for assembly in assemblies:
            if assembly.lower() == 'latest':
                continue

            if not accessionPattern.match(assembly):
                errors.append(
                    'NCBI assembly must be "Latest" or '
                    'a valid versioned GCF_/GCA_ accession: {}'
                    .format(
                        assembly
                    )
                )

    @classmethod
    def _validateParameterCount(cls, values, species, parameterName, errors):
        if not values:
            errors.append(cls.EMPTY_PARAMETER_ERROR.format(parameterName))
            return

        if species and len(values) not in (1, len(species)):
            errors.append(
                '{} must contain one value or '
                'one value per species.'.format(
                    parameterName
                )
            )

    def _validate(self):
        errors = []

        try:
            species = self._getSelectedSpecies()
        except ValueError as error:
            errors.append(str(error))
            species = []

        if self.source.get() == self.SOURCE_ENSEMBL:
            self._validateEnsemblParams(species, errors)
        else:
            self._validateNcbiParams(species, errors)

        return errors


    # =====================================================================
    # Summary
    # =====================================================================

    def _summary(self):
        summary = []
        if hasattr(self, 'outputVCFs'):
            summary.append('Downloaded VCF files: {}'.format(self.outputVCFs.getSize()))
            for vcf in self.outputVCFs:
                summary.append('{} ({}) - source: {} ({})'.format(
                    vcf.getScientificName(), vcf.getAssembly(), vcf.getSource(), vcf.getDatabase()
                ))
        else:
            summary.append('No VCF files have been downloaded.')
        try:
            vcfsInfo = self._readVCFInfo()
        except (OSError, ValueError):
            return summary
        skipped = [info for info in vcfsInfo if info.get('error')]
        summary.insert(0, 'Requested species: {}; successful: {}; failed: {}'.format(
            len(vcfsInfo), len(vcfsInfo) - len(skipped), len(skipped)))
        for info in vcfsInfo:
            if not info.get('error'):
                index = info.get('indexFile') or ''
                summary.append('{}: requested source {}; effective source {}; assembly {}; '
                               'requested release {}; effective release {}; index {}; reference compatibility not checked.'
                               .format(info.get('scientificName', 'unknown'), info.get('source', 'unknown'),
                                       info.get('database', 'unknown'), info.get('assembly', 'unknown'),
                                       info.get('requestedRelease', 'not recorded'), info.get('release') or 'not recorded',
                                       os.path.splitext(index)[1] or 'not available'))
        if skipped:
            summary.append('Skipped species: {}'.format(len(skipped)))
            summary.extend('{}: {}'.format(info['scientificName'], info['error']) for info in skipped)
        return summary

    # =====================================================================
    # Methods
    # =====================================================================

    def _methods(self):
        if not hasattr(self, 'outputVCFs'):
            return []

        sources = sorted({
            '{} ({})'.format(vcf.getSource(), vcf.getDatabase())
            for vcf in self.outputVCFs
        })

        return [
            '{} known-variant VCF file(s) were downloaded '
            'from {}.'.format(
                self.outputVCFs.getSize(),
                ', '.join(sources)
            )
        ]
