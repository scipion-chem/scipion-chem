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

import gzip
import hashlib
import json
import os
import re
import shutil
import shlex
import tempfile
import urllib.error
import urllib.request
import zipfile

from pwchem.utils.utilsSpecies import GenomicResourceMixin, COMMON_SPECIES, getProviderSpeciesName, parseCustomSpecies
from pwem.protocols import EMProtocol
from pyworkflow.protocol.params import BooleanParam, EnumParam, StringParam
from pwchem import Plugin
from pwchem.constants import RNASEQ_DIC
from pwchem.objects import Genome, SetOfGenomes
from pwchem.utils.utilsRNA import GATKPreparationMixin


PARTIAL_FILE_SUFFIX = '.part'
NOT_AVAILABLE = 'not available'
NOT_CHECKED = 'not checked'


class ProtDownloadGenomes(GenomicResourceMixin, EMProtocol):
    """
    Download reference genomes and genome annotations from Ensembl or NCBI.

    This protocol downloads one or more reference genomes together with
    their associated genome annotations and creates a ``SetOfGenomes``
    that can be used as input for downstream genomic and RNA-seq
    protocols.

    Two reference genome sources are supported:

    - Ensembl
    - NCBI

    The source is selected before defining the genomes to download. The
    available parameters for assembly and release selection depend on the
    selected source.

    Species can be selected from a predefined list of commonly used
    organisms or entered manually. Multiple genomes can be downloaded in
    a single protocol execution.

    The protocol always produces a ``SetOfGenomes``, even when only one
    reference genome is downloaded.


    ---------------------------------------------------------------------
    Genome source
    ---------------------------------------------------------------------

    Ensembl
        Reference genomes are downloaded from the Ensembl FTP server.
        When a species is not available in the main Ensembl collection,
        the protocol automatically searches the corresponding Ensembl
        Genomes divisions.

        The protocol resolves the requested Ensembl release and genome
        assembly before constructing the corresponding FASTA and GTF
        download URLs.

        Both the assembly and Ensembl release can be specified explicitly
        or resolved automatically using ``Latest``.

        Species are provided using their scientific names. The corresponding
        Ensembl species identifier is resolved automatically by the protocol.

    NCBI
        Reference genomes are downloaded using the NCBI Datasets command
        line interface.

        Genome assemblies are identified by their versioned NCBI Assembly
        accession, for example::

            GCF_000001405.40

        or::

            GCA_000001405.29

        When ``Latest`` is requested, the protocol queries the available
        assemblies for the selected taxon. RefSeq assemblies are preferred;
        if no exact RefSeq assembly is available, GenBank is used as a
        fallback. The assembly NCBI designates as the species reference
        genome (RefSeq category "reference genome", e.g. GRCh38 for human)
        is selected; otherwise the most recently released assembly.

        For that fallback, the release date is used. The
        submission date is used as a fallback when a release date is not
        available.

        The resolved accession is then used to download the genome data
        package.

        Species are provided using their scientific names and used directly
        as NCBI taxon queries.


    ---------------------------------------------------------------------
    Genome selection
    ---------------------------------------------------------------------

    Genomes can be selected using one of two modes:

    Common genomes
        Select one or more species from the predefined list of commonly
        used reference organisms.

        Currently supported common genomes include:

        - Homo sapiens
        - Mus musculus
        - Rattus norvegicus
        - Danio rerio
        - Drosophila melanogaster
        - Caenorhabditis elegans
        - Saccharomyces cerevisiae
        - Arabidopsis thaliana

        Common species information is shared across genomic protocols and
        includes provider-specific identifiers and the default reference
        assembly when available.

    Custom genomes
        Enter one or more species manually using their scientific names.

        Multiple species can be separated by semicolons or commas.

        For example::

            Bos taurus;Oryza sativa

        or::

            Bos taurus,Oryza sativa

        Provider-specific species identifiers are resolved automatically
        for Ensembl and NCBI.

        Duplicate species entries are automatically removed while
        preserving their original order.


    ---------------------------------------------------------------------
    Ensembl assembly selection
    ---------------------------------------------------------------------

    For Ensembl genomes, the ``assemblies`` parameter determines which
    genome assembly is downloaded.

    ``Latest``
        Automatically resolves the assembly.

        For genomes included in the common genome list, the predefined
        reference assembly is used.

        For custom genomes, the current assembly is obtained through the
        Ensembl REST API.

    Explicit assembly
        An assembly can be specified manually, for example::

            GRCh38

        When multiple genomes are selected, a single assembly value is
        applied to every genome.

        Alternatively, one assembly per genome can be provided::

            GRCh38;GRCm39


    ---------------------------------------------------------------------
    Ensembl release selection
    ---------------------------------------------------------------------

    The ``releases`` parameter determines the Ensembl release used for
    downloading the reference files.

    ``Latest``
        The most recent available Ensembl release is obtained through the
        Ensembl REST API.

    Explicit release
        A positive integer can be provided, for example::

            116

        A single release value can be applied to all selected genomes.

        Alternatively, one release can be specified per genome::

            116;116


    ---------------------------------------------------------------------
    NCBI assembly selection
    ---------------------------------------------------------------------

    For NCBI genomes, the ``ncbiAssemblies`` parameter determines the
    assembly to download.

    ``Latest``
        The protocol queries NCBI Datasets for assemblies matching each
        selected taxon exactly.

        RefSeq assemblies are preferred. If no exact RefSeq assembly is
        available for a taxon, GenBank assemblies are queried as a fallback.

        If several assemblies are returned, the NCBI-designated reference
        genome is selected (GRCh38 rather than T2T-CHM13 for human). If none
        is designated, the most recently released assembly is selected.
        Request an explicit accession (e.g. GCF_009914755.1) for alternative
        assemblies.

        The submission date is used as a fallback when a release date is
        not available.

        This resolution is performed independently for every selected
        species.

        The corresponding versioned NCBI Assembly accession is stored and
        subsequently used for downloading the genome.

    Explicit accession
        A specific versioned NCBI Assembly accession can be provided.

        Supported accession formats are::

            GCF_<accession>.<version>
            GCA_<accession>.<version>

        For example::

            GCF_000001405.40

        When multiple genomes are selected, a single value can be applied
        to every genome or one accession can be provided per genome::

            GCF_000001405.40;GCF_000001635.27


    ---------------------------------------------------------------------
    Genome FASTA
    ---------------------------------------------------------------------

    The genomic nucleotide sequence is always downloaded.

    For Ensembl, the protocol searches the corresponding release
    directory for a file ending in::

        .dna.toplevel.fa.gz

    If the species is not available in the main Ensembl collection, the
    protocol searches the appropriate Ensembl Genomes divisions using
    their current release tree.

    The downloaded file is automatically decompressed before being stored
    in the output ``Genome`` object.

    For NCBI, the genome FASTA is retrieved from the NCBI Datasets package
    corresponding to the resolved assembly accession.


    ---------------------------------------------------------------------
    Genome annotation
    ---------------------------------------------------------------------

    Genome annotations can optionally be downloaded using the
    ``downloadAnnotation`` parameter.

    When enabled:

    Ensembl
        The protocol downloads the GTF annotation associated with the
        selected Ensembl release or Ensembl Genomes collection.

    NCBI
        The protocol downloads the GTF annotation included in the NCBI
        genome data package when available.

        If NCBI does not provide a GTF annotation for the selected
        assembly, the reference genome is still created without an
        annotation file. Missing or empty GTF files are treated as unavailable;
        multiple matching annotation files are an error, not a missing annotation.

    FASTA and GTF are selected from the same Ensembl collection. Main
    Ensembl filenames must match the requested assembly and release; an
    unavailable assembly is not silently replaced by another one.

    The resulting GTF path is stored in the corresponding ``Genome``
    object.

    When annotation download is disabled, only the reference genome FASTA
    is downloaded.


    ---------------------------------------------------------------------
    Existing files and overwrite behaviour
    ---------------------------------------------------------------------

    By default, existing non-empty downloaded files are reused whenever possible.
    Ensembl data are decompressed to a temporary file and moved to the final
    path only after decompression succeeds. Files copied from NCBI packages
    are also published through temporary files. Failed transfers do not publish
    partial FASTA or GTF files. Existing files are not checksum-verified.

    If ``overwrite`` is enabled, existing NCBI files and intermediate
    package directories are removed and the requested genome files are
    downloaded again. A previous complete Ensembl file is replaced only after
    its replacement has been downloaded and decompressed successfully.

    This behaviour allows interrupted or previously completed protocol
    executions to avoid unnecessary downloads.


    ---------------------------------------------------------------------
    Input parameters
    ---------------------------------------------------------------------

    source : Enum
        Database used to obtain the reference genomes.

        Available values:

        - Ensembl
        - NCBI

    genomeSelection : Enum
        Method used to select species.

        Available values:

        - Common genomes
        - Custom genomes

    commonSpecies : str
        One or more species selected from the predefined common species
        list.

        The selected values are scientific species names.

        Only available when ``genomeSelection`` is set to
        ``Common genomes``.

    customSpecies : str
        One or more manually specified species using their scientific
        names.

        Multiple species can be separated by semicolons or commas.

        Examples::

            Bos taurus
            Bos taurus;Oryza sativa

        Only available when ``genomeSelection`` is set to
        ``Custom genomes``.

    assemblies : str
        Ensembl assembly or assemblies.

        Use ``Latest`` for automatic resolution or provide explicit
        assembly names.

        A single value is propagated to all selected genomes. Multiple
        values can be provided when one assembly is required per genome.

        Only available when the selected source is Ensembl.

    releases : str
        Ensembl release or releases.

        Use ``Latest`` for automatic resolution or provide positive
        integer release numbers.

        A single value is propagated to all selected genomes. Multiple
        values can be provided when one release is required per genome.

        Only available when the selected source is Ensembl.

    ncbiAssemblies : str
        NCBI assembly selection.

        Use ``Latest`` to select the most recently released assembly
        independently for each selected species. RefSeq is preferred,
        with GenBank used as a fallback when necessary.

        Alternatively, provide a versioned ``GCF_`` or ``GCA_`` accession.

        A single value is propagated to all selected genomes. Multiple
        values can be provided when one accession is required per genome.

        Only available when the selected source is NCBI.

    downloadAnnotation : bool
        If True, download the GTF genome annotation in addition to the
        genome FASTA when an annotation is available.

    overwrite : bool
        If True, download the genome files again instead of reusing them.
        Ensembl files are replaced after successful decompression; existing
        NCBI output directories are cleared before requesting a new package.


    ---------------------------------------------------------------------
    Output
    ---------------------------------------------------------------------

    referenceGenomes : SetOfGenomes
        Set containing all successfully downloaded reference genomes.

        A ``SetOfGenomes`` is always generated, independently of whether
        one or multiple genomes were selected.

        Each ``Genome`` object contains, when available:

        - Scientific name.
        - Genome assembly.
        - Data source.
        - Release or version identifier.
        - Genome FASTA file.
        - GTF annotation file.
        - Ensembl species identifier for Ensembl genomes.

        For Ensembl genomes, ``release`` corresponds to the Ensembl
        release number or the current Ensembl Genomes collection when the
        fallback is used.

        For NCBI genomes, ``release`` stores the resolved versioned NCBI
        Assembly accession.


    ---------------------------------------------------------------------
    Workflow
    ---------------------------------------------------------------------

    The protocol is executed in three main steps:

    1. Resolve genomes

       The selected scientific species names, assemblies and releases are
       interpreted and converted into source-specific genome metadata.

       Provider-specific species identifiers are resolved automatically.

       Each selected species is represented independently.

       For ``Latest`` selections, the corresponding remote database is
       queried to resolve the current release or assembly.

    2. Download genomes

       Genome FASTA files and, optionally, GTF annotations are downloaded
       independently for each selected species from Ensembl or NCBI.

       For Ensembl, species unavailable in the main collection are searched
       in the Ensembl Genomes divisions.

       Compressed Ensembl files are automatically decompressed.

       NCBI data packages are extracted and the relevant files are copied
       to the protocol output directory.

    3. Create output

       Downloaded genome metadata and file paths are converted into
       individual ``Genome`` objects and stored in the final
       ``SetOfGenomes``.

       Species that could not be resolved or downloaded are skipped and
       are not included in the output set. If no genome is available, the
       protocol raises an error instead of publishing an empty set.


    ---------------------------------------------------------------------
    Requirements
    ---------------------------------------------------------------------

    Ensembl downloads require:

    - Internet access to the Ensembl REST API.
    - Internet access to the Ensembl and Ensembl Genomes FTP servers.

    NCBI downloads require:

    - Internet access to NCBI.
    - NCBI Datasets CLI (``datasets``).

    Required command-line programs must be available through the RNA-seq
    environment configured by the Scipion-Chem plugin.


    ---------------------------------------------------------------------
    Notes
    ---------------------------------------------------------------------

    - Multiple genomes can be downloaded in a single protocol execution.

    - Species are specified using scientific names.

    - Species values can be separated by semicolons or commas.

    - Provider-specific species identifiers are resolved automatically
      for Ensembl and NCBI.

    - Duplicate species are removed while preserving their original order.

    - A single assembly or release parameter is automatically propagated
      to all selected genomes.

    - When multiple assembly or release values are provided, the number
      of values must match the number of selected genomes.

    - For NCBI ``Latest``, the NCBI reference genome (or, without one, the
      most recently released assembly) is resolved independently for each
      selected taxon, preferring RefSeq and using GenBank as a fallback.

    - NCBI assembly accessions must include their version number.

    - Genome information is persisted atomically in ``genomes.json``
      between protocol steps and after each attempted download. This lets
      the download step reuse previously completed species when resumed.

    - Each successfully downloaded species generates an independent
      ``Genome`` object.

    - Species that cannot be resolved or downloaded are skipped without
      aborting the complete multi-species protocol.

    - The protocol always returns a ``SetOfGenomes`` to provide a
      consistent output type for downstream Scipion protocols.
    """

    # ---------------------------------------------------------------------
    # Sources
    # ---------------------------------------------------------------------

    SOURCE_ENSEMBL = 0
    SOURCE_NCBI = 1
    SOURCE_CONDITION = 'source == %d'

    # ---------------------------------------------------------------------
    # Genome selection
    # ---------------------------------------------------------------------

    GENOME_COMMON = 0
    GENOME_CUSTOM = 1

    # ---------------------------------------------------------------------
    # Ensembl
    # ---------------------------------------------------------------------

    ENSEMBL_REST_DATA_URL = (
        'https://rest.ensembl.org/info/data'
        '?content-type=application/json'
    )

    ENSEMBL_REST_ASSEMBLY_URL = (
        'https://rest.ensembl.org/info/assembly/{}'
        '?content-type=application/json'
    )

    # Ensembl Genomes divisions are used as a fallback when a species is not
    # hosted in the main Ensembl FTP tree (for example, plant species).
    ENSEMBL_GENOMES_DIVISIONS = (
        'plants',
        'metazoa',
        'fungi',
        'protists',
        'bacteria',
    )

    SKIPPING_WARNING = 'Skipping {}: {}'

    _label = 'download genomes'

    # ---------------------------------------------------------------------
    # Parameters
    # ---------------------------------------------------------------------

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
                'Select the database used to download the reference '
                'genomes.'
            )
        )

        form.addSection(label='Genome selection')

        form.addParam(
            'genomeSelection',
            EnumParam,
            choices=[
                'Common genomes',
                'Custom genomes'
            ],
            default=self.GENOME_COMMON,
            label='Genome selection: ',
            help=(
                'Select genomes from the common species list or enter '
                'species manually.'
            )
        )

        form.addParam(
            'commonSpecies',
            StringParam,
            default='',
            condition='genomeSelection == %d' % self.GENOME_COMMON,
            label='Common species: ',
            help=(
                'Select one or more common species using the wizard.'
            )
        )

        form.addParam(
            'customSpecies',
            StringParam,
            default='',
            condition='genomeSelection == %d' % self.GENOME_CUSTOM,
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
            condition=self.SOURCE_CONDITION % self.SOURCE_ENSEMBL,
            label='Assemblies: ',
            help=(
                'Use "Latest" to resolve the current assembly for every '
                'selected species.\n\n'
                'A single value is applied to all genomes. Alternatively, '
                'provide one value per genome separated by semicolons.\n\n'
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
            condition=self.SOURCE_CONDITION % self.SOURCE_ENSEMBL,
            label='Ensembl releases: ',
            help=(
                'Use "Latest" to query the current Ensembl release.\n\n'
                'A single value is applied to all selected genomes. '
                'Alternatively, provide one release per genome separated '
                'by semicolons.\n\n'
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
            condition=self.SOURCE_CONDITION % self.SOURCE_NCBI,
            label='NCBI assemblies: ',
            help=(
                'Use "Latest" to download the current NCBI reference genome '
                '(RefSeq) of each selected species, e.g. GRCh38.p14 for human '
                'and GRCm39 for mouse. Without a designated reference, the '
                'most recently released assembly is used.\n\n'
                'Alternatively, provide a specific NCBI Assembly '
                'accession (GCF_ or GCA_).\n\n'
                'A single value is applied to every selected species or '
                'one value can be provided per genome.\n\n'
                'Examples:\n'
                'Latest\n'
                'GCF_000001405.40\n'
                'GCF_000001405.40;GCF_000001635.27'
            )
        )

        form.addSection(label='Download options')

        form.addParam(
            'downloadAnnotation',
            BooleanParam,
            default=True,
            label='Download annotation GTF: '
        )

        form.addParam('overwrite', BooleanParam, default=False, label='Overwrite existing files: ')

        form.addParallelSection(threads=1, mpi=0)

    # ---------------------------------------------------------------------
    # Steps
    # ---------------------------------------------------------------------

    def _insertAllSteps(self):
        self._insertFunctionStep(self.resolveGenomesStep)
        self._insertFunctionStep(self.downloadGenomesStep)
        self._insertFunctionStep(self.createOutputStep)

    # ---------------------------------------------------------------------
    # Resolve genomes
    # ---------------------------------------------------------------------

    def resolveGenomesStep(self):
        genomes = self._getSelectedGenomes()

        if self.source.get() == self.SOURCE_ENSEMBL:
            self._resolveEnsemblGenomes(genomes)
        else:
            self._resolveNcbiGenomes(genomes)

        self._writeGenomeInfo(genomes)

    # ---------------------------------------------------------------------
    # Species selection
    # ---------------------------------------------------------------------


    def _getSelectedSpecies(self):
        """Return selected species according to the selection mode."""

        if self.genomeSelection.get() == self.GENOME_COMMON:
            selected = self.splitParameterValues(self.commonSpecies.get())
        else:
            selected = parseCustomSpecies(self.customSpecies.get())

        if not selected:
            raise ValueError('At least one species must be selected.')

        return list(dict.fromkeys(selected))

    # ---------------------------------------------------------------------
    # Genome information
    # ---------------------------------------------------------------------

    def _getSelectedGenomes(self):
        species = self._getSelectedSpecies()

        if self.source.get() == self.SOURCE_ENSEMBL:
            return self._getSelectedEnsemblGenomes(species)

        return self._getSelectedNcbiGenomes(species)

    # ---------------------------------------------------------------------
    # Ensembl genome information
    # ---------------------------------------------------------------------

    def _getSelectedEnsemblGenomes(self, species):
        assemblies = self.expandParameterValues(self.assemblies.get(), len(species), 'assemblies')

        releases = self.expandParameterValues(self.releases.get(), len(species), 'releases')

        genomes = []

        for speciesName, assembly, release in zip(species, assemblies, releases):
            scientificName = speciesName.strip()

            ensemblName = getProviderSpeciesName(scientificName, 'ensembl')

            speciesInfo = COMMON_SPECIES.get(scientificName)

            defaultAssembly = speciesInfo.get('assembly') if speciesInfo else None

            genomes.append({
                'scientificName': scientificName,
                'ensemblName': ensemblName,
                'defaultAssembly': defaultAssembly,
                'assembly': assembly,
                'release': release,
                'source': 'Ensembl'
            })

        return genomes

    # ---------------------------------------------------------------------
    # NCBI genome information
    # ---------------------------------------------------------------------

    def _getSelectedNcbiGenomes(self, species):
        """Build NCBI genome information for the selected species."""

        assemblies = self.expandParameterValues(
            self.ncbiAssemblies.get(),
            len(species),
            'NCBI assemblies'
        )

        genomes = []

        for speciesName, assemblyRequest in zip(species, assemblies):
            scientificName = speciesName.strip()

            ncbiTaxon = getProviderSpeciesName(scientificName, 'ncbi')

            if assemblyRequest.lower() == 'latest':
                accession = None
            else:
                accession = assemblyRequest.upper()

            genomes.append({
                'scientificName': scientificName,
                'ncbiTaxon': ncbiTaxon,
                'assemblyRequest': assemblyRequest,
                'accession': accession,
                'assembly': 'Latest',
                'release': None,
                'source': 'NCBI'
            })

        return genomes

    # ---------------------------------------------------------------------
    # Parameter utilities
    # ---------------------------------------------------------------------


    # =====================================================================
    # Ensembl
    # =====================================================================

    def _resolveEnsemblGenomes(self, genomes):
        """Resolve Ensembl metadata independently for every selected species.

        A species that cannot be resolved is marked as skipped instead of
        aborting the complete multi-species protocol.
        """
        latestRelease = None

        for genomeInfo in genomes:
            try:
                releaseValue = genomeInfo['release']
                genomeInfo['releaseRequested'] = releaseValue

                if releaseValue.lower() == 'latest':
                    if latestRelease is None:
                        latestRelease = self.getLatestEnsemblRelease()
                    genomeInfo['release'] = str(latestRelease)

                genomeInfo['assembly'] = self._resolveAssembly(genomeInfo['assembly'], genomeInfo)
            except Exception as error:
                self._skipGenome(genomeInfo, error)


    def _resolveAssembly(self, assembly, genomeInfo):
        assembly = assembly.strip()

        if assembly.lower() != 'latest':
            return assembly

        name, _, division = self._findEnsemblFile(
            genomeInfo['release'], genomeInfo['ensemblName'], 'fasta', '.dna.toplevel.fa.gz')
        prefix = genomeInfo['ensemblName'] + '.'
        if not name.lower().startswith(prefix.lower()):
            raise RuntimeError('Cannot identify the assembly in Ensembl filename {}.'.format(name))
        genomeInfo['ensemblDivision'] = division or 'main'
        return name[len(prefix):-len('.dna.toplevel.fa.gz')]

    def _getLatestEnsemblAssembly(self, species):
        url = self.ENSEMBL_REST_ASSEMBLY_URL.format(species)

        data = self._requestJson(url, 'latest assembly for {}'.format(species))

        assembly = data.get('assembly_name')

        if not assembly:
            raise RuntimeError(
                'The Ensembl REST response does not contain '
                'an assembly name for {}.'.format(species)
            )

        return assembly

    def _getEnsemblLocations(self, release, species, folder, preferredDivision):
        subfolder = 'fasta/{}/dna/'.format(species) if folder == 'fasta' else 'gtf/{}/'.format(species)
        locations = []
        if preferredDivision in (None, 'main'):
            locations.append((
                None,
                'https://ftp.ensembl.org/pub/release-{}/{}'.format(release, subfolder)
            ))
            divisions = self.ENSEMBL_GENOMES_DIVISIONS if preferredDivision is None else ()
        else:
            divisions = (preferredDivision,)
        locations.extend(
            (division, 'https://ftp.ebi.ac.uk/ensemblgenomes/pub/release-{}/{}/{}'.format(release, division, subfolder))
            for division in divisions
        )
        return locations

    @staticmethod
    def _standardGtfCandidates(candidates, filenamePrefix, release, division):
        """Keep the standard annotation, excluding ab initio and other alternate sets."""
        candidates = [filename for filename in candidates
                      if re.fullmatch(r'\d+\.gtf\.gz', filename[len(filenamePrefix):])]
        if division is not None:
            return candidates
        # Main Ensembl names most species after the requested release, but
        # non-vertebrates (e.g. yeast, worm) keep the Ensembl Genomes number.
        exact = [filename for filename in candidates
                 if filename == '{}{}.gtf.gz'.format(filenamePrefix, release)]
        return exact or candidates

    def _findEnsemblFile(
            self,
            release,
            species,
            folder,
            suffix,
            preferredDivision=None, filenamePrefix=None):
        """Find an Ensembl file, falling back to Ensembl Genomes divisions.

        Main Ensembl and Ensembl Genomes have independent release series.
        A numeric release is used literally in the selected collection.
        """
        locations = self._getEnsemblLocations(release, species, folder, preferredDivision)

        errors = []

        for division, url in locations:
            request = urllib.request.Request(url, headers={'User-Agent': 'Scipion-Chem'})

            try:
                with urllib.request.urlopen(request, timeout=120) as response:
                    html = response.read().decode()
            except (urllib.error.URLError, TimeoutError) as error:
                errors.append('{}: {}'.format(url, error))
                continue

            matches = re.findall(r'href="([^"]+)"', html)

            candidates = sorted(
                filename for filename in matches
                if filename.endswith(suffix)
                and (filenamePrefix is None or filename.startswith(filenamePrefix))
            )

            if folder == 'gtf' and filenamePrefix:
                candidates = self._standardGtfCandidates(candidates, filenamePrefix, release, division)

            if not candidates:
                errors.append("{}: no file ending with '{}'".format(url, suffix))
                continue

            if len(candidates) > 1:
                raise RuntimeError('Ambiguous Ensembl files for {} at {}: {}'.format(
                    species, url, ', '.join(candidates)))

            return candidates[0], url, division

        raise RuntimeError(
            "No Ensembl file ending with '{}' was found for {}. Checked "
            "main Ensembl and Ensembl Genomes. Details: {}"
            .format(suffix, species, ' | '.join(errors))
        )

    def _buildEnsemblDownloadUrls(self, genomeInfo):
        release = self._validateEnsemblUrlComponent(genomeInfo['release'], 'release')
        species = self._validateEnsemblUrlComponent(genomeInfo['ensemblName'], 'species')

        self._validateEnsemblUrlComponent(genomeInfo['assembly'], 'assembly')

        fastaName, fastaDir, division = self._findEnsemblFile(
            release,
            species,
            'fasta',
            '.{}.dna.toplevel.fa.gz'.format(genomeInfo['assembly'])
        )
        fastaName = self._validateEnsemblUrlComponent(fastaName, 'FASTA filename')
        fastaUrl = fastaDir + fastaName

        genomeInfo['ensemblDivision'] = division or 'main'
        if division is not None and genomeInfo.get('releaseRequested', '').lower() == 'latest':
            raise RuntimeError('Latest Ensembl Genomes release cannot be inferred from the main Ensembl release; '
                               'specify the Ensembl Genomes release number.')

        gtfUrl = None
        if self.downloadAnnotation.get():
            gtfName, gtfDir, _ = self._findEnsemblFile(
                release,
                species,
                'gtf',
                '.gtf.gz',
                preferredDivision=division or 'main',
                filenamePrefix=fastaName[:-len('dna.toplevel.fa.gz')]
            )
            gtfName = self._validateEnsemblUrlComponent(gtfName, 'GTF filename')
            gtfUrl = gtfDir + gtfName
            genomeInfo['annotationRelease'] = gtfName[len(fastaName[:-len('dna.toplevel.fa.gz')]):].split('.')[0]

        genomeInfo['fastaUrl'] = fastaUrl
        genomeInfo['gtfUrl'] = gtfUrl
        return fastaUrl, gtfUrl

    # =====================================================================
    # NCBI
    # =====================================================================

    def _resolveNcbiGenomes(self, genomes):
        """Resolve NCBI assemblies independently for every selected species."""
        for genomeInfo in genomes:
            if genomeInfo.get('accession') is not None:
                continue
            try:
                genomeInfo['accession'] = self._getNcbiReferenceAccession(genomeInfo['ncbiTaxon'])
            except Exception as error:
                self._skipGenome(genomeInfo, error)


    def _getNcbiReferenceAccession(self, taxon):
        """Return the NCBI reference assembly for a taxon (latest if none is designated).

        RefSeq is preferred. If no exact RefSeq assembly exists, GenBank is
        queried so species represented only by a GCA accession are supported.
        """
        allReports = []

        for source in ('RefSeq', 'GenBank'):
            outputFile = self._getTmpPath(
                '{}_{}_ncbi_summary.jsonl'.format(self.safeName(taxon), source.lower())
            )

            if os.path.exists(outputFile):
                os.remove(outputFile)

            arguments = (
                'summary genome taxon {} '
                '--assembly-source {} '
                '--tax-exact-match '
                '--as-json-lines '
                '> {}'
            ).format(shlex.quote(taxon), source, shlex.quote(outputFile))

            try:
                Plugin.runCondaCommand(self, arguments, RNASEQ_DIC, 'datasets')
            except Exception as error:
                raise RuntimeError('NCBI {} lookup failed for {}: {}'.format(source, taxon, error)) from error

            reports = self.readJsonLines(outputFile)
            reports = [report for report in reports
                       if re.fullmatch(r'GC[AF]_\d+\.\d+', self.getNcbiAccession(report))
                       and self.isCurrentNcbiAssembly(report)]

            if reports:
                allReports = reports
                break

        if not allReports:
            raise RuntimeError(
                'NCBI does not provide an exact RefSeq or GenBank assembly '
                'for {}.'.format(taxon)
            )

        accession = self.getNcbiAccession(self.selectNcbiAssembly(allReports))

        if not accession:
            raise RuntimeError(
                'The latest NCBI genome assembly for {} does not contain '
                'an assembly accession.'.format(taxon)
            )

        return accession

    # ---------------------------------------------------------------------
    # Download
    # ---------------------------------------------------------------------

    def _skipGenome(self, genomeInfo, error):
        genomeInfo['skipReason'] = str(error)
        genomeInfo.pop('fastaFile', None)
        genomeInfo.pop('gtfFile', None)
        self.warning(self.SKIPPING_WARNING.format(genomeInfo['scientificName'], error))

    def downloadGenomesStep(self):
        genomes = self._readGenomeInfo()

        if self.source.get() == self.SOURCE_ENSEMBL:
            self._downloadEnsemblGenomes(genomes)
        else:
            self._downloadNcbiGenomes(genomes)

        self._writeGenomeInfo(genomes)

    # ---------------------------------------------------------------------
    # Ensembl download
    # ---------------------------------------------------------------------

    def _downloadEnsemblGenomes(self, genomes):
        for genomeInfo in genomes:
            if genomeInfo.get('skipReason'):
                continue

            try:
                # Resolve URLs before creating the final directory because a
                # fallback to Ensembl Genomes may update the release metadata.
                fastaUrl, gtfUrl = self._buildEnsemblDownloadUrls(genomeInfo)

                outputDir = self._getExtraPath(
                    '{}_{}_release-{}'.format(
                        genomeInfo['ensemblName'],
                        genomeInfo['assembly'],
                        genomeInfo['release']
                    )
                )
                os.makedirs(outputDir, exist_ok=True)

                fastaGz = os.path.join(outputDir, 'genome.fa.gz')
                fastaFile = os.path.join(outputDir, 'genome.fa')
                self._downloadAndUncompress(
                    url=fastaUrl,
                    compressedFile=fastaGz,
                    outputFile=fastaFile
                )
                genomeInfo['fastaFile'] = fastaFile
                genomeInfo['gtfFile'] = None

                if self.downloadAnnotation.get():
                    gtfGz = os.path.join(outputDir, 'annotation.gtf.gz')
                    gtfFile = os.path.join(outputDir, 'annotation.gtf')
                    self._downloadAndUncompress(
                        url=gtfUrl,
                        compressedFile=gtfGz,
                        outputFile=gtfFile,
                        validator=self._hasGtfRecords
                    )
                    genomeInfo['gtfFile'] = gtfFile

                genomeInfo.update(self._validateGenomeFiles(fastaFile, genomeInfo['gtfFile']))
                genomeInfo['annotationStatus'] = 'validated' if genomeInfo['gtfFile'] else 'not requested'

            except Exception as error:
                self._skipGenome(genomeInfo, error)
            self._writeGenomeInfo(genomes)

    # ---------------------------------------------------------------------
    # NCBI download
    # ---------------------------------------------------------------------
    def _canReuseNcbiDownload(self, genomeInfo):
        if self.overwrite.get() or not self.isNonemptyFile(genomeInfo.get('fastaFile')):
            return False
        return (not self.downloadAnnotation.get()
                or self.isNonemptyFile(genomeInfo.get('gtfFile'))
                or genomeInfo.get('annotationUnavailable', False))

    def _prepareNcbiDownloadPaths(self, outputDir, extractDir, zipFile):
        os.makedirs(outputDir, exist_ok=True)

        if os.path.exists(extractDir):
            shutil.rmtree(extractDir)

        if os.path.exists(zipFile):
            os.remove(zipFile)

    def _getNcbiGenomesToDownload(self, genomes):
        return [
            genomeInfo
            for genomeInfo in genomes
            if not genomeInfo.get('skipReason')
            and genomeInfo.get('accession')
            and not self._canReuseNcbiDownload(genomeInfo)
        ]

    def _extractNcbiPackage(self, zipFile, extractDir):
        """Extract an NCBI dataset package."""
        try:
            with zipfile.ZipFile(zipFile, 'r') as archive:
                root = os.path.realpath(extractDir)
                for entry in archive.infolist():
                    destination = os.path.realpath(os.path.join(root, entry.filename))
                    if os.path.commonpath((root, destination)) != root or (entry.external_attr >> 16) & 0o170000 == 0o120000:
                        raise RuntimeError('Unsafe NCBI package entry: {}'.format(entry.filename))
                archive.extractall(extractDir)
        except zipfile.BadZipFile as error:
            raise RuntimeError('Invalid NCBI data package: {}'.format(error))

    def _downloadNcbiGenomes(self, genomes):
        for genomeInfo in self._getNcbiGenomesToDownload(genomes):
            try:
                self._downloadNcbiGenome(genomeInfo)
            except Exception as error:
                self._skipGenome(genomeInfo, error)
            self._writeGenomeInfo(genomes)

    def _downloadNcbiGenome(self, genomeInfo):
        queryName = genomeInfo['accession']

        outputDir = self._getExtraPath(
            'ncbi_{}_{}'.format(
                self.safeName(genomeInfo['scientificName']),
                self.safeName(queryName)
            )
        )

        parent = os.path.dirname(outputDir)
        os.makedirs(parent, exist_ok=True)
        workDir = tempfile.mkdtemp(prefix='.ncbi-stage-', dir=parent)
        backup = None
        try:
            self._downloadNcbiGenomeStaged(genomeInfo, workDir)
            if os.path.exists(outputDir):
                backup = tempfile.mkdtemp(prefix='.ncbi-backup-', dir=parent)
                os.rmdir(backup)
                os.replace(outputDir, backup)
            try:
                os.replace(workDir, outputDir)
                workDir = None
            except OSError:
                if backup:
                    os.replace(backup, outputDir)
                    backup = None
                raise
            for key in ('fastaFile', 'gtfFile'):
                if genomeInfo.get(key):
                    genomeInfo[key] = os.path.join(outputDir, os.path.basename(genomeInfo[key]))
        finally:
            if workDir:
                shutil.rmtree(workDir, ignore_errors=True)
            if backup:
                shutil.rmtree(backup, ignore_errors=True)

    @staticmethod
    def _checkNcbiReportAccession(report, requestedAccession):
        """Return the accession and assembly name of a current NCBI assembly report."""
        accession = report.get('accession') or report.get('currentAccession')
        if not accession:
            raise RuntimeError('NCBI assembly report does not contain an assembly accession.')
        if accession != requestedAccession:
            raise RuntimeError('NCBI returned {} instead of the requested {}.'.format(
                accession, requestedAccession))
        assemblyInfo = report.get('assemblyInfo', {})
        status = str(assemblyInfo.get('assemblyStatus', '')).lower()
        if status in ('suppressed', 'retired'):
            raise RuntimeError('NCBI assembly {} is {}.'.format(accession, status))
        return accession, assemblyInfo.get('assemblyName') or accession

    def _annotationStatus(self, gtfFile):
        if gtfFile:
            return 'validated'
        return 'unavailable' if self.downloadAnnotation.get() else 'not requested'

    def _copyNcbiAnnotation(self, extractDir, outputDir, accession, scientificName):
        """Copy the package GTF when requested and available; return its path or None."""
        if not self.downloadAnnotation.get():
            return None
        gtfSource = self._findNcbiPackageFile(extractDir, ('.gtf',), 'GTF annotation', required=False)
        if not gtfSource:
            self.warning('NCBI does not provide a GTF annotation for {} ({}). '
                         'The reference genome will be created without annotation.'
                         .format(scientificName, accession))
            return None
        gtfFile = os.path.join(outputDir, '{}_genomic.gtf'.format(accession))
        self._copyPackageFile(gtfSource, gtfFile)
        return gtfFile

    def _downloadNcbiGenomeStaged(self, genomeInfo, outputDir):

        zipFile = os.path.join(outputDir, 'ncbi_dataset.zip')

        extractDir = os.path.join(outputDir, 'package')

        self._prepareNcbiDownloadPaths(outputDir, extractDir, zipFile)

        includeFiles = 'genome,gtf' if self.downloadAnnotation.get() else 'genome'

        arguments = (
            'download genome accession {} '
            '--include {} '
            '--filename {} '
            '--no-progressbar'
        ).format(
            shlex.quote(genomeInfo['accession']),
            includeFiles,
            shlex.quote(zipFile)
        )

        self._runNcbiDownload(arguments, zipFile, retries=3)

        self._extractNcbiPackage(zipFile, extractDir)

        reportFile = os.path.join(extractDir, 'ncbi_dataset', 'data', 'assembly_data_report.jsonl')

        report = self._readNcbiAssemblyReport(reportFile)

        accession, assemblyName = self._checkNcbiReportAccession(report, genomeInfo['accession'])

        organismInfo = report.get('organism', {})
        genomeInfo['taxonomyId'] = self.validateNcbiOrganism(genomeInfo['scientificName'], organismInfo)

        scientificName = organismInfo.get('organismName') or genomeInfo['scientificName']

        annotationInfo = report.get('annotationInfo', {})

        fastaSource = self._findNcbiPackageFile(extractDir, ('.fna',), 'genome FASTA')

        fastaFile = os.path.join(outputDir, '{}_genomic.fna'.format(accession))

        self._copyPackageFile(fastaSource, fastaFile)

        gtfFile = self._copyNcbiAnnotation(extractDir, outputDir, accession, scientificName)

        genomeInfo.update(self._validateGenomeFiles(fastaFile, gtfFile))
        genomeInfo['annotationStatus'] = self._annotationStatus(gtfFile)

        genomeInfo['providerScientificName'] = scientificName
        genomeInfo['accession'] = accession
        genomeInfo['assembly'] = assemblyName

        # NCBI accession acts as the versioned genome identifier.
        genomeInfo['release'] = accession

        genomeInfo['annotationRelease'] = (
            annotationInfo.get('name')
        )

        genomeInfo['fastaFile'] = fastaFile
        genomeInfo['gtfFile'] = gtfFile
        genomeInfo['annotationUnavailable'] = self.downloadAnnotation.get() and gtfFile is None

        # Package is no longer required once files and metadata have
        # been copied.
        shutil.rmtree(extractDir, ignore_errors=True)

        if os.path.exists(zipFile):
            os.remove(zipFile)


    # ---------------------------------------------------------------------
    # NCBI package utilities
    # ---------------------------------------------------------------------

    @staticmethod
    def _copyPackageFile(source, target):
        partialFile = target + PARTIAL_FILE_SUFFIX
        try:
            shutil.copy2(source, partialFile)
            os.replace(partialFile, target)
        finally:
            if os.path.exists(partialFile):
                os.remove(partialFile)

    FASTA_BASES = b'ACGTRYSWKMBDHVN'

    @staticmethod
    def _fastaRecordName(line, lengths):
        fields = line[1:].split()
        if not fields:
            raise RuntimeError('Empty FASTA identifier.')
        name = fields[0].decode('utf-8')
        if name in lengths:
            raise RuntimeError('Duplicate FASTA identifier: {}'.format(name))
        return name

    @staticmethod
    def _storeFastaRecord(lengths, name, length):
        if name is None:
            return
        if not length:
            raise RuntimeError('Empty FASTA sequence: {}'.format(name))
        lengths[name] = length

    @classmethod
    def _validateFasta(cls, fastaFile):
        """Return sequence lengths and the SHA-256 digest of a FASTA file."""
        lengths, name, length = {}, None, 0
        validBases = cls.FASTA_BASES
        fastaDigest = hashlib.sha256()
        with open(fastaFile, 'rb') as handle:
            for line in handle:
                fastaDigest.update(line)
                if line.startswith(b'>'):
                    cls._storeFastaRecord(lengths, name, length)
                    name, length = cls._fastaRecordName(line, lengths), 0
                elif line.strip():
                    sequence = b''.join(line.split()).upper()
                    # translate() removes valid bases: anything left is invalid.
                    if name is None or sequence.translate(None, validBases):
                        raise RuntimeError('Invalid FASTA sequence data in {}.'.format(fastaFile))
                    length += len(sequence)
        if name is None or not length:
            raise RuntimeError('FASTA contains no complete sequences: {}'.format(fastaFile))
        lengths[name] = length
        return lengths, fastaDigest.hexdigest()

    @staticmethod
    def _gtfRecordSequence(line, number, lengths):
        """Validate one GTF record; return its sequence name and whether it is in the FASTA."""
        fields = line.decode('utf-8').rstrip('\r\n').split('\t')
        if len(fields) != 9:
            raise RuntimeError('Invalid GTF columns at line {}.'.format(number))
        if fields[6] not in ('+', '-', '.', '?') or fields[7] not in ('.', '0', '1', '2'):
            raise RuntimeError('Invalid GTF strand or frame at line {}.'.format(number))
        try:
            start, end = int(fields[3]), int(fields[4])
        except ValueError as error:
            raise RuntimeError('Invalid GTF coordinates at line {}.'.format(number)) from error
        if start < 1 or end < start:
            raise RuntimeError('Invalid GTF coordinates at line {}.'.format(number))
        if fields[0] in lengths and end > lengths[fields[0]]:
            raise RuntimeError('GTF line {} exceeds FASTA sequence {}.'.format(number, fields[0]))
        return fields[0], fields[0] in lengths

    @classmethod
    def _validateGtf(cls, gtfFile, lengths):
        """Return the GTF SHA-256 digest and the number of sequences absent from the FASTA."""
        digest = hashlib.sha256()
        shared, extra, records = set(), set(), 0
        with open(gtfFile, 'rb') as handle:
            for number, line in enumerate(handle, 1):
                digest.update(line)
                if not line.strip() or line.startswith(b'#'):
                    continue
                sequence, known = cls._gtfRecordSequence(line, number, lengths)
                (shared if known else extra).add(sequence)
                records += 1
        if not records or not shared:
            raise RuntimeError('GTF has no records on FASTA sequences.')
        return digest.hexdigest(), len(extra)

    @classmethod
    def _validateGenomeFiles(cls, fastaFile, gtfFile=None):
        """Stream reference validation and compute SHA-256 without loading sequences."""
        lengths, fastaDigest = cls._validateFasta(fastaFile)
        result = {'sequenceCount': len(lengths), 'genomeLength': sum(lengths.values()),
                  'fastaChecksum': 'sha256:' + fastaDigest,
                  'validationStatus': 'FASTA validated; annotation not checked'}
        if gtfFile:
            gtfDigest, extra = cls._validateGtf(gtfFile, lengths)
            result.update(gtfChecksum='sha256:' + gtfDigest,
                          validationStatus='WARNING: GTF contains {} unmatched sequence identifiers'.format(extra)
                          if extra else 'FASTA and GTF validated')
        return result

    @classmethod
    def _readNcbiAssemblyReport(cls, reportFile):
        reports = cls.readJsonLines(reportFile)
        if not reports:
            raise RuntimeError('NCBI assembly report is missing or empty: {}'.format(reportFile))
        if len(reports) != 1:
            raise RuntimeError('NCBI package must contain exactly one assembly report.')
        return reports[0]

    @staticmethod
    def _findNcbiPackageFile(rootDir, extensions, description, required=True):
        candidates = []

        for root, _, files in os.walk(rootDir):
            for filename in files:
                if filename.endswith(extensions) and os.path.getsize(os.path.join(root, filename)) > 0:
                    candidates.append(os.path.join(root, filename))

        if not candidates and not required:
            return None

        if not candidates:
            raise RuntimeError('NCBI package does not contain {}.'.format(description))

        if len(candidates) > 1:
            raise RuntimeError(
                'NCBI package contains multiple files matching {}: {}'
                .format(
                    description,
                    ', '.join(candidates)
                )
            )

        return candidates[0]

    def _runNcbiDownload(self, arguments, zipFile, retries=3):
        """Run an NCBI Datasets download command with retries."""

        lastError = None

        for attempt in range(1, retries + 1):
            if os.path.exists(zipFile):
                os.remove(zipFile)

            try:
                Plugin.runCondaCommand(self, arguments, RNASEQ_DIC, 'datasets')

                if not self.isNonemptyFile(zipFile) or not zipfile.is_zipfile(zipFile):
                    raise RuntimeError(
                        'NCBI Datasets did not generate a valid archive: {}'.format(zipFile)
                    )

                return

            except Exception as error:
                lastError = error

                if os.path.exists(zipFile):
                    os.remove(zipFile)

                self.warning(
                    'NCBI download attempt {}/{} failed: {}'.format(attempt, retries, error)
                )

        raise RuntimeError('NCBI download failed after {} attempts: {}'.format(retries, lastError))

    # =====================================================================
    # Common download utilities
    # =====================================================================
    @staticmethod
    def _validateEnsemblUrlComponent(value, name):
        value = str(value)

        if value in ('.', '..') or not re.fullmatch(r'[A-Za-z0-9_.-]+', value):
            raise RuntimeError('Invalid Ensembl {}: {}'.format(name, value))

        return value


    @staticmethod
    def _hasGtfRecords(path):
        with open(path) as handle:
            return any(line.strip() and not line.startswith('#') and len(line.rstrip('\r\n').split('\t')) == 9
                       for line in handle)

    def _downloadAndUncompress(self, url, compressedFile, outputFile, validator=None):
        if (not self.overwrite.get() and self.isNonemptyFile(outputFile)
                and (validator is None or validator(outputFile))):
            return

        partialFile = outputFile + PARTIAL_FILE_SUFFIX
        request = urllib.request.Request(url, headers={'User-Agent': 'Scipion-Chem'})
        try:
            with urllib.request.urlopen(request, timeout=120) as response, open(compressedFile, 'wb') as output:
                shutil.copyfileobj(response, output)
            with gzip.open(compressedFile, 'rb') as inputFile, open(partialFile, 'wb') as output:
                shutil.copyfileobj(inputFile, output)
            if not self.isNonemptyFile(partialFile):
                raise RuntimeError('Downloaded file is empty: {}'.format(url))
            if validator is not None and not validator(partialFile):
                raise RuntimeError('Downloaded annotation contains no valid GTF records: {}'.format(url))
            os.replace(partialFile, outputFile)
        except (OSError, EOFError) as error:
            raise RuntimeError('Could not download or decompress {}: {}'.format(url, error)) from error
        finally:
            for path in (compressedFile, partialFile):
                if os.path.exists(path):
                    os.remove(path)

    # ---------------------------------------------------------------------
    # Generic utilities
    # ---------------------------------------------------------------------


    @staticmethod
    def _requestJson(url, description):
        request = urllib.request.Request(
            url,
            headers={
                'Accept': 'application/json',
                'User-Agent': 'Scipion-Chem'
            }
        )

        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                return json.loads(response.read().decode('utf-8'))

        except (
            urllib.error.URLError,
            TimeoutError,
            json.JSONDecodeError
        ) as error:
            raise RuntimeError('Could not retrieve {}: {}'.format(description, error))

    # =====================================================================
    # Persistent genome information
    # =====================================================================

    def _getGenomeInfoFile(self):
        return self._getExtraPath('genomes.json')

    def _writeGenomeInfo(self, genomes):
        filename = self._getGenomeInfoFile()
        partialFile = filename + PARTIAL_FILE_SUFFIX
        with open(partialFile, 'w') as outputFile:
            json.dump(genomes, outputFile, indent=2, sort_keys=True)
        os.replace(partialFile, filename)

    def _readGenomeInfo(self):
        with open(self._getGenomeInfoFile()) as inputFile:
            return json.load(inputFile)

    # =====================================================================
    # Output
    # =====================================================================

    def createOutputStep(self):
        genomesInfo = self._readGenomeInfo()

        referenceGenomes = SetOfGenomes().create(outputPath=self._getPath())

        referenceGenomes.setObjLabel('Reference genomes')

        for genomeInfo in genomesInfo:
            if genomeInfo.get('skipReason') or not genomeInfo.get('fastaFile'):
                continue
            fastaFile = self._findDownloadedFile(genomeInfo['fastaFile'])
            if fastaFile is None or not self.isNonemptyFile(fastaFile):
                continue
            gtfFile = self._findDownloadedFile(genomeInfo['gtfFile']) if genomeInfo.get('gtfFile') else None

            genome = self._createGenome(genomeInfo, fastaFile, gtfFile)
            referenceGenomes.append(genome)

        if referenceGenomes.getSize() == 0:
            raise RuntimeError('No reference genomes were downloaded. Check the skipped species warnings.')

        self._defineOutputs(referenceGenomes=referenceGenomes)

    def _createGenome(self, genomeInfo, fastaFile, gtfFile):
        genome = Genome()

        genome.setScientificName(genomeInfo['scientificName'])

        if genomeInfo['source'] == 'Ensembl':
            genome.setEnsemblSpecies(genomeInfo['ensemblName'])

        genome.setAssembly(genomeInfo['assembly'])

        genome.setSource(genomeInfo['source'])

        genome.setRelease(genomeInfo['release'])

        for key, setter in (('ensemblDivision', 'setCollection'), ('accession', 'setAssemblyAccession'),
                            ('annotationRelease', 'setAnnotationRelease'), ('taxonomyId', 'setTaxonomyId'),
                            ('fastaUrl', 'setFastaUrl'), ('gtfUrl', 'setGtfUrl'),
                            ('fastaChecksum', 'setFastaChecksum'), ('gtfChecksum', 'setGtfChecksum'),
                            ('downloadDate', 'setDownloadDate'), ('sequenceCount', 'setSequenceCount'),
                            ('genomeLength', 'setGenomeLength'), ('annotationStatus', 'setAnnotationStatus'),
                            ('validationStatus', 'setValidationStatus')):
            if genomeInfo.get(key) is not None:
                getattr(genome, setter)(genomeInfo[key])

        genome.setFastaFile(fastaFile)
        self._createFastaIndex(fastaFile, genomeInfo)

        if self.isNonemptyFile(gtfFile):
            genome.setGtfFile(gtfFile)

        genome.setObjLabel(
            '{} ({})'.format(genomeInfo['scientificName'], genomeInfo['assembly'])
        )
        return genome

    def _findDownloadedFile(self, path):
        """Return the file of the protocol directory that path refers to.

        Paths recorded in genomes.json are only used to identify files found in
        the protocol directory, never directly in commands. Returns None when
        the file is missing or outside the protocol directory.
        """
        target = os.path.realpath(path)
        for root, _, files in os.walk(self._getExtraPath()):
            for name in files:
                candidate = os.path.join(root, name)
                if os.path.realpath(candidate) == target:
                    return os.path.abspath(candidate)
        return None

    def _createFastaIndex(self, fastaFile, genomeInfo):
        """Index the FASTA with samtools faidx, as Import genomes does, so that
        downstream protocols and viewers can reuse it. The index must agree with
        the sequence count and length measured during validation."""
        fastaIndex = fastaFile + '.fai'
        if not GATKPreparationMixin.isCurrentIndex(fastaIndex, fastaFile):
            if os.path.lexists(fastaIndex):
                os.remove(fastaIndex)
            Plugin.runCondaCommand(self, 'faidx ' + shlex.quote(fastaFile), RNASEQ_DIC, 'samtools')
        lengths = GATKPreparationMixin.readFastaIndex(fastaIndex)
        expected = (genomeInfo.get('sequenceCount'), genomeInfo.get('genomeLength'))
        if None not in expected and (len(lengths), sum(lengths.values())) != expected:
            raise RuntimeError('FASTA index does not match the validated sequence count and length: '
                               '{}'.format(fastaIndex))

    # =====================================================================
    # Validation
    # =====================================================================

    def _validate(self):
        errors = []

        try:
            genomes = self._getSelectedSpecies()

        except ValueError as error:
            errors.append(str(error))
            genomes = []

        if self.source.get() == self.SOURCE_ENSEMBL:
            self._validateEnsemblParameters(genomes, errors)

        else:
            self._validateNcbiParameters(genomes, errors)

        return errors

    # ---------------------------------------------------------------------
    # Ensembl validation
    # ---------------------------------------------------------------------

    def _validateEnsemblParameters(self, genomes, errors):
        assemblies = self.splitParameterValues(self.assemblies.get())

        if not assemblies:
            errors.append('Assemblies cannot be empty.')

        elif (
            genomes and len(assemblies) not in (1, len(genomes))
        ):
            errors.append(
                'Assemblies must contain one value or one value '
                'per genome.'
            )

        for assembly in assemblies:
            try:
                self._validateEnsemblUrlComponent(assembly, 'assembly')
            except RuntimeError as error:
                errors.append(str(error))

        releases = self.splitParameterValues(self.releases.get())

        if not releases:
            errors.append('Ensembl releases cannot be empty.')

        elif (
            genomes and len(releases) not in (1, len(genomes))
        ):
            errors.append(
                'Releases must contain one value or one value '
                'per genome.'
            )

        for release in releases:
            self._validateReleaseValue(release, 'Ensembl release', errors)

    # ---------------------------------------------------------------------
    # NCBI validation
    # ---------------------------------------------------------------------

    def _validateNcbiParameters(self, genomes, errors):
        assemblies = self.splitParameterValues(self.ncbiAssemblies.get())

        if not assemblies:
            errors.append('NCBI assemblies cannot be empty.')

            return

        if genomes and len(assemblies) not in (1, len(genomes)):
            errors.append(
                'NCBI assemblies must contain one value or '
                'one value per genome.'
            )

        accessionPattern = re.compile('^(GCF|GCA)_\\d+\\.\\d+$', re.IGNORECASE)

        for assembly in assemblies:
            if assembly.lower() == 'latest':
                continue

            if not accessionPattern.match(assembly):
                errors.append(
                    'NCBI assembly must be "Latest" or a valid '
                    'versioned GCF_/GCA_ accession: {}'
                    .format(assembly)
                )

    @staticmethod
    def _validateReleaseValue(release, name, errors):
        if release.lower() == 'latest':
            return

        try:
            value = int(release)

            if value <= 0:
                raise ValueError

        except ValueError:
            errors.append('{} must be "Latest" or a positive integer.'.format(name))

    # =====================================================================
    # Summary
    # =====================================================================

    @staticmethod
    def _formatGenomeLine(genome):
        sourceLabel = 'Ensembl release' if genome.getSource() == 'Ensembl' else 'NCBI accession'
        text = '{} ({}, {} {})'.format(genome.getScientificName(), genome.getAssembly(),
                                       sourceLabel, genome.getRelease())
        return text + ' + GTF' if genome.hasGtfFile() else text

    @staticmethod
    def _formatGenomeDetails(genomeInfo):
        length = genomeInfo.get('genomeLength')
        size = ('{:,} bp ({:.2f} Gb)'.format(length, length / 1e9)
                if isinstance(length, int) else NOT_CHECKED)
        details = ['accession {}'.format(genomeInfo.get('accession') or NOT_AVAILABLE),
                   'annotation release {}'.format(genomeInfo.get('annotationRelease') or NOT_AVAILABLE),
                   'size {}'.format(size),
                   'sequences {}'.format(genomeInfo.get('sequenceCount', NOT_CHECKED)),
                   'annotation {}'.format(genomeInfo.get('annotationStatus', NOT_CHECKED)),
                   'validation: {}'.format(genomeInfo.get('validationStatus', NOT_CHECKED))]
        if genomeInfo.get('ensemblDivision'):
            details.insert(0, 'Ensembl collection {}'.format(genomeInfo['ensemblDivision']))
        return '{}: {}'.format(genomeInfo.get('scientificName', 'unknown'), '; '.join(details))

    @staticmethod
    def _formatSkipped(genomeInfo):
        return str(genomeInfo.get('scientificName', 'Unknown species')) + ': ' + str(genomeInfo['skipReason'])

    def _summary(self):
        if hasattr(self, 'referenceGenomes'):
            summary = ['Downloaded reference genomes: {}'.format(self.referenceGenomes.getSize())]
            summary.extend(self._formatGenomeLine(genome) for genome in self.referenceGenomes)
        else:
            summary = ['No reference genomes have been downloaded.']

        try:
            genomesInfo = self._readGenomeInfo()
        except Exception:
            genomesInfo = []

        skipped = [genomeInfo for genomeInfo in genomesInfo if genomeInfo.get('skipReason')]
        if genomesInfo:
            summary.insert(0, 'Source: {}; requested: {}; skipped: {}'.format(
                'Ensembl' if self.source.get() == self.SOURCE_ENSEMBL else 'NCBI',
                len(genomesInfo), len(skipped)))
            summary.extend(self._formatGenomeDetails(genomeInfo) for genomeInfo in genomesInfo
                           if not genomeInfo.get('skipReason'))
        if skipped:
            summary.append('Skipped species: {}'.format(len(skipped)))
            summary.extend(self._formatSkipped(genomeInfo) for genomeInfo in skipped)
        return summary

    # =====================================================================
    # Methods
    # =====================================================================

    def _methods(self):
        if not hasattr(self, 'referenceGenomes'):
            return []

        source = 'Ensembl' if self.source.get() == self.SOURCE_ENSEMBL else 'NCBI'

        methods = [
            '{} reference genome(s) were downloaded from {}.'
            .format(
                self.referenceGenomes.getSize(),
                source
            )
        ]

        for genome in self.referenceGenomes:
            methods.append(
                '{} ({}, {})'.format(
                    genome.getScientificName(),
                    genome.getAssembly(),
                    genome.getRelease()
                )
            )

        return methods
