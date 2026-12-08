# **************************************************************************
# *
# * Authors:     Laura Pérez Liens (laura.perez@cnb.csic.es)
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
import json
import os
import re
import shlex
import tempfile


COMMON_SPECIES = {
    "Homo sapiens": {
        "ensembl": "homo_sapiens",
        "ncbi": "Homo sapiens",
        "assembly": "GRCh38",
    },
    "Mus musculus": {
        "ensembl": "mus_musculus",
        "ncbi": "Mus musculus",
        "assembly": "GRCm39",
    },
    "Rattus norvegicus": {
        "ensembl": "rattus_norvegicus",
        "ncbi": "Rattus norvegicus",
        "assembly": "mRatBN7.2",
    },
    "Danio rerio": {
        "ensembl": "danio_rerio",
        "ncbi": "Danio rerio",
        "assembly": "GRCz11",
    },
    "Drosophila melanogaster": {
        "ensembl": "drosophila_melanogaster",
        "ncbi": "Drosophila melanogaster",
        "assembly": "BDGP6.46",
    },
    "Caenorhabditis elegans": {
        "ensembl": "caenorhabditis_elegans",
        "ncbi": "Caenorhabditis elegans",
        "assembly": "WBcel235",
    },
    "Saccharomyces cerevisiae": {
        "ensembl": "saccharomyces_cerevisiae",
        "ncbi": "Saccharomyces cerevisiae",
        "assembly": "R64-1-1",
    },
    "Arabidopsis thaliana": {
        "ensembl": "arabidopsis_thaliana",
        "ncbi": "Arabidopsis thaliana",
        "assembly": "TAIR10",
    },
}

def getCommonSpecies():
    """Return the scientific names of the predefined common species.

    Returns
    -------
    list
        Scientific species names available as common genomic resources.
    """
    return list(COMMON_SPECIES.keys())

def getProviderSpeciesName(species, provider):
    """Return the species identifier expected by a genomic data provider.

    Parameters
    ----------
    species : str
        Scientific species name, for example ``"Homo sapiens"``.
    provider : str
        Genomic data provider. Currently supported values are
        ``"ensembl"`` and ``"ncbi"``.

    Returns
    -------
    str
        Species identifier expected by the selected provider.

    Notes
    -----
    If the species is not included in ``COMMON_SPECIES``, a generic
    conversion is used for Ensembl and the original scientific name is
    preserved for NCBI. This allows custom species to be used without
    requiring them to be predefined. Whitespace is normalized and common
    species names are recognized regardless of capitalization. Empty names
    and unsupported providers raise ValueError.
    """
    provider = (provider or '').strip().lower()
    species = ' '.join((species or '').split())
    if not species:
        raise ValueError('A scientific species name is required.')

    if provider not in ("ensembl", "ncbi"):
        raise ValueError(
            f"Unsupported genomic data provider: {provider}"
        )

    commonName = next((name for name in COMMON_SPECIES if name.casefold() == species.casefold()), None)
    speciesInfo = COMMON_SPECIES.get(commonName)

    if speciesInfo is not None:
        return speciesInfo[provider]

    if provider == "ensembl":
        return species.lower().replace(" ", "_")

    return species


def parseCustomSpecies(speciesText):
    """Parse a comma- or semicolon-separated list of custom species.

    Parameters
    ----------
    speciesText : str
        Species entered by the user, separated by commas or semicolons.
        For example::

            Homo sapiens;Mus musculus;Canis lupus familiaris

    Returns
    -------
    list
        Cleaned species names. Empty entries are ignored and duplicate
        species are removed case-insensitively while preserving their order.
        Repeated whitespace is collapsed and common species use their
        canonical scientific-name capitalization.
    """
    if not speciesText:
        return []

    commonNames = {name.casefold(): name for name in COMMON_SPECIES}
    selected = {}
    for item in re.split(r'[;,]', speciesText):
        name = ' '.join(item.split())
        if name:
            key = name.casefold()
            selected.setdefault(key, commonNames.get(key, name))
    return list(selected.values())


class GenomicResourceMixin:
    """Shared parameter and metadata helpers for genome/variant downloads.

    Protocols supply their Ensembl REST URL and their own _requestJson method
    so provider-specific network validation remains in place.
    """

    @staticmethod
    def splitParameterValues(value):
        return [item.strip() for item in re.split('[;,]', value or '') if item.strip()]

    @classmethod
    def expandParameterValues(cls, value, count, parameterName):
        values = cls.splitParameterValues(value)
        if not values:
            raise ValueError('{} cannot be empty.'.format(parameterName.capitalize()))
        if len(values) == 1:
            return values * count
        if len(values) != count:
            raise ValueError('The number of {} must be either 1 or equal to the number of species.'
                             .format(parameterName))
        return values

    def getLatestEnsemblRelease(self):
        data = self._requestJson(self.ENSEMBL_REST_DATA_URL, 'latest Ensembl release')
        releases = data.get('releases', [])
        if not releases:
            raise RuntimeError('The Ensembl REST response does not contain releases.')
        return max(int(release) for release in releases)

    def getNcbiTaxonomyIds(self, taxon, includeParents=False):
        """Resolve NCBI taxonomy identifiers using Datasets, including lineage when requested."""
        from pwchem import Plugin
        from pwchem.constants import RNASEQ_DIC
        taxon = str(taxon).strip()
        if not taxon or '\n' in taxon or '\x00' in taxon:
            raise RuntimeError('Invalid NCBI taxon: {!r}'.format(taxon))
        # The taxon is passed through --inputfile, never as a command argument.
        handle, queryFile = tempfile.mkstemp(prefix='taxonomy_', suffix='.txt', dir=self._getTmpPath())
        with os.fdopen(handle, 'w') as query:
            query.write(taxon + '\n')
        handle, output = tempfile.mkstemp(prefix='taxonomy_', suffix='.jsonl', dir=self._getTmpPath())
        os.close(handle)
        args = 'summary taxonomy taxon --inputfile {} {} --as-json-lines > {}'.format(
            shlex.quote(queryFile), '--parents' if includeParents else '', shlex.quote(output))
        try:
            Plugin.runCondaCommand(self, args, RNASEQ_DIC, 'datasets')
            records = self.readJsonLines(output)
            identifiers = set()
            for record in records:
                taxonomy = record.get('taxonomy') or {}
                # datasets CLI emits snake_case ('tax_id'); older/other outputs use 'taxId'
                taxid = taxonomy.get('tax_id', taxonomy.get('taxId'))
                if taxid is not None:
                    identifiers.add(str(taxid))
            if not identifiers:
                raise RuntimeError('No taxonomy identifier returned for {}.'.format(taxon))
            return identifiers
        finally:
            for path in (queryFile, output):
                if os.path.exists(path):
                    os.remove(path)

    def validateNcbiOrganism(self, requested, organism):
        """Require the requested taxon to be the assembly taxon or its ancestor."""
        taxid = organism.get('taxId') or organism.get('tax_id')
        if not taxid:
            raise RuntimeError('NCBI assembly report does not contain an organism taxonomy ID.')
        try:
            # The identifier comes from a downloaded report: accept only a positive integer.
            taxid = int(taxid)
        except (TypeError, ValueError) as error:
            raise RuntimeError('Invalid NCBI organism taxonomy ID: {!r}'.format(taxid)) from error
        if taxid <= 0:
            raise RuntimeError('Invalid NCBI organism taxonomy ID: {}'.format(taxid))
        requestedIds = self.getNcbiTaxonomyIds(requested)
        if len(requestedIds) != 1:
            raise RuntimeError('NCBI taxonomy query is ambiguous for {}.'.format(requested))
        if not requestedIds.intersection(self.getNcbiTaxonomyIds(taxid, includeParents=True)):
            raise RuntimeError('NCBI assembly organism taxid {} is incompatible with {}.'.format(taxid, requested))
        return str(taxid)

    @staticmethod
    def getNcbiValue(data, camelName, snakeName):
        """NCBI Datasets reports use camelCase in downloaded packages and
        snake_case in recent 'datasets summary' output: accept both."""
        value = (data or {}).get(camelName)
        return value if value is not None else (data or {}).get(snakeName)

    @classmethod
    def getNcbiAssemblyInfo(cls, report):
        return cls.getNcbiValue(report, 'assemblyInfo', 'assembly_info') or {}

    @classmethod
    def getNcbiAccession(cls, report):
        return (report.get('accession') or cls.getNcbiValue(report, 'currentAccession', 'current_accession')
                or '')

    @classmethod
    def isCurrentNcbiAssembly(cls, report):
        status = cls.getNcbiValue(cls.getNcbiAssemblyInfo(report), 'assemblyStatus', 'assembly_status')
        return str(status or 'current').lower() not in ('suppressed', 'retired', 'previous', 'replaced')

    @classmethod
    def selectNcbiAssembly(cls, reports):
        """Select the assembly NCBI designates as the species reference genome
        (e.g. GRCh38 for human, GRCm39 for mouse); without one, the most
        recently released assembly. Release dates alone are not a sound
        criterion: alternative assemblies such as T2T-CHM13 coexist with the
        reference used by annotation, dbSNP and VEP resources."""
        def key(report):
            info = cls.getNcbiAssemblyInfo(report)
            category = str(cls.getNcbiValue(info, 'refseqCategory', 'refseq_category') or '').lower()
            date = (cls.getNcbiValue(info, 'releaseDate', 'release_date')
                    or cls.getNcbiValue(info, 'submissionDate', 'submission_date') or '')
            return category == 'reference genome', date, cls.getNcbiAccession(report)
        return max(reports, key=key)

    @staticmethod
    def readJsonLines(filename):
        if not os.path.exists(filename):
            return []
        with open(filename) as handle:
            return [json.loads(line) for line in handle if line.strip()]

    @staticmethod
    def isNonemptyFile(path):
        return bool(path) and os.path.isfile(path) and os.path.getsize(path) > 0

    @staticmethod
    def safeName(value):
        return re.sub('[^A-Za-z0-9_.-]+', '_', str(value))
