# ***************************************************************************
# *
# * Authors:     Laura Pérez Liens (laura.perez@cnb.csic.es)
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
# ***************************************************************************

import json
import os
import gzip
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from pyworkflow.tests import BaseTest, DataSet, setupTestProject

from pwchem.protocols import ProtImportGenomes
from pwchem.utils import assertHandle
from pwchem.utils.utilsRNA import assertOutputExists, assertGenomeFiles


class TestImportGenomes(BaseTest):
    """Test the import of reference genomes from local FASTA/GTF files."""

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)

        cls.dataset = DataSet.getDataSet('genomics')

        cls.humanFasta = cls.dataset.getFile('humanGenomeFile')
        cls.humanGtf = cls.dataset.getFile('humanGtfFile')

        cls.mouseFasta = cls.dataset.getFile('mouseGenomeFile')
        cls.mouseGtf = cls.dataset.getFile('mouseGtfFile')
        
    def testImportMultipleGenomes(self):
        """Import human and mouse reference genomes."""
        print(
            "\nImport genomes: multiple reference genomes"
        )

        genomesData = [
            {
                'scientificName': 'Homo sapiens',
                'assembly': 'GRCh38',
                'release': '116',
                'fastaFile': self.humanFasta,
                'gtfFile': self.humanGtf
            },
            {
                'scientificName': 'Mus musculus',
                'assembly': 'GRCm39',
                'release': '116',
                'fastaFile': self.mouseFasta,
                'gtfFile': self.mouseGtf
            }
        ]

        prot = self.newProtocol(
            ProtImportGenomes,
            genomesData=json.dumps(
                genomesData
            )
        )

        self.launchProtocol(
            prot
        )

        output = getattr(
            prot,
            'referenceGenomes',
            None
        )

        assertOutputExists(
            self,
            prot,
            output
        )

        assertHandle(
            self.assertEqual,
            output.getSize(),
            2,
            cwd=prot.getWorkingDir()
        )

        scientificNames = []

        # Scipion sets may reuse the same object instance while iterating,
        # so Genome objects are validated directly during iteration.
        for genome in output:
            scientificName = genome.getScientificName()

            scientificNames.append(
                scientificName
            )

            if scientificName == 'Homo sapiens':
                self.assertGenomeMetadata(
                    prot,
                    genome,
                    'Homo sapiens',
                    'GRCh38',
                    '116'
                )

                assertGenomeFiles(
                    self,
                    prot,
                    genome,
                    expectGtf=True
                )

                self.assertFilesInExtra(
                    prot,
                    genome
                )

                assertHandle(
                    self.assertEqual,
                    os.path.basename(
                        genome.getFastaFile()
                    ),
                    'Homo_sapiens_GRCh38_genome.fa',
                    cwd=prot.getWorkingDir()
                )

                assertHandle(
                    self.assertEqual,
                    os.path.basename(
                        genome.getGtfFile()
                    ),
                    'Homo_sapiens_GRCh38_annotation.gtf',
                    cwd=prot.getWorkingDir()
                )

            elif scientificName == 'Mus musculus':
                self.assertGenomeMetadata(
                    prot,
                    genome,
                    'Mus musculus',
                    'GRCm39',
                    '116'
                )

                assertGenomeFiles(
                    self,
                    prot,
                    genome,
                    expectGtf=True
                )

                self.assertFilesInExtra(
                    prot,
                    genome
                )

                assertHandle(
                    self.assertEqual,
                    os.path.basename(
                        genome.getFastaFile()
                    ),
                    'Mus_musculus_GRCm39_genome.fa',
                    cwd=prot.getWorkingDir()
                )

                assertHandle(
                    self.assertEqual,
                    os.path.basename(
                        genome.getGtfFile()
                    ),
                    'Mus_musculus_GRCm39_annotation.gtf',
                    cwd=prot.getWorkingDir()
                )

            else:
                self.fail(
                    'Unexpected genome in output: {}'.format(
                        scientificName
                    )
                )

        assertHandle(
            self.assertIn,
            'Homo sapiens',
            scientificNames,
            cwd=prot.getWorkingDir()
        )

        assertHandle(
            self.assertIn,
            'Mus musculus',
            scientificNames,
            cwd=prot.getWorkingDir()
        )

    def assertGenomeMetadata(
            self,
            protocol,
            genome,
            scientificName,
            assembly,
            release
    ):
        """Check the metadata stored in an imported Genome object."""
        assertHandle(
            self.assertEqual,
            genome.getScientificName(),
            scientificName,
            cwd=protocol.getWorkingDir()
        )

        assertHandle(
            self.assertEqual,
            genome.getAssembly(),
            assembly,
            cwd=protocol.getWorkingDir()
        )

        assertHandle(
            self.assertEqual,
            genome.getRelease(),
            release,
            cwd=protocol.getWorkingDir()
        )

        assertHandle(
            self.assertEqual,
            genome.getSource(),
            'Imported',
            cwd=protocol.getWorkingDir()
        )


    def assertFilesInExtra(self, protocol, genome):
        """Check that imported genome files are stored in the extra directory."""
        extraPath = os.path.abspath(
            protocol._getExtraPath()
        )

        fastaPath = os.path.abspath(
            genome.getFastaFile()
        )

        gtfPath = os.path.abspath(
            genome.getGtfFile()
        )

        assertHandle(
            self.assertEqual,
            os.path.commonpath([
                extraPath,
                fastaPath
            ]),
            extraPath,
            cwd=protocol.getWorkingDir()
        )

        assertHandle(
            self.assertEqual,
            os.path.commonpath([
                extraPath,
                gtfPath
            ]),
            extraPath,
            cwd=protocol.getWorkingDir()
        )


class TestImportGenomeIntegrity(unittest.TestCase):
    def test_compressed_inputs_and_duplicate_sequences(self):
        with tempfile.TemporaryDirectory() as work:
            fasta = os.path.join(work, 'input.fa.gz')
            gtf = os.path.join(work, 'input.gtf.gz')
            with gzip.open(fasta, 'wt') as handle:
                handle.write('>chr1\nACGTN\n')
            with gzip.open(gtf, 'wt') as handle:
                handle.write('chr1\tsource\texon\t1\t4\t.\t+\t.\tgene_id "g"; transcript_id "t";\n')
            protocol = ProtImportGenomes(workingDir=work)
            os.makedirs(protocol._getExtraPath(), exist_ok=True)
            entry = protocol._normalizeGenomeEntry({'fastaFile': fasta, 'gtfFile': gtf}, 1)
            def index(path):
                subprocess.run(['/home/nap/miniconda3/envs/rnaseq-1.0/bin/samtools', 'faidx', path], check=True)
            with patch.object(protocol, '_createFastaIndex', side_effect=index):
                genome = protocol._createGenome(entry, 'test')
            self.assertEqual(genome.getSequenceCount(), 1)
            self.assertEqual(genome.getGenomeLength(), 5)
            self.assertTrue(os.path.isfile(genome.getFastaFile() + '.fai'))
            self.assertTrue(genome.hasGtfFile())
            with gzip.open(fasta, 'wt') as handle:
                handle.write('>chr1\nACGT\n>chr1\nACGT\n')
            with patch.object(protocol, '_createFastaIndex', side_effect=index):
                with self.assertRaisesRegex(RuntimeError, 'Duplicate'):
                    protocol._createGenome(entry, 'duplicate')

    def test_truncated_gzip_is_rejected(self):
        with tempfile.TemporaryDirectory() as work:
            source, target = os.path.join(work, 'input.gz'), os.path.join(work, 'copy.fa')
            with gzip.open(source, 'wb') as handle:
                handle.write(b'>chr1\nACGT\n')
            with open(source, 'rb+') as handle:
                handle.truncate(os.path.getsize(source) - 5)
            with self.assertRaises(RuntimeError):
                ProtImportGenomes._copyInput(source, target)
