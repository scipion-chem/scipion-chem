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

import csv
import gzip
import json
import os
import tempfile
import unittest
from itertools import islice

from pyworkflow.tests import BaseTest, DataSet, setupTestProject

from pwchem.protocols import ProtArriba, ProtImportFastq, ProtImportGenomes, ProtRNASeqAlignment


ARRIBA_COLUMNS = ['gene1', 'gene2', 'strand1(gene/fusion)', 'strand2(gene/fusion)', 'breakpoint1',
                  'breakpoint2', 'site1', 'site2', 'type', 'split_reads1', 'split_reads2',
                  'discordant_mates', 'coverage1', 'coverage2', 'confidence', 'reading_frame', 'tags',
                  'retained_protein_domains', 'closest_genomic_breakpoint1', 'closest_genomic_breakpoint2',
                  'gene_id1', 'gene_id2', 'transcript_id1', 'transcript_id2', 'direction1', 'direction2',
                  'filters', 'fusion_transcript', 'peptide_sequence', 'read_identifiers']
UPSTREAM = 'MAEPRQEFEVMEDHAGTYGLGDRKDQGGYTMHQDQEGDTDAGLK'
DOWNSTREAM = 'ESEENKSGSLQELVLTNLKRSELYNASNPKEAIPSVQKLLAGP'


def fusionRow(peptide, frame='in-frame', confidence='high', gene1='GENEA', gene2='GENEB'):
    values = dict.fromkeys(ARRIBA_COLUMNS, '.')
    values.update({'gene1': gene1, 'gene2': gene2, 'breakpoint1': '1:1000', 'breakpoint2': '1:90000',
                   'type': 'deletion', 'split_reads1': '4', 'split_reads2': '7', 'discordant_mates': '2',
                   'confidence': confidence, 'reading_frame': frame, 'peptide_sequence': peptide})
    return values


class TestArribaPeptides(unittest.TestCase):
    """Junction windows from Arriba peptide_sequence values."""

    def peptide(self, sequence, frame='in-frame', length=25, outOfFrame=True):
        return ProtArriba.getFusionPeptide(fusionRow(sequence, frame), length, outOfFrame)

    def testInFrameWindow(self):
        window, junction = self.peptide(UPSTREAM + '|k' + DOWNSTREAM)
        self.assertEqual(junction, 12)
        self.assertEqual(len(window), 25)
        self.assertEqual(window[:12], UPSTREAM[-12:])
        self.assertEqual(window[12:], ('k' + DOWNSTREAM)[:13])

    def testNonTemplateCodonsAreDownstream(self):
        window, junction = self.peptide(UPSTREAM + '|gr|' + DOWNSTREAM)
        self.assertEqual(window[junction:junction + 2], 'gr')

    def testOutOfFrameRunsToStop(self):
        window, junction = self.peptide(UPSTREAM + '|vqwlrpgs*', frame='out-of-frame')
        self.assertEqual(window, UPSTREAM[-12:] + 'vqwlrpgs')
        self.assertEqual(self.peptide(UPSTREAM + '|vq', 'out-of-frame', outOfFrame=False),
                         (None, 'out_of_frame_excluded'))

    def testRejections(self):
        cases = [
            (('.', 'in-frame'), 'no_peptide_predicted'),
            ((UPSTREAM + '|' + DOWNSTREAM, 'stop-codon'), 'stop_codon_before_junction'),
            ((UPSTREAM + '|' + DOWNSTREAM, '.'), 'unknown_reading_frame'),
            (('MAEP|' + DOWNSTREAM, 'in-frame'), 'too_close_to_protein_start'),
            ((UPSTREAM + '|KESE', 'in-frame'), 'incomplete_sequence_after_junction'),
            ((UPSTREAM + '|*', 'out-of-frame'), 'no_residues_after_junction'),
            ((UPSTREAM + '|KES?' + DOWNSTREAM, 'in-frame'), 'ambiguous_residue'),
            ((UPSTREAM + DOWNSTREAM, 'in-frame'), 'unexpected_breakpoint_format'),
        ]
        for (sequence, frame), reason in cases:
            self.assertEqual(self.peptide(sequence, frame), (None, reason), sequence)

    def testWriteReportDeduplicatesAndFiltersConfidence(self):
        fusions = [fusionRow(UPSTREAM + '|' + DOWNSTREAM), fusionRow(UPSTREAM + '|' + DOWNSTREAM),
                   fusionRow(UPSTREAM + '|' + DOWNSTREAM, confidence='low', gene2='GENEC'),
                   fusionRow('.', frame='.')]
        for number, row in enumerate(fusions, start=1):
            row['fusion_id'] = 'fusion_{}'.format(number)
        with tempfile.TemporaryDirectory() as directory:
            paths = [os.path.join(directory, name) for name in ('p.csv', 'p.fasta', 'r.tsv')]
            counts = ProtArriba.writeFusionPeptides(fusions, *paths, length=25, minConfidence='medium')
            self.assertEqual(counts, {'fusions': 4, 'peptides': 1, 'rejected': 2})
            with open(paths[0], newline='') as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(rows[0]['seq'], (UPSTREAM[-12:] + DOWNSTREAM[:13]).upper())
            self.assertEqual(rows[0]['symbol'], 'GENEA--GENEB')
            self.assertEqual(rows[0]['window'], UPSTREAM[-12:] + '|' + DOWNSTREAM[:13])
            with open(paths[2], newline='') as handle:
                reasons = [row['reason'] for row in csv.DictReader(handle, delimiter='\t')]
            self.assertEqual(reasons, ['below_min_confidence', 'no_peptide_predicted'])
            with open(paths[1]) as handle:
                self.assertTrue(handle.readline().startswith('>fusion_1|GENEA--GENEB|'))

    def testReadFusions(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, 'fusions.tsv')
            with open(path, 'w') as handle:
                handle.write('#' + '\t'.join(ARRIBA_COLUMNS) + '\n')
                handle.write('\t'.join(fusionRow('A|B')[column] for column in ARRIBA_COLUMNS) + '\n')
            rows = ProtArriba.readFusions(path)
            self.assertEqual(rows[0]['fusion_id'], 'fusion_1')
            self.assertEqual(rows[0]['peptide_sequence'], 'A|B')

    def testDatabaseAssemblies(self):
        self.assertEqual(ProtArriba.getDatabaseKey('GRCh38'), 'hg38_GRCh38')
        self.assertEqual(ProtArriba.getDatabaseKey('GRCh38.p14'), 'hg38_GRCh38')
        self.assertEqual(ProtArriba.getDatabaseKey('hg19'), 'hg19_hs37d5_GRCh37')
        self.assertEqual(ProtArriba.getDatabaseKey('GRCm39'), 'mm39_GRCm39')
        self.assertEqual(ProtArriba.getDatabaseKey('mm10'), 'mm10_GRCm38')
        self.assertIsNone(ProtArriba.getDatabaseKey('R64-1-1'))
        self.assertIsNone(ProtArriba.getDatabaseKey(''))


class TestArribaHeader(unittest.TestCase):
    """STAR chimeric output is required and SplitNCigarReads BAMs are rejected."""

    SQ = '@HD\tVN:1.4\tSO:coordinate\n@SQ\tSN:1\tLN:1000\n'
    STAR = ('@PG\tID:STAR\tPN:STAR\tVN:2.7.11b\tCL:STAR   --runThreadN 4   --chimSegmentMin 10   '
            '--chimOutType WithinBAM   HardClip\n')

    def check(self, header):
        with tempfile.NamedTemporaryFile('w', suffix='.sam', delete=False) as handle:
            handle.write(header)
        self.addCleanup(os.remove, handle.name)
        ProtArriba.checkChimericHeader(handle.name)

    def testChimericStar(self):
        self.check(self.SQ + self.STAR + '@PG\tID:MarkDuplicates\tPN:MarkDuplicates\tPP:STAR\n')

    def testWithoutChimeras(self):
        with self.assertRaisesRegex(RuntimeError, 'without chimeric output'):
            self.check(self.SQ + '@PG\tID:STAR\tPN:STAR\tCL:STAR   --runThreadN 4\n')
        junctionsOnly = self.SQ + self.STAR.replace('WithinBAM', 'Junctions')
        with self.assertRaisesRegex(RuntimeError, 'without chimeric output'):
            self.check(junctionsOnly)

    def testNotStar(self):
        with self.assertRaisesRegex(RuntimeError, 'no STAR'):
            self.check(self.SQ + '@PG\tID:hisat2\tPN:hisat2\tCL:hisat2 -x idx\n')

    def testSplitNCigarReads(self):
        with self.assertRaisesRegex(RuntimeError, 'SplitNCigarReads'):
            self.check(self.SQ + self.STAR + '@PG\tID:GATK SplitNCigarReads\tPN:GATK SplitNCigarReads\n')


class TestArriba(BaseTest):
    """Run Arriba on a STAR chimeric alignment of the human chr1 test reads.

    A reduced paired-end FASTQ is aligned against chromosome 1 with STAR
    chimeric detection enabled. The dataset has no known fusions, so the
    test checks workflow integration and output files, not sensitivity:
    an empty fusion table is valid.
    """

    N_READS = 200000

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.dataset = DataSet.getDataSet('genomics')

    def _launchWithOutput(self, protocol, outputName):
        self.launchProtocol(protocol)
        self.assertTrue(hasattr(protocol, outputName), 'Missing {}'.format(outputName))
        return getattr(protocol, outputName)

    def _reduceFastq(self, key, name):
        path = self.getOutputPath(name)
        with gzip.open(self.dataset.getFile(key), 'rt') as source, open(path, 'w') as target:
            target.writelines(islice(source, self.N_READS * 4))
        return path

    def _chimericAlignment(self):
        importFastq = self.newProtocol(
            ProtImportFastq, objLabel='Import Arriba test FASTQ', sampleName='arriba_test',
            inputFastq1=self._reduceFastq('humanFastqR1', 'arriba_1.fastq'),
            inputFastq2=self._reduceFastq('humanFastqR2', 'arriba_2.fastq'),
            isPaired=True, runFastqc=False)
        reads = self._launchWithOutput(importFastq, 'outputFastq')
        importGenome = self.newProtocol(
            ProtImportGenomes, objLabel='Import Arriba test genome',
            genomesData=json.dumps([{
                'scientificName': 'Homo sapiens', 'assembly': 'GRCh38', 'release': '116',
                'fastaFile': self.dataset.getFile('humanGenomeFile'),
                'gtfFile': self.dataset.getFile('humanGtfFile')}]))
        genomes = self._launchWithOutput(importGenome, 'referenceGenomes')
        alignment = self.newProtocol(
            ProtRNASeqAlignment, objLabel='STAR chimeric alignment', genomeIndex=0,
            aligner=ProtRNASeqAlignment.ALIGN_STAR, starChimeric=True, numberOfThreads=8)
        alignment.inputFastq.set(reads)
        alignment.inputGenomes.set(genomes)
        return self._launchWithOutput(alignment, 'outputAlignment')

    def testArriba(self):
        protocol = self.newProtocol(ProtArriba, objLabel='Arriba fusions')
        protocol.inputAlignment.set(self._chimericAlignment())
        output = self._launchWithOutput(protocol, 'outputFusions')
        for path in (output.getFileName(), output.getDiscardedFile(), output.getPeptidesFile(),
                     output.getPeptidesFasta(), output.getRejectedFile()):
            self.assertTrue(path and os.path.isfile(path), 'Missing file: {}'.format(path))
        self.assertEqual(output.getAssembly(), 'GRCh38')
        self.assertEqual(output.getNumFusions(), len(ProtArriba.readFusions(output.getFileName())))
        with open(protocol._getCommandFile()) as handle:
            command = next(line for line in handle if line.startswith('arriba '))
        self.assertIn('blacklist_hg38_GRCh38', command)
        self.assertIn('known_fusions_hg38_GRCh38', command)
        self.assertIn('protein_domains_hg38_GRCh38', command)


if __name__ == '__main__':
    unittest.main()
